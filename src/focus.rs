//! From an L0B product to a focused image on a grid on the ground.
//!
//! [`Focuser`] puts the pieces of the library together for real data: it reads the
//! pulses a block of pixels needs, compresses them, evens out their weights, and
//! back-projects them with exact timing. `docs/real-data.md` tells what real data
//! require and why.
//!
//! # Range
//!
//! The delay of an echo is that of the geometry, plus the atmosphere, minus an
//! electronic delay the L0B product does not know. [`Settings::range_delay`] is the
//! correction for the latter; it moves the range axis. The atmosphere
//! ([`dry_troposphere`]) belongs to the range of each pixel. It therefore moves the
//! place where the echo is looked up, for which one value per block is enough, *and*
//! contributes `4π / λ` per metre to the phase, applied exactly for each pixel.
//!
//! # Weights of the pulses
//!
//! The image is an integral over the aperture, of which the pulses are samples. With
//! varying intervals each pulse has to count in proportion to the interval it stands
//! for. While the radar transmits it cannot receive, so each pulse also lacks some
//! stretches of range. With varying intervals these are elsewhere in each pulse, and
//! the neighbours can stand in for what is lost; see [`Balance`].
//!
//! # Coverage
//!
//! [`Block::coverage`] is the share of the processed beam during which the pixel was
//! recorded. Below 1 the resolution along track is worse in proportion.

use std::{fmt, ops::Range, sync::Arc};

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;

use crate::{
    ancillary::ChannelCalibration,
    antenna::AntennaPattern,
    aperture::{BackprojectionConfig, Beam, Normalisation},
    bp_cpu,
    bp_vulkan::VulkanBackprojector,
    data::{RangeAxis, RangeCompressedData},
    geolocation::{
        Attitude, Heights, LookSide, dry_troposphere, locate_zero_doppler, time_at_sine,
    },
    geometry::{SPEED_OF_LIGHT, Timing, Trajectory, Vec3},
    interp::SincInterpolator,
    l0b::{Channel, L0bError},
    orbit::{Geodetic, Orbit, OrbitError, WGS84},
    rangecomp::{Compressed, SpectralWindow, compress, compress_equalised},
    rfi::Cleaning,
    rslc::{DopplerTable, RadarGrid},
    sim::RangeWindow,
    vulkan::VulkanError,
};

/// Angle between the azimuth beam of NISAR's L-band radar and the plane
/// perpendicular to the azimuth axis of the antenna, rad: 0.9 degrees, from
/// `azimuth_boresight_deg` in isce3's `share/nisar/defaults/focus.yaml`. L0B products
/// do not mention it.
pub const NISAR_BORESIGHT: f64 = 0.9 * std::f64::consts::PI / 180.0;

/// Azimuth resolution NISAR's RSLC products are focused to, m: `azimuth_resolution`
/// in the same file. The processed Doppler bandwidth is the speed over this.
pub const NISAR_AZIMUTH_RESOLUTION: f64 = 6.0;

/// Kaiser window parameter of the range replica of NISAR's RSLC products, from the
/// same file.
pub const NISAR_RANGE_KAISER: f64 = 1.6;

/// Line frequency of NISAR's RSLC products, Hz: `output_prf` in their run configuration.
/// Their radiometric calibration refers to pixels of this spacing.
const NISAR_LINE_FREQUENCY: f64 = 1520.0;

#[derive(Debug)]
pub enum FocusError {
    L0b(L0bError),
    Orbit(OrbitError),
    Vulkan(VulkanError),
    /// The scene and the data do not fit together.
    Geometry(String),
}

impl fmt::Display for FocusError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::L0b(e) => e.fmt(f),
            Self::Orbit(e) => e.fmt(f),
            Self::Vulkan(e) => e.fmt(f),
            Self::Geometry(reason) => f.write_str(reason),
        }
    }
}

impl std::error::Error for FocusError {}

impl From<L0bError> for FocusError {
    fn from(e: L0bError) -> Self {
        Self::L0b(e)
    }
}

impl From<OrbitError> for FocusError {
    fn from(e: OrbitError) -> Self {
        Self::Orbit(e)
    }
}

impl From<VulkanError> for FocusError {
    fn from(e: VulkanError) -> Self {
        Self::Vulkan(e)
    }
}

type Result<T> = std::result::Result<T, FocusError>;

/// Middle of the processed beam.
#[derive(Debug, Clone, PartialEq)]
pub enum Centroid {
    /// The same Doppler frequency everywhere, Hz.
    Doppler(f64),
    /// From a table for the wavelength of the data.
    Table(DopplerTable),
    /// Where the antenna points: the beam is at the angle `boresight` (rad) from the
    /// plane perpendicular to the azimuth axis of the antenna.
    Attitude { attitude: Attitude, boresight: f64 },
}

/// Filter for range compression.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RangeFilter {
    /// The matched filter, with the replica tapered in time by a Kaiser window of
    /// this parameter; 0 for none.
    Kaiser(f64),
    /// The matched filter with a window over the spectrum of the nominal bandwidth.
    Window(RangeWindow),
    /// Likewise, with the spectrum of the pulse divided out.
    Equalised(RangeWindow),
}

/// Compensation of the uneven sampling of the aperture.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Balance {
    /// All pulses count the same.
    None,
    /// By the interval between pulses.
    Intervals,
    /// Also raises, at each range, the pulses next to those that were blind there.
    #[default]
    Gaps,
}

/// How to focus.
#[derive(Debug, Clone)]
pub struct Settings {
    pub centroid: Centroid,
    /// Sets the width of the processed beam, `λ / (2 resolution)` as a difference of
    /// sines; m. Without a window the -3 dB width is 0.89 times this along the orbit,
    /// and less on the ground by the ratio of the speeds.
    pub azimuth_resolution: f64,
    pub azimuth_window: RangeWindow,
    pub range_filter: RangeFilter,
    /// Added to the slant range of the product, m. NISAR's calibration (`commonDelay`
    /// in RSLC products) refers to a pulse that starts with the *first sample* of the
    /// replica. If `None`, nothing is added and the pulse is centred, which for a
    /// pulse that is not a whole number of samples long differs by a fraction of one.
    pub range_delay: Option<f64>,
    /// Allow for the delay of the dry atmosphere.
    pub troposphere: bool,
    pub timing: Timing,
    pub balance: Balance,
    pub interpolator: SincInterpolator,
    /// Removes the calibration tone and interference from the raw data.
    pub cleaning: Option<Cleaning>,
    /// Divides out the pattern of the antenna in elevation, amplitude and phase.
    pub pattern: Option<Arc<AntennaPattern>>,
    /// Scales the image like NISAR's RSLC products, so that its squared magnitude is the
    /// radar brightness β₀, and removes the phase of the channel. Meaningful only
    /// together with `pattern`. The range delay is *not* taken from here.
    pub calibration: Option<ChannelCalibration>,
}

impl Settings {
    /// Those of NISAR's RSLC products, as far as the L0B product allows.
    pub fn nisar(centroid: Centroid) -> Self {
        Self {
            centroid,
            azimuth_resolution: NISAR_AZIMUTH_RESOLUTION,
            azimuth_window: RangeWindow::Rectangular,
            range_filter: RangeFilter::Kaiser(NISAR_RANGE_KAISER),
            range_delay: None,
            troposphere: true,
            timing: Timing::LightTime,
            balance: Balance::default(),
            interpolator: SincInterpolator::default(),
            cleaning: None,
            pattern: None,
            calibration: None,
        }
    }
}

/// Where the pixels are.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Grid {
    Geographic(GeographicGrid),
    /// Zero-Doppler time and slant range, as in RSLC products.
    Radar(RadarGrid),
}

/// Regular in latitude and longitude, degrees. Rows run from north to south.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GeographicGrid {
    /// Centre of the first pixel.
    pub north: f64,
    pub west: f64,
    /// Both positive.
    pub latitude_spacing: f64,
    pub longitude_spacing: f64,
    pub rows: usize,
    pub columns: usize,
}

impl Grid {
    /// Rows and columns.
    pub fn shape(&self) -> (usize, usize) {
        match self {
            Self::Geographic(g) => (g.rows, g.columns),
            Self::Radar(g) => (g.lines, g.samples),
        }
    }

    /// Pixels of a part of the grid, row by row.
    pub fn pixels(
        &self,
        (rows, columns): (Range<usize>, Range<usize>),
        orbit: &Orbit,
        side: LookSide,
        ground: &dyn Heights,
    ) -> Result<Vec<Vec3>> {
        let width = columns.len();
        let position = |i: usize| (rows.start + i / width, columns.start + i % width);
        let n = rows.len() * width;
        match self {
            Self::Geographic(g) => Ok((0..n)
                .into_par_iter()
                .map(|i| {
                    let (row, column) = position(i);
                    let latitude = g.north - row as f64 * g.latitude_spacing;
                    let longitude = g.west + column as f64 * g.longitude_spacing;
                    let height = ground.height(latitude.to_radians(), longitude.to_radians());
                    WGS84.to_ecef(Geodetic::from_degrees(latitude, longitude, height))
                })
                .collect()),
            Self::Radar(g) => (0..n)
                .into_par_iter()
                .map(|i| {
                    let (line, sample) = position(i);
                    let (time, range) = (g.time(line), g.range(sample));
                    locate_zero_doppler(orbit, time, range, side, ground)?.ok_or_else(|| {
                        FocusError::Geometry(format!(
                            "there is no ground at a range of {range} m, line {line}"
                        ))
                    })
                })
                .collect(),
        }
    }
}

/// What does the back-projection.
pub enum Backend {
    Cpu,
    Vulkan(Box<VulkanBackprojector>),
}

/// Some focused pixels.
#[derive(Debug, Clone, PartialEq)]
pub struct Block {
    /// A target of amplitude `a` in the raw data has amplitude `a`, unless
    /// [`Settings`] ask for more, with the phase of its distance removed. (With
    /// [`RangeFilter::Kaiser`] it is larger, by 1.15 for a parameter of 1.6: the filter
    /// is normalised for an echo that is tapered like the replica.)
    pub image: Vec<Complex64>,
    /// See the module docs; 0 to 1.
    pub coverage: Vec<f32>,
    /// Pulses read, and those of them that hold echoes.
    pub pulses: Range<usize>,
    pub used_pulses: usize,
    /// Range samples read.
    pub samples: Range<usize>,
    /// Middle of the processed beam at the middle pixel, as Doppler frequency, Hz.
    pub doppler: f64,
}

/// Range-compressed pulses with their trajectory.
struct Echoes {
    data: RangeCompressedData,
    trajectory: Trajectory,
}

/// Focuses parts of one channel.
pub struct Focuser<'a> {
    channel: &'a Channel,
    orbit: &'a Orbit,
    settings: Settings,
    /// First and last pulse with any echo.
    recorded: (f64, f64),
}

/// Samples of the beam at which coverage is checked.
const COVERAGE_STEPS: usize = 32;

impl<'a> Focuser<'a> {
    pub fn new(channel: &'a Channel, orbit: &'a Orbit, settings: Settings) -> Result<Self> {
        let valid = channel.valid_samples(0..channel.n_pulses())?;
        let used = |ranges: &Vec<Range<usize>>| !ranges.is_empty();
        let ends = (valid.iter().position(used), valid.iter().rposition(used));
        let (Some(first), Some(last)) = ends else {
            return Err(FocusError::Geometry("no pulse has valid samples".into()));
        };
        let recorded = (channel.times()[first], channel.times()[last]);
        // Receive times are up to 7 ms later, and the path is interpolated from
        // positions up to 50 ms beyond the pulses.
        let needed = (recorded.0 - 0.05, recorded.1 + 0.08);
        if orbit.start() > needed.0 || orbit.end() < needed.1 {
            return Err(FocusError::Geometry(format!(
                "the orbit, {} s to {} s, does not cover the pulses, {} s to {} s",
                orbit.start(),
                orbit.end(),
                needed.0,
                needed.1
            )));
        }
        Ok(Self {
            channel,
            orbit,
            settings,
            recorded,
        })
    }

    pub fn settings(&self) -> &Settings {
        &self.settings
    }

    /// Times of the first and last pulse with echoes.
    pub fn recorded(&self) -> (f64, f64) {
        self.recorded
    }

    fn wavelength(&self) -> f64 {
        SPEED_OF_LIGHT / self.channel.centre_frequency()
    }

    /// Full width of the processed beam, as a difference of sines.
    fn beam_width(&self) -> f64 {
        self.wavelength() / (2.0 * self.settings.azimuth_resolution)
    }

    /// Sine of the angle at which the beam sees `x`, and when it does.
    pub fn beam_centre(&self, x: Vec3) -> Result<(f64, f64)> {
        let mut time = time_at_sine(self.orbit, x, 0.0, self.recorded.0)?;
        let mut sine = 0.0;
        // The wanted sine changes so slowly along the orbit that this converges fast.
        for _ in 0..5 {
            let state = self.orbit.state(time)?;
            let line_of_sight = x - state.position;
            let range = line_of_sight.norm();
            let speed = state.velocity.norm();
            let sine_of = |hertz: f64| hertz * self.wavelength() / (2.0 * speed);
            sine = match &self.settings.centroid {
                Centroid::Doppler(hertz) => sine_of(*hertz),
                Centroid::Table(table) => sine_of(table.value(time, range)),
                Centroid::Attitude {
                    attitude,
                    boresight,
                } => {
                    let axis = attitude
                        .azimuth_axis(time)
                        .ok_or_else(|| FocusError::Geometry(format!("no attitude at {time} s")))?;
                    let u = line_of_sight * (1.0 / range);
                    u.dot(state.velocity) / speed + boresight.sin() - u.dot(axis)
                }
            };
            time = time_at_sine(self.orbit, x, sine, time)?;
        }
        Ok((sine, time))
    }

    /// When the beam around `centre` starts and stops to see `x`.
    fn aperture(&self, x: Vec3, (centre, time): (f64, f64)) -> Result<(f64, f64)> {
        let half = 0.5 * self.beam_width();
        // The sine decreases as the platform moves on.
        let first = time_at_sine(self.orbit, x, centre + half, time)?;
        let last = time_at_sine(self.orbit, x, centre - half, time)?;
        Ok((first, last))
    }

    /// Focuses `pixels`, which should be close to each other: the middle of the beam
    /// is that at the middle one, and all pulses needed are held in memory.
    pub fn focus(&self, backend: &Backend, pixels: &[Vec3]) -> Result<Block> {
        let Some(&middle) = pixels.get(pixels.len() / 2) else {
            return Err(FocusError::Geometry("no pixels".into()));
        };
        let (sine, centre_time) = self.beam_centre(middle)?;
        let apertures: Vec<(f64, f64)> = pixels
            .par_iter()
            .map(|&x| self.aperture(x, (sine, centre_time)))
            .collect::<Result<_>>()?;
        let state = self.orbit.state(centre_time)?;
        let doppler = 2.0 * state.velocity.norm() * sine / self.wavelength();
        let delay = |x: Vec3| {
            if self.settings.troposphere {
                dry_troposphere(state.position, x)
            } else {
                0.0
            }
        };
        let atmosphere = delay(middle);

        let coverage = pixels
            .par_iter()
            .zip(&apertures)
            .map(|(&x, &aperture)| self.coverage(x, aperture, atmosphere))
            .collect::<Result<Vec<f32>>>()?;
        let empty = |pulses, samples| Block {
            image: vec![Complex64::ZERO; pixels.len()],
            coverage: coverage.clone(),
            pulses,
            used_pulses: 0,
            samples,
            doppler,
        };

        // Pulses, with a few more on either side.
        let first = apertures.iter().map(|a| a.0).fold(f64::MAX, f64::min);
        let last = apertures.iter().map(|a| a.1).fold(f64::MIN, f64::max);
        let times = self.channel.times();
        let begin = times.partition_point(|&t| t < first).saturating_sub(8);
        let end = (times.partition_point(|&t| t <= last) + 8).min(times.len());
        if begin + 16 >= end || coverage.iter().all(|&c| c == 0.0) {
            return Ok(empty(begin..begin, 0..0));
        }

        // Ranges, checked at some times for every pixel.
        let positions = (0..=16)
            .map(|i| {
                let t = first + (last - first) * f64::from(i) / 16.0;
                Ok(self.orbit.state(t)?.position)
            })
            .collect::<Result<Vec<Vec3>>>()?;
        let (near, far) = pixels
            .par_iter()
            .flat_map_iter(|&x| positions.iter().map(move |p| p.distance(x)))
            .fold(|| (f64::MAX, f64::MIN), |(a, b), r| (a.min(r), b.max(r)))
            .reduce(|| (f64::MAX, f64::MIN), |a, b| (a.0.min(b.0), a.1.max(b.1)));
        let taps = self.channel.chirp()?.replica(self.channel.sample_rate());
        let taps = taps.samples.len();
        // The bistatic range is up to 1 m longer; a sample is several metres.
        let margin = (self.settings.interpolator.taps() + 8) as f64;
        let index = |range: f64| (range + atmosphere - self.range_of_lag(0)) / self.spacing();
        let total = self.channel.n_samples();
        let clip = |v: f64| v.clamp(0.0, total as f64) as usize;
        let samples = clip(index(near) - margin)..clip(index(far) + margin + taps as f64);
        if samples.len() < taps {
            return Ok(empty(begin..end, samples));
        }

        let Some((echoes, used_pulses)) = self.echoes(begin..end, samples.clone(), atmosphere)?
        else {
            return Ok(empty(begin..end, samples));
        };
        let config = BackprojectionConfig {
            timing: self.settings.timing,
            beam: Some(Beam {
                centre: sine,
                width: self.beam_width(),
                window: self.settings.azimuth_window,
            }),
            normalisation: Normalisation::Weights,
        };
        let interpolator = &self.settings.interpolator;
        let Echoes { data, trajectory } = &echoes;
        let mut image = match backend {
            Backend::Cpu => {
                bp_cpu::backproject_with(data, trajectory, pixels, interpolator, &config)
            }
            Backend::Vulkan(vulkan) => {
                vulkan
                    .backproject_with(data, trajectory, pixels, interpolator, &config)?
                    .0
            }
        };
        let per_metre = 4.0 * std::f64::consts::PI / self.wavelength();
        if self.settings.troposphere {
            image
                .par_iter_mut()
                .zip(pixels)
                .for_each(|(v, &x)| *v *= Complex64::cis(per_metre * delay(x)));
        }
        if let Some(calibration) = &self.settings.calibration {
            let gain = self.radiometric_gain(calibration)?;
            let speed = state.velocity.norm();
            image.par_iter_mut().zip(pixels).for_each(|(v, &x)| {
                // Of the beam over the ground, and time the beam takes to pass.
                let ground_speed = speed * x.norm() / state.position.norm();
                let range = state.position.distance(x);
                let duration = self.beam_width() * range / ground_speed;
                let pixel = ground_speed / NISAR_LINE_FREQUENCY * self.spacing();
                *v *= gain * (duration / pixel.sqrt());
            });
        }
        Ok(Block {
            image,
            coverage,
            pulses: begin..end,
            used_pulses,
            samples,
            doppler,
        })
    }

    /// Calibration factor, without what depends on the pixel. isce3 (`prep_rangecomp` in
    /// `focus.py`) uses a replica of unit energy and adds up the pulses, and then
    /// divides by the wavelength, the pulse frequency, the square roots of the
    /// time-bandwidth product and of the area of a pixel. Here pulses are averaged, and
    /// the filter divides by the energy of the replica, so its root is made up for.
    fn radiometric_gain(&self, calibration: &ChannelCalibration) -> Result<Complex64> {
        let chirp = self.channel.chirp()?;
        let replica = chirp.replica(self.channel.sample_rate());
        // Any other filter is taken to have the same effect on extended targets.
        let beta = match self.settings.range_filter {
            RangeFilter::Kaiser(beta) => beta,
            _ => 0.0,
        };
        let taper = replica.with_kaiser_taper(beta).samples;
        let energy: f64 = taper.iter().map(|v| v.norm_sqr()).sum();
        let compression = (self.channel.bandwidth().powi(2) / chirp.rate().abs()).sqrt();
        let gain = calibration.scale * energy.sqrt() / (self.wavelength() * compression);
        Ok(Complex64::from_polar(gain, -calibration.phase))
    }

    fn spacing(&self) -> f64 {
        SPEED_OF_LIGHT / (2.0 * self.channel.sample_rate())
    }

    /// Range of an echo whose first replica sample is raw sample `i`.
    fn range_of_lag(&self, i: usize) -> f64 {
        let nominal = self.channel.slant_range(i);
        match self.settings.range_delay {
            Some(delay) => nominal + delay,
            None => {
                let half = 0.5 * self.channel.chirp_duration();
                let whole = (half * self.channel.sample_rate() * (1.0 + 1e-9)).floor();
                let late = half - whole / self.channel.sample_rate();
                nominal - 0.5 * SPEED_OF_LIGHT * late
            }
        }
    }

    fn coverage(&self, x: Vec3, (first, last): (f64, f64), atmosphere: f64) -> Result<f32> {
        let length = self.channel.chirp_duration() * self.channel.sample_rate();
        let end = self.channel.n_samples() as f64 - length;
        let margin = 0.5 * self.settings.interpolator.taps() as f64;
        // The recorded part of the aperture exactly, and at steps within it whether
        // the echo is in the receive window.
        let from = first.max(self.recorded.0);
        let to = last.min(self.recorded.1);
        if from >= to {
            return Ok(0.0);
        }
        let mut covered = 0;
        for i in 0..COVERAGE_STEPS {
            let time = from + (to - from) * i as f64 / (COVERAGE_STEPS - 1) as f64;
            let range = self.orbit.state(time)?.position.distance(x) + atmosphere;
            let index = (range - self.range_of_lag(0)) / self.spacing();
            covered += usize::from(index >= margin && index <= end - margin);
        }
        let in_window = covered as f64 / COVERAGE_STEPS as f64;
        Ok(((to - from) / (last - first) * in_window) as f32)
    }

    /// Reads and compresses. `None` if less than two pulses hold echoes.
    fn echoes(
        &self,
        pulses: Range<usize>,
        samples: Range<usize>,
        atmosphere: f64,
    ) -> Result<Option<(Echoes, usize)>> {
        let first_pulse = pulses.start;
        let block = match &self.settings.cleaning {
            Some(cleaning) => cleaning.read(self.channel, pulses, samples.clone())?,
            None => self.channel.read(pulses, samples.clone())?,
        };
        let sample_rate = self.channel.sample_rate();
        let replica = self.channel.chirp()?.replica(sample_rate);
        let spectral = |shape| SpectralWindow {
            shape,
            bandwidth: self.channel.bandwidth(),
        };
        let compressed = match self.settings.range_filter {
            RangeFilter::Kaiser(beta) => {
                compress(&block.raw, &replica.with_kaiser_taper(beta), None)
            }
            RangeFilter::Window(shape) => compress(&block.raw, &replica, Some(spectral(shape))),
            RangeFilter::Equalised(shape) => {
                compress_equalised(&block.raw, &replica, spectral(shape))
            }
        };
        // Pulses without echoes must not count as such, so they are taken out.
        let whole = 0..samples.len();
        let kept: Vec<usize> = (0..block.times.len())
            .filter(|&n| compressed.invalid(n) != std::slice::from_ref(&whole))
            .collect();
        if kept.len() < 4 {
            return Ok(None);
        }
        let times: Vec<f64> = kept.iter().map(|&n| block.times[n]).collect();
        let mut balanced = balance(&compressed, &kept, &times, self.settings.balance);
        let near = self.range_of_lag(samples.start);
        if let Some(pattern) = &self.settings.pattern {
            let sent = kept.iter().map(|&n| (first_pulse + n, block.times[n]));
            let sent: Vec<(usize, f64)> = sent.collect();
            pattern.remove(&sent, (near, self.spacing()), &mut balanced);
        }
        if let Some(calibration) = &self.settings.calibration {
            // The amplitude of echoes falls with the square of the range. The other
            // power of it is in the duration of the beam.
            let len = compressed.data.range_axis().len;
            balanced.par_chunks_mut(len).for_each(|row| {
                for (i, v) in row.iter_mut().enumerate() {
                    let range = near + i as f64 * self.spacing();
                    *v *= (range / calibration.reference_range) as f32;
                }
            });
        }
        let axis = RangeAxis {
            start: near - atmosphere,
            ..*compressed.data.range_axis()
        };
        let trajectory = Trajectory::from_path(times, |t| {
            // Checked in `new`.
            self.orbit
                .state(t)
                .map_or(Vec3::new(f64::NAN, f64::NAN, f64::NAN), |s| s.position)
        });
        let data = RangeCompressedData::new(balanced, axis, compressed.data.wavelength());
        Ok(Some((Echoes { data, trajectory }, kept.len())))
    }
}

/// Neighbours on either side that can stand in for a blind pulse.
const REACH: usize = 3;
/// Share of the energy around a pulse below which it is not raised further.
const LEAST_SHARE: f32 = 0.25;

/// The pulses `kept` of `compressed`, sent at `times`, weighted as `how` says. The
/// weights are 1 on average.
fn balance(compressed: &Compressed, kept: &[usize], times: &[f64], how: Balance) -> Vec<Complex32> {
    let n = times.len();
    let mean = (times[n - 1] - times[0]) / (n - 1) as f64;
    // Half way to the neighbours on both sides.
    let interval = |i: usize| {
        let (before, after) = (i.saturating_sub(1), (i + 1).min(n - 1));
        ((times[after] - times[before]) / (after - before) as f64 / mean) as f32
    };
    let weights: Vec<f32> = match how {
        Balance::None => vec![1.0; n],
        Balance::Intervals | Balance::Gaps => (0..n).map(interval).collect(),
    };
    let coverage: Vec<Vec<f32>> = match how {
        Balance::Gaps => kept.par_iter().map(|&n| compressed.coverage(n)).collect(),
        _ => Vec::new(),
    };
    let len = compressed.data.range_axis().len;
    let mut out = vec![Complex32::ZERO; n * len];
    out.par_chunks_mut(len).enumerate().for_each(|(i, row)| {
        let pulse = compressed.data.pulse(kept[i]);
        if coverage.is_empty() {
            for (o, v) in row.iter_mut().zip(pulse) {
                *o = v * weights[i];
            }
            return;
        }
        // Weighted share of the energy that arrived in this and the pulses around.
        let around = i.saturating_sub(REACH)..(i + REACH + 1).min(n);
        let mut share = vec![0.0f32; len];
        let mut total = 0.0;
        for k in around {
            let w = weights[k] * (REACH + 1 - k.abs_diff(i)) as f32;
            total += w;
            for (s, c) in share.iter_mut().zip(&coverage[k]) {
                *s += w * c;
            }
        }
        for ((o, v), s) in row.iter_mut().zip(pulse).zip(&share) {
            *o = v * (weights[i] / (s / total).max(LEAST_SHARE));
        }
    });
    out
}
