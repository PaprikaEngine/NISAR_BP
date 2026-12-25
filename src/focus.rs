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
//! place where the echo is looked up *and* contributes `4π / λ` per metre to the phase.
//! Like isce3, this takes one value for all pulses of a pixel, for the direction to the
//! antenna at the middle of the pixel's own aperture
//! ([`crate::bp_cpu::backproject_corrected`]). The beam, too, is that of each pixel. So
//! images do not depend on their division into blocks.
//!
//! The ionosphere ([`Settings::ionosphere`], off by default as in RSLC products) delays the
//! envelope in the same way, but advances the carrier. The echo is looked up where the
//! envelope is, and at the time along the track to which the slope of the advance has moved
//! it. The advance itself, `+4π Δ / λ`, is **left in the phase of the image**, as in NISAR's
//! geocoded products: they, too, take a pixel from its displaced place in the RSLC and remove
//! the phase of the geometric range only. See `docs/ionosphere.md`.
//!
//! # Weights of the pulses
//!
//! The image is an integral over the aperture, of which the pulses are samples. With
//! varying intervals each pulse has to count in proportion to the interval it stands
//! for. While the radar transmits it cannot receive, so each pulse also lacks some
//! stretches of range. With varying intervals these are elsewhere in each pulse, and
//! the neighbours can stand in for what is lost; see [`Balance`]. With
//! [`Balance::Resampled`] they do so before range compression: pulses at regular intervals are
//! estimated from those recorded ([`crate::regrid`]), and all that follows, the backends
//! included, sees only these.
//!
//! # Blocks and pulses
//!
//! Neighbouring blocks need largely the same pulses: along the track 512 lines of an
//! RSLC move an aperture of 6000 pulses by some 640. An [`EchoCache`] keeps the
//! compressed pulses from block to block, in segments of [`SEGMENT`] pulses. Give it to
//! [`Focuser::prepare`], which does all the work of the CPU for a block, and go through
//! blocks along the track. [`Focuser::project`] then back-projects what was prepared, so
//! the two can run at the same time for different blocks. [`Focuser::focus`] does both
//! for a single block.
//!
//! What is done to the echoes of a pulse therefore must not depend on the block, only on
//! the pulse and the range. That holds for the corrections of real data: interference is
//! found in blocks of pulses and samples at fixed places in the product ([`crate::rfi`]),
//! and the pattern of the antenna is a function of pulse and range. Both are applied
//! before anything is back-projected, and so do not depend on the [`Backend`] either.
//! What a calibration needs for each pixel is a factor that [`Focuser::prepare`] finds.
//!
//! # Coverage
//!
//! [`Block::coverage`] is the share of the processed beam during which the pixel was
//! recorded. Below 1 the resolution along track is worse in proportion.

use std::{collections::BTreeMap, fmt, ops::Range, sync::Arc};

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;

use crate::{
    ancillary::ChannelCalibration,
    antenna::AntennaPattern,
    aperture::{BackprojectionConfig, Beam, Correction, Normalisation},
    bp_cpu,
    bp_vulkan::VulkanBackprojector,
    data::{RangeAxis, RangeCompressedData},
    geolocation::{
        Attitude, ConstantHeight, Heights, LookSide, dry_troposphere, locate_zero_doppler_line,
        time_at_sine,
    },
    geometry::{SPEED_OF_LIGHT, Timing, Trajectory, Vec3},
    interp::{Interpolation, SincInterpolator},
    ionosphere::Ionosphere,
    l0b::{Channel, L0bError, RawBlock, ReadOptions, complement},
    orbit::{DenseOrbit, Ephemeris, Geodetic, Orbit, OrbitError, StateVector, WGS84},
    pointing::Geometry,
    profile::Profile,
    rangecomp::{Compressed, Compressor, RawData, Replica, SpectralWindow, nisar_half_length},
    regrid::{Autocorrelation, NISAR_ANTENNA_LENGTH, Recorded, neighbours, resample},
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
pub const NISAR_LINE_FREQUENCY: f64 = 1520.0;

/// **Empirical** range delay of band B, m, for [`aligned_band_b_delay`]. It puts band B on four
/// corner reflectors in Oklahoma on 28 October 2026 once the error of `slantRange` is taken
/// out: -19.65 (`EXT_CAL_05`) + 3.17 (error on the reflectors) - 21.86 (35 ticks). It is not a
/// constant of NISAR's.
pub const EMPIRICAL_BAND_B_DELAY: f64 = -38.34;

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
    Gaps,
    /// Estimates pulses at regular intervals and without gaps from those recorded, as NISAR's
    /// RSLC products do; see [`crate::regrid`]. All of them count the same.
    #[default]
    Resampled,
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
    /// Part `.0` of `.1` equal parts of the beam, counted from 0 in the order in which
    /// they pass over a target; `(0, 1)` is all of it. Images from different parts show
    /// the same ground at different times and angles. They coincide only if orbit,
    /// timing, range and height are right.
    pub look: (usize, usize),
    pub range_filter: RangeFilter,
    /// Added to the slant range of the product, m. NISAR's calibration (`commonDelay`
    /// in RSLC products) refers to a pulse that starts with the *first sample* of the
    /// replica. If `None`, nothing is added and the pulse is centred, which for a
    /// pulse that is not a whole number of samples long differs by a fraction of one.
    pub range_delay: Option<f64>,
    /// Allow for the delay of the dry atmosphere.
    pub troposphere: bool,
    /// Allow for the ionosphere. RSLC products do not.
    pub ionosphere: Option<Arc<Ionosphere>>,
    pub timing: Timing,
    pub balance: Balance,
    pub interpolation: Interpolation,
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
            look: (0, 1),
            range_filter: RangeFilter::Kaiser(NISAR_RANGE_KAISER),
            range_delay: None,
            troposphere: true,
            ionosphere: None,
            timing: Timing::LightTime,
            balance: Balance::default(),
            interpolation: Interpolation::DEFAULT,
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
        orbit: &impl Ephemeris,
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
            Self::Radar(g) => {
                let lines: Vec<Vec<Vec3>> = rows
                    .into_par_iter()
                    .map(|line| {
                        let ranges = columns.clone().map(|sample| g.range(sample));
                        let points =
                            locate_zero_doppler_line(orbit, g.time(line), ranges, side, ground)?;
                        let points = points.into_iter().zip(columns.clone());
                        points
                            .map(|(point, sample)| {
                                point.ok_or_else(|| {
                                    let range = g.range(sample);
                                    FocusError::Geometry(format!(
                                        "there is no ground at a range of {range} m, line {line}"
                                    ))
                                })
                            })
                            .collect()
                    })
                    .collect::<Result<_>>()?;
                Ok(lines.concat())
            }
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
    /// Pulses needed, and those of them that hold echoes. With [`Balance::Resampled`] these
    /// are the ones at regular intervals.
    pub pulses: Range<usize>,
    pub used_pulses: usize,
    /// Range samples read.
    pub samples: Range<usize>,
    /// Middle of the processed beam at the middle pixel, as Doppler frequency, Hz.
    pub doppler: f64,
    /// Pixels times pulses back-projected. The Vulkan back-projector counts exactly; the
    /// CPU gets all pulses read for all pixels, and leaves out the ones not in the beam.
    pub pixel_pulses: u64,
    /// Time spent on each stage of [`Focuser::prepare`] and [`Focuser::project`].
    pub profile: Profile,
}

/// All that is needed to back-project a block; see [`Focuser::prepare`].
pub struct Prepared {
    pixels: Vec<Vec3>,
    block: Block,
    /// `None` if there is nothing to be seen.
    echoes: Option<Echoes>,
}

/// Range-compressed pulses with their trajectory.
struct Echoes {
    data: RangeCompressedData,
    trajectory: Trajectory,
    config: BackprojectionConfig,
    /// For each pixel, delay of the atmosphere and direction of the beam.
    corrections: Vec<Correction>,
    /// For each pixel, factor for the calibration and the density of its pulses.
    factors: Vec<Complex64>,
}

/// Pulses in a segment of an [`EchoCache`]. A multiple of the 512 of the compressed
/// chunks of NISAR's files, which are read whole.
pub const SEGMENT: usize = 512;

/// Compressed and weighted pulses, for a window of range samples.
#[derive(Default)]
pub struct EchoCache {
    /// To read in the first place, even if a block needs less.
    hint: Option<Range<usize>>,
    window: Range<usize>,
    /// Numbers of the pulses with echoes in the window, among [`Focuser::sent`].
    kept: Vec<usize>,
    /// For the window.
    compressor: Option<Compressor>,
    /// By number of the first pulse over [`SEGMENT`].
    segments: BTreeMap<usize, Segment>,
    /// For [`Balance::Resampled`], raw pulses near the last segment made, by number of the
    /// first over [`SEGMENT`].
    raw: BTreeMap<usize, RawBlock>,
}

/// Some columns of a grid; see [`Focuser::strips`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Strip {
    pub columns: Range<usize>,
    /// For [`EchoCache::new`].
    pub window: Option<Range<usize>>,
}

/// Those of [`SEGMENT`] pulses that hold echoes.
struct Segment {
    /// Position of the first in [`EchoCache::kept`].
    first: usize,
    /// Samples per pulse.
    len: usize,
    samples: Vec<Complex32>,
}

impl EchoCache {
    /// `window` is the range of raw samples that all blocks to come will need. It may be
    /// too small; the cache then starts anew with a larger one. If `None`, that is
    /// found out block by block.
    pub fn new(window: Option<Range<usize>>) -> Self {
        Self {
            hint: window,
            ..Self::default()
        }
    }

    /// Bytes held.
    pub fn bytes(&self) -> usize {
        let samples = self.segments.values().map(|s| s.samples.capacity());
        let raw = (self.raw.values()).map(|b| b.raw.n_pulses() * b.raw.window().len);
        (samples.sum::<usize>() + raw.sum::<usize>()) * size_of::<Complex32>()
    }
}

/// How the processed beam passes over a point; see [`Focuser::pass`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pass {
    /// When its middle does, and when it starts and stops to see the point.
    pub time: f64,
    pub start: f64,
    pub end: f64,
    /// As [`Block::coverage`].
    pub coverage: f64,
}

/// Focuses parts of one channel.
pub struct Focuser<'a> {
    channel: &'a Channel,
    orbit: &'a Orbit,
    settings: Settings,
    kernel: SincInterpolator,
    /// For what need not be exact.
    dense: DenseOrbit<'a>,
    /// First and last pulse with any echo.
    recorded: (f64, f64),
    /// Of every pulse, the samples that hold echoes.
    echo_samples: Vec<Vec<Range<usize>>>,
    /// Mean interval of all pulses, s.
    interval: f64,
    /// When the pulses that are back-projected were sent: those of the channel, or with
    /// [`Balance::Resampled`] as many at regular intervals.
    sent: Vec<f64>,
    /// For [`Balance::Resampled`], the Doppler centroid of the whole beam.
    centroids: Option<DopplerTable>,
}

/// Samples of the beam at which coverage is checked.
const COVERAGE_STEPS: usize = 32;

impl<'a> Focuser<'a> {
    pub fn new(channel: &'a Channel, orbit: &'a Orbit, settings: Settings) -> Result<Self> {
        let valid = channel.echo_samples(0..channel.n_pulses(), ReadOptions::default())?;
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
        let times = channel.times();
        // Apertures of pixels at the edge of the data begin some seconds outside them.
        let dense = DenseOrbit::new(orbit, recorded.0 - 5.0, recorded.1 + 5.0)?;
        let interval = (times[times.len() - 1] - times[0]) / (times.len() - 1).max(1) as f64;
        let (sent, centroids) = if settings.balance == Balance::Resampled {
            let regular = |k: usize| times[0] + k as f64 * interval;
            let table = centroids(channel, orbit, &settings.centroid, recorded)?;
            ((0..times.len()).map(regular).collect(), Some(table))
        } else {
            (times.to_vec(), None)
        };
        Ok(Self {
            channel,
            orbit,
            kernel: settings.interpolation.kernel(),
            settings,
            dense,
            recorded,
            echo_samples: valid,
            interval,
            sent,
            centroids,
        })
    }

    pub fn settings(&self) -> &Settings {
        &self.settings
    }

    /// Times of the first and last pulse with echoes.
    pub fn recorded(&self) -> (f64, f64) {
        self.recorded
    }

    /// Of the transmitted pulse, Hz.
    pub fn bandwidth(&self) -> f64 {
        self.channel.bandwidth()
    }

    fn wavelength(&self) -> f64 {
        SPEED_OF_LIGHT / self.channel.centre_frequency()
    }

    /// Full width of the processed beam or the chosen part of it, as a difference of sines.
    fn beam_width(&self) -> f64 {
        let whole = self.wavelength() / (2.0 * self.settings.azimuth_resolution);
        whole / self.settings.look.1 as f64
    }

    /// Middle of the chosen part of the beam minus that of the whole, as a sine.
    fn look_offset(&self) -> f64 {
        let (look, looks) = self.settings.look;
        // The sine decreases as the platform moves on.
        (0.5 * (looks as f64 - 1.0) - look as f64) * self.beam_width()
    }

    /// Sine of the angle at which the beam sees `x`, and when it does.
    pub fn beam_centre(&self, x: Vec3) -> Result<(f64, f64)> {
        let time = time_at_sine(self.orbit, x, 0.0, self.recorded.0)?;
        self.find_beam_centre(self.orbit, x, time, 5)
    }

    /// [`Self::beam_centre`], from a first `time`. The wanted sine changes so slowly along
    /// the orbit that every step makes the error some 1000 times smaller.
    fn find_beam_centre(
        &self,
        orbit: &impl Ephemeris,
        x: Vec3,
        mut time: f64,
        steps: usize,
    ) -> Result<(f64, f64)> {
        let mut sine = 0.0;
        for _ in 0..steps {
            let state = orbit.state(time)?;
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
            } + self.look_offset();
            time = time_at_sine(orbit, x, sine, time)?;
        }
        Ok((sine, time))
    }

    /// When the processed beam sees `x`, and for which share of that it was recorded.
    pub fn pass(&self, x: Vec3) -> Result<Pass> {
        let (sine, time) = self.beam_centre(x)?;
        let (start, end) = self.aperture(x, (sine, time))?;
        // As for a pixel that is focused.
        let (_, ionosphere) = self.through_ionosphere(vec![x])?;
        let delays = self.delays(&[x], &self.antennas(&[(start, end)])?, &ionosphere);
        let delay = delays.first().copied().unwrap_or(0.0);
        Ok(Pass {
            time,
            start,
            end,
            coverage: self.coverage(x, (start, end), delay)?.into(),
        })
    }

    /// When the beam around `centre` starts and stops to see `x`.
    fn aperture(&self, x: Vec3, (centre, time): (f64, f64)) -> Result<(f64, f64)> {
        let half = 0.5 * self.beam_width();
        // The sine decreases as the platform moves on.
        let first = time_at_sine(&self.dense, x, centre + half, time)?;
        let last = time_at_sine(&self.dense, x, centre - half, time)?;
        Ok((first, last))
    }

    /// Focuses `pixels`, which should be close to each other, as all pulses needed are held
    /// in memory.
    pub fn focus(&self, backend: &Backend, pixels: &[Vec3]) -> Result<Block> {
        let prepared = self.prepare(&mut EchoCache::default(), pixels.to_vec())?;
        self.project(backend, prepared)
    }

    /// Range samples and pulses that `pixels` need.
    pub fn echoes_needed(&self, pixels: &[Vec3]) -> Result<(Range<usize>, Range<usize>)> {
        let Some(&middle) = pixels.get(pixels.len() / 2) else {
            return Ok((0..0, 0..0));
        };
        let (moved, ionosphere) = self.through_ionosphere(pixels.to_vec())?;
        let pixels = &moved[..];
        let beams = self.beams(pixels, self.beam_centre(middle)?)?;
        let apertures = self.apertures(pixels, &beams)?;
        let delays = self.delays(pixels, &self.antennas(&apertures)?, &ionosphere);
        let samples = self.samples(pixels, &apertures, &delays)?;
        Ok((samples, self.pulses(&apertures)))
    }

    /// Divides the columns of `grid`, to be processed in blocks of `block` pixels a side,
    /// into strips whose [`EchoCache`] takes no more than about `memory` bytes. Such a
    /// cache serves all blocks of a strip if they are processed row by row. Strips are at
    /// least one block wide, whatever that takes.
    pub fn strips(
        &self,
        grid: &Grid,
        block: usize,
        side: LookSide,
        ground: &dyn Heights,
        memory: usize,
    ) -> Result<Vec<Strip>> {
        /// Samples added on both sides, for terrain between the pixels looked at: 200 m.
        const MARGIN: usize = 32;
        let (rows, columns) = grid.shape();
        let part = |i: usize, n: usize| i * block..((i + 1) * block).min(n);
        // Some rows are enough, as echoes move smoothly from row to row.
        let row_blocks = rows.div_ceil(block);
        let step = row_blocks.div_ceil(16);
        let mut some: Vec<usize> = (0..row_blocks).step_by(step).collect();
        some.push(row_blocks - 1);
        // Of each column of blocks, the samples, and the most pulses at a time.
        let needs: Vec<(Range<usize>, usize)> = (0..columns.div_ceil(block))
            .into_par_iter()
            .map(|c| {
                // Nothing yet: the start is after any end.
                let none = Range {
                    start: usize::MAX,
                    end: 0,
                };
                let mut need = (none, 0);
                for &r in &some {
                    let (rows, columns) = (part(r, rows), part(c, columns));
                    let mut pixels = Vec::new();
                    let ends = |r: &Range<usize>| [r.start, (r.start + r.end) / 2, r.end - 1];
                    for row in ends(&rows) {
                        for column in ends(&columns) {
                            let one = (row..row + 1, column..column + 1);
                            pixels.extend(grid.pixels(one, &self.dense, side, ground)?);
                        }
                    }
                    let (samples, pulses) = self.echoes_needed(&pixels)?;
                    if !samples.is_empty() {
                        need.0 = need.0.start.min(samples.start)..need.0.end.max(samples.end);
                    }
                    need.1 = need.1.max(pulses.len());
                }
                Ok(need)
            })
            .collect::<Result<_>>()?;
        let join = |needs: &[(Range<usize>, usize)]| {
            let start = needs.iter().map(|n| n.0.start).min().unwrap_or(0);
            let end = needs.iter().map(|n| n.0.end).max().unwrap_or(0);
            let pulses = needs.iter().map(|n| n.1).max().unwrap_or(0);
            let end = (end + MARGIN).min(self.channel.n_samples());
            (start.min(end).saturating_sub(MARGIN)..end, pulses)
        };
        let bytes = |need: &(Range<usize>, usize)| {
            let samples = need.0.len() * self.settings.interpolation.factor();
            // Segments at both ends are only partly used.
            let raw = match self.settings.balance {
                // At most three segments at a time.
                Balance::Resampled => 3 * SEGMENT * need.0.len(),
                _ => 0,
            };
            ((need.1 + 2 * SEGMENT) * samples + raw) * size_of::<Complex32>()
        };
        let fits = |width: &usize| {
            needs
                .chunks(*width)
                .all(|part| bytes(&join(part)) <= memory)
        };
        let width = (1..=needs.len()).rev().find(fits).unwrap_or(1);
        let strips = needs.chunks(width).enumerate().map(|(i, part)| {
            let (window, _) = join(part);
            Strip {
                columns: i * width * block..((i + 1) * width * block).min(columns),
                window: (!window.is_empty()).then_some(window),
            }
        });
        Ok(strips.collect())
    }

    /// [`Self::beam_centre`] of each pixel, given that of one near them.
    fn beams(&self, pixels: &[Vec3], (_, time): (f64, f64)) -> Result<Vec<(f64, f64)>> {
        // `time` is off by less than a second.
        let beam = |&x: &Vec3| self.find_beam_centre(&self.dense, x, time, 3);
        pixels.par_iter().map(beam).collect()
    }

    fn apertures(&self, pixels: &[Vec3], beams: &[(f64, f64)]) -> Result<Vec<(f64, f64)>> {
        let pairs = pixels.par_iter().zip(beams);
        pairs.map(|(&x, &beam)| self.aperture(x, beam)).collect()
    }

    /// The platform at the middle of each aperture.
    fn antennas(&self, apertures: &[(f64, f64)]) -> Result<Vec<StateVector>> {
        let middle = |&(first, last): &(f64, f64)| Ok(self.dense.state(0.5 * (first + last))?);
        apertures.par_iter().map(middle).collect()
    }

    /// Delay of the atmosphere for each pixel, seen from `antennas`, m; empty without. That
    /// of the `ionosphere`, if not empty, is added.
    fn delays(&self, pixels: &[Vec3], antennas: &[StateVector], ionosphere: &[f64]) -> Vec<f64> {
        if !self.settings.troposphere {
            return ionosphere.to_vec();
        }
        let pairs = pixels.par_iter().zip(antennas);
        let mut delays: Vec<f64> = pairs
            .map(|(&x, a)| dry_troposphere(a.position, x))
            .collect();
        for (delay, more) in delays.iter_mut().zip(ionosphere) {
            *delay += more;
        }
        delays
    }

    /// What the ionosphere does to the image of `x`: delay in range, m, and in the time along
    /// the track, s. `None` if it is not corrected for.
    pub fn ionosphere(&self, x: Vec3) -> Result<Option<(f64, f64)>> {
        let Some(ionosphere) = &self.settings.ionosphere else {
            return Ok(None);
        };
        let time = time_at_sine(self.orbit, x, 0.0, self.recorded.0)?;
        self.ionosphere_at(ionosphere, x, time).map(Some)
    }

    /// The same, for a pixel at zero Doppler at `time`.
    fn ionosphere_at(&self, ionosphere: &Ionosphere, x: Vec3, time: f64) -> Result<(f64, f64)> {
        let state = self.orbit.state(time)?;
        let (profile, frequency) = (&ionosphere.profile, self.channel.centre_frequency());
        let shift = if ionosphere.azimuth {
            let range = state.position.distance(x);
            profile.azimuth_shift(time, range, state.velocity.norm(), frequency)
        } else {
            0.0
        };
        Ok((profile.delay(time, state.position, x, frequency), shift))
    }

    /// Where along the track the echoes of `pixels` seem to come from, and their delay in
    /// the ionosphere, m. The same pixels, and nothing, without a correction for it.
    fn through_ionosphere(&self, pixels: Vec<Vec3>) -> Result<(Vec<Vec3>, Vec<f64>)> {
        let Some(ionosphere) = &self.settings.ionosphere else {
            return Ok((pixels, Vec::new()));
        };
        let Some(&middle) = pixels.get(pixels.len() / 2) else {
            return Ok((pixels, Vec::new()));
        };
        let guess = time_at_sine(self.orbit, middle, 0.0, self.recorded.0)?;
        let moved = pixels.into_par_iter().map(|x| {
            let time = time_at_sine(self.orbit, x, 0.0, guess)?;
            let (delay, shift) = self.ionosphere_at(ionosphere, x, time)?;
            // Turned with the platform around the centre of the Earth, which keeps the range
            // at zero Doppler: to 1 mm for a shift of 0.1 ms, 0.7 m.
            let state = self.orbit.state(time)?;
            let (p, v) = (state.position, state.velocity);
            let turn = p.cross(v) * (1.0 / p.dot(p));
            Ok((x + turn.cross(x) * shift, delay))
        });
        let moved: Vec<(Vec3, f64)> = moved.collect::<Result<_>>()?;
        Ok(moved.into_iter().unzip())
    }

    /// Pulses during any of the apertures, with a few more on either side.
    fn pulses(&self, apertures: &[(f64, f64)]) -> Range<usize> {
        let (first, last) = hull(apertures);
        let times = &self.sent;
        let begin = times.partition_point(|&t| t < first).saturating_sub(8);
        let end = (times.partition_point(|&t| t <= last) + 8).min(times.len());
        begin..end
    }

    /// Raw samples to read for `pixels`.
    fn samples(
        &self,
        pixels: &[Vec3],
        apertures: &[(f64, f64)],
        delays: &[f64],
    ) -> Result<Range<usize>> {
        // Ranges, checked at some times for every pixel.
        let (first, last) = hull(apertures);
        let positions = (0..=16)
            .map(|i| {
                let t = first + (last - first) * f64::from(i) / 16.0;
                Ok(self.orbit.state(t)?.position)
            })
            .collect::<Result<Vec<Vec3>>>()?;
        let (near, far) = pixels
            .par_iter()
            .enumerate()
            .flat_map_iter(|(i, &x)| {
                let delay = delays.get(i).copied().unwrap_or(0.0);
                positions.iter().map(move |p| p.distance(x) + delay)
            })
            .fold(|| (f64::MAX, f64::MIN), |(a, b), r| (a.min(r), b.max(r)))
            .reduce(|| (f64::MAX, f64::MIN), |a, b| (a.0.min(b.0), a.1.max(b.1)));
        // The bistatic range is up to 1 m longer; a sample is several metres. The kernel
        // reaches half its length, and if the samples are made finer first, the ends are
        // less exact (`rangecomp`).
        let margin = (Interpolation::REFERENCE.taps() + 8) as f64;
        let index = |range: f64| (range - self.range_of_lag(0)) / self.spacing();
        let total = self.channel.n_samples();
        let clip = |v: f64| v.clamp(0.0, total as f64) as usize;
        Ok(clip(index(near) - margin)..clip(index(far) + margin + self.replica_len()? as f64))
    }

    fn replica(&self) -> Result<Replica> {
        let chirp = self.channel.chirp()?;
        Ok(chirp.nisar_replica(self.channel.sample_rate()))
    }

    fn replica_len(&self) -> Result<usize> {
        Ok(self.replica()?.samples.len())
    }

    /// Does everything for a block up to the back-projection: finds the pulses and
    /// samples it needs, reads and compresses those not in the `cache`, and forgets
    /// those there that it does not need. The pixels should be close to each other, see
    /// [`Self::focus`].
    pub fn prepare(&self, cache: &mut EchoCache, pixels: Vec<Vec3>) -> Result<Prepared> {
        let mut profile = Profile::default();
        let (pixels, ionosphere) =
            profile.time("atmosphere", || self.through_ionosphere(pixels))?;
        let Some(&middle) = pixels.get(pixels.len() / 2) else {
            return Err(FocusError::Geometry("no pixels".into()));
        };
        let (sine, centre_time) = self.beam_centre(middle)?;
        let beams = profile.time("apertures", || self.beams(&pixels, (sine, centre_time)))?;
        let apertures = profile.time("apertures", || self.apertures(&pixels, &beams))?;
        let state = self.orbit.state(centre_time)?;
        let antennas = profile.time("apertures", || self.antennas(&apertures))?;
        let delays = profile.time("atmosphere", || {
            self.delays(&pixels, &antennas, &ionosphere)
        });
        let coverage = profile.time("coverage", || {
            let delay = |i: usize| delays.get(i).copied().unwrap_or(0.0);
            (pixels.par_iter().zip(&apertures).enumerate())
                .map(|(i, (&x, &aperture))| self.coverage(x, aperture, delay(i)))
                .collect::<Result<Vec<f32>>>()
        })?;
        let pulses = self.pulses(&apertures);
        let nothing = pulses.len() <= 16 || coverage.iter().all(|&c| c == 0.0);
        let block = Block {
            image: Vec::new(),
            coverage,
            pulses: pulses.clone(),
            used_pulses: 0,
            samples: 0..0,
            doppler: 2.0 * state.velocity.norm() * sine / self.wavelength(),
            pixel_pulses: 0,
            profile,
        };
        let mut prepared = Prepared {
            pixels,
            block,
            echoes: None,
        };
        if nothing {
            prepared.block.pulses = pulses.start..pulses.start;
            return Ok(prepared);
        }
        let (pixels, block) = (&prepared.pixels, &mut prepared.block);
        let samples = block
            .profile
            .time("coverage", || self.samples(pixels, &apertures, &delays))?;
        block.samples = samples.clone();
        if samples.len() < self.replica_len()? {
            return Ok(prepared);
        }
        self.load(cache, &pulses, &samples, &mut block.profile)?;

        let (data, times) = block
            .profile
            .time("gather pulses", || self.gather(cache, &pulses, &samples))?;
        block.used_pulses = times.len();
        if times.len() < 4 {
            return Ok(prepared);
        }
        let mut factors = block.profile.time("factors of the pixels", || {
            self.factors(pixels, &apertures, &antennas, &times)
        })?;
        // The back-projection takes the delay for a longer way. That is right for where the
        // echo is, but the phase of the ionosphere is to stay as it is.
        let per_metre = -4.0 * std::f64::consts::PI / self.wavelength();
        for (factor, delay) in factors.iter_mut().zip(&ionosphere) {
            *factor *= Complex64::cis(per_metre * delay);
        }
        let trajectory = block.profile.time("trajectory", || {
            Trajectory::from_path(times, |t| {
                // Checked in `new`.
                self.orbit
                    .state(t)
                    .map_or(Vec3::new(f64::NAN, f64::NAN, f64::NAN), |s| s.position)
            })
        });
        let corrections = beams.iter().enumerate().map(|(i, beam)| Correction {
            delay: delays.get(i).copied().unwrap_or(0.0),
            squint: beam.0 - sine,
        });
        let corrections = corrections.collect();
        prepared.echoes = Some(Echoes {
            data,
            trajectory,
            config: BackprojectionConfig {
                timing: self.settings.timing,
                beam: Some(Beam {
                    centre: sine,
                    width: self.beam_width(),
                    window: self.settings.azimuth_window,
                }),
                normalisation: Normalisation::Weights,
            },
            corrections,
            factors,
        });
        Ok(prepared)
    }

    /// Back-projects a prepared block.
    pub fn project(&self, backend: &Backend, prepared: Prepared) -> Result<Block> {
        let Prepared {
            pixels,
            mut block,
            echoes,
        } = prepared;
        let Some(echoes) = echoes else {
            block.image = vec![Complex64::ZERO; pixels.len()];
            return Ok(block);
        };
        let (data, trajectory, config) = (&echoes.data, &echoes.trajectory, &echoes.config);
        let (corrections, kernel) = (&echoes.corrections, &self.kernel);
        let start = std::time::Instant::now();
        block.image = match backend {
            Backend::Cpu => {
                block.pixel_pulses = (pixels.len() * trajectory.len()) as u64;
                bp_cpu::backproject_corrected(
                    data,
                    trajectory,
                    &pixels,
                    corrections,
                    kernel,
                    config,
                )
            }
            Backend::Vulkan(vulkan) => {
                let (image, stats) = vulkan.backproject_corrected(
                    data,
                    trajectory,
                    &pixels,
                    corrections,
                    kernel,
                    config,
                )?;
                block.profile.merge(&stats.profile);
                block.pixel_pulses = stats.pixel_pulses;
                image
            }
        };
        block.profile.add(BACK_PROJECTION, start.elapsed());
        block
            .image
            .par_iter_mut()
            .zip(&echoes.factors)
            .for_each(|(v, factor)| *v *= factor);
        Ok(block)
    }

    /// What the back-projected pixels are to be multiplied by: the calibration as far as
    /// it is not in the echoes, and the density of the pulses, sent at `times`, in the
    /// aperture. `antennas` are those at the middle of the apertures.
    fn factors(
        &self,
        pixels: &[Vec3],
        apertures: &[(f64, f64)],
        antennas: &[StateVector],
        times: &[f64],
    ) -> Result<Vec<Complex64>> {
        let calibration = self.settings.calibration.as_ref();
        let gain = calibration.map(|c| self.radiometric_gain(c)).transpose()?;
        let balanced = self.settings.balance != Balance::None;
        let factor = |((&x, aperture), state): ((&Vec3, &(f64, f64)), &StateVector)| {
            // The weights of pulses are to be 1 on average over the aperture.
            let density = if balanced {
                self.interval / mean_interval(times, *aperture).unwrap_or(self.interval)
            } else {
                1.0
            };
            let Some(gain) = gain else {
                return Complex64::from(density);
            };
            let speed = state.velocity.norm();
            // Of the beam over the ground, and time the beam takes to pass.
            let ground_speed = speed * x.norm() / state.position.norm();
            let range = state.position.distance(x);
            let duration = self.beam_width() * range / ground_speed;
            let pixel = ground_speed / NISAR_LINE_FREQUENCY * self.spacing();
            gain * (density * duration / pixel.sqrt())
        };
        let pixels = pixels.par_iter().zip(apertures).zip(antennas);
        Ok(pixels.map(factor).collect())
    }

    /// Calibration factor, without what depends on the pixel. isce3 (`prep_rangecomp` in
    /// `focus.py`) uses a replica of unit energy and adds up the pulses, and then
    /// divides by the wavelength, the pulse frequency, the square roots of the
    /// time-bandwidth product and of the area of a pixel. Here pulses are averaged, and
    /// the filter divides by the energy of the replica, so its root is made up for.
    fn radiometric_gain(&self, calibration: &ChannelCalibration) -> Result<Complex64> {
        let chirp = self.channel.chirp()?;
        let replica = self.replica()?;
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
            None => nominal - replica_start(self.channel),
        }
    }

    fn coverage(&self, x: Vec3, (first, last): (f64, f64), delay: f64) -> Result<f32> {
        let length = self.channel.chirp_duration() * self.channel.sample_rate();
        let end = self.channel.n_samples() as f64 - length;
        // Independent of the interpolation, for the coverage to be so too.
        let margin = 0.5 * Interpolation::REFERENCE.taps() as f64;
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
            let range = self.dense.state(time)?.position.distance(x) + delay;
            let index = (range - self.range_of_lag(0)) / self.spacing();
            covered += usize::from(index >= margin && index <= end - margin);
        }
        let in_window = covered as f64 / COVERAGE_STEPS as f64;
        Ok(((to - from) / (last - first) * in_window) as f32)
    }

    /// Makes sure that the cache has the raw samples `samples` of `pulses`, compressed,
    /// and drops segments without any of these pulses.
    fn load(
        &self,
        cache: &mut EchoCache,
        pulses: &Range<usize>,
        samples: &Range<usize>,
        profile: &mut Profile,
    ) -> Result<()> {
        let join = |a: &Range<usize>, b: &Range<usize>| a.start.min(b.start)..a.end.max(b.end);
        let covered = cache.window.start <= samples.start && samples.end <= cache.window.end;
        if !covered {
            cache.segments.clear();
            cache.raw.clear();
            // Not less than before, for blocks further on to fit in as well.
            let known = cache.hint.take();
            cache.window = match known {
                Some(hint) => join(&hint, samples),
                None if cache.window.is_empty() => samples.clone(),
                None => join(&cache.window, samples),
            };
            cache.window.end = cache.window.end.min(self.channel.n_samples());
            let window = &cache.window;
            let echoes = |n: usize| {
                let ranges = self.echo_samples[n].iter();
                ranges
                    .map(|r| (r.start.max(window.start), r.end.min(window.end)))
                    .any(|r| r.0 < r.1)
            };
            cache.kept = (0..self.sent.len())
                .filter(|&n| match self.settings.balance {
                    Balance::Resampled => self.sources(n..n + 1).any(echoes),
                    _ => echoes(n),
                })
                .collect();
            cache.compressor = Some(profile.time("range compression", || {
                self.compressor(cache.window.clone())
            })?);
        }
        let needed = pulses.start / SEGMENT..(pulses.end - 1) / SEGMENT + 1;
        cache.segments.retain(|i, _| needed.contains(i));
        cache.raw.retain(|i, _| needed.contains(i));
        for i in needed {
            if !cache.segments.contains_key(&i) {
                let segment = self.segment(i, cache, profile)?;
                cache.segments.insert(i, segment);
            }
        }
        Ok(())
    }

    /// The range compression of the raw samples in `window`.
    fn compressor(&self, window: Range<usize>) -> Result<Compressor> {
        let replica = self.replica()?;
        let receive = self.channel.receive_window(window.start, window.len());
        let spectral = |shape| {
            Some(SpectralWindow {
                shape,
                bandwidth: self.channel.bandwidth(),
            })
        };
        let compressor = match self.settings.range_filter {
            RangeFilter::Kaiser(beta) => {
                Compressor::new(receive, &replica.with_kaiser_taper(beta), None, false)
            }
            RangeFilter::Window(shape) => {
                Compressor::new(receive, &replica, spectral(shape), false)
            }
            RangeFilter::Equalised(shape) => {
                Compressor::new(receive, &replica, spectral(shape), true)
            }
        };
        Ok(compressor.upsampling(self.settings.interpolation))
    }

    /// Makes segment `i`: reads or estimates its pulses, compresses and weights them.
    fn segment(&self, i: usize, cache: &mut EchoCache, profile: &mut Profile) -> Result<Segment> {
        let end = ((i + 1) * SEGMENT).min(self.sent.len());
        let pulses = i * SEGMENT..end;
        let first = cache.kept.partition_point(|&n| n < pulses.start);
        let last = cache.kept.partition_point(|&n| n < pulses.end);
        let segment = |len, samples| Segment {
            first,
            len,
            samples,
        };
        if first == last {
            return Ok(segment(0, Vec::new()));
        }
        let raw = if self.settings.balance == Balance::Resampled {
            self.resampled(pulses.clone(), cache, profile)?
        } else {
            self.read(pulses.clone(), &cache.window, profile)?.raw
        };
        let (window, kept) = (&cache.window, &cache.kept);
        let compressor = cache.compressor.as_ref().expect("made with the window");
        let compressed = profile.time("range compression", || compressor.compress(&raw));
        let mut samples = profile.time("balance", || {
            let invalid = |n: usize| {
                if pulses.contains(&n) {
                    compressed.invalid(n - pulses.start).to_vec()
                } else {
                    complement(&self.echo_samples[n], window)
                }
            };
            Balancer {
                compressed: &compressed,
                pulses: &pulses,
                kept,
                times: &self.sent,
                interval: self.interval,
                how: self.settings.balance,
            }
            .weighted(first..last, &invalid)
        });
        profile.time("pattern and calibration", || {
            self.correct(&kept[first..last], window.start, &mut samples);
        });
        Ok(segment(compressed.data.range_axis().len, samples))
    }

    /// Reads recorded `pulses`, and cleans them if asked to.
    fn read(
        &self,
        pulses: Range<usize>,
        window: &Range<usize>,
        profile: &mut Profile,
    ) -> Result<RawBlock> {
        let block = match &self.settings.cleaning {
            Some(cleaning) => profile.time("read and clean", || {
                cleaning.read(self.channel, pulses, window.clone())
            }),
            None => profile.time("read", || {
                let valid = &self.echo_samples[pulses.clone()];
                let options = ReadOptions::default();
                self.channel
                    .read_valid(pulses, window.clone(), options, valid)
            }),
        }?;
        Ok(block)
    }

    /// Of the echoes along the track at time `t`.
    fn correlation(&self, t: f64) -> Autocorrelation {
        // The dense orbit covers more than this.
        let state = self.dense.state(t.clamp(self.recorded.0, self.recorded.1));
        let speed = state.map_or(f64::NAN, |s| s.velocity.norm());
        Autocorrelation::new(NISAR_ANTENNA_LENGTH, speed)
    }

    /// Recorded pulses from which `pulses` at regular intervals are estimated.
    fn sources(&self, pulses: Range<usize>) -> Range<usize> {
        let near = |n: usize| {
            let t = self.sent[n];
            neighbours(self.channel.times(), t, self.correlation(t).reach)
        };
        near(pulses.start).start..near(pulses.end - 1).end
    }

    /// Estimates `pulses` at regular intervals in the window of the cache, which keeps the raw
    /// pulses that the next ones may need.
    fn resampled(
        &self,
        pulses: Range<usize>,
        cache: &mut EchoCache,
        profile: &mut Profile,
    ) -> Result<RawData> {
        let sources = self.sources(pulses.clone());
        let needed = sources.start / SEGMENT..sources.end.div_ceil(SEGMENT);
        cache.raw.retain(|i, _| needed.contains(i));
        for i in needed {
            if !cache.raw.contains_key(&i) {
                let end = ((i + 1) * SEGMENT).min(self.channel.n_pulses());
                let block = self.read(i * SEGMENT..end, &cache.window, profile)?;
                cache.raw.insert(i, block);
            }
        }
        let (window, raw) = (&cache.window, &cache.raw);
        Ok(profile.time("fill gaps", || {
            let recorded = |n: usize| {
                let block = &raw[&(n / SEGMENT)].raw;
                Recorded {
                    time: self.channel.times()[n],
                    samples: block.pulse(n % SEGMENT),
                    invalid: block.invalid(n % SEGMENT),
                }
            };
            let table = self.centroids.as_ref().expect("made in `new`");
            // As in isce3, that at the range where the sample would be the start of an echo.
            let doppler =
                |t: f64, i: usize| table.value(t, self.channel.slant_range(window.start + i));
            let times: Vec<(f64, Autocorrelation)> = (self.sent[pulses].iter())
                .map(|&t| (t, self.correlation(t)))
                .collect();
            let sent = self.channel.times();
            let (samples, unknown) = resample(&times, window.len(), sent, &recorded, &doppler);
            let receive = self.channel.receive_window(window.start, window.len());
            let mut raw = RawData::new(samples, receive, self.wavelength());
            for (n, ranges) in unknown.iter().enumerate() {
                raw.set_invalid(n, ranges);
            }
            raw
        }))
    }

    /// The recorded pulse with echoes that is nearest to pulse `n` of [`Self::sent`].
    fn nearest(&self, n: usize) -> usize {
        if self.settings.balance != Balance::Resampled {
            return n;
        }
        let times = self.channel.times();
        let t = self.sent[n];
        let echoes = |n: &usize| !self.echo_samples[*n].is_empty();
        let distance =
            |a: &usize, b: &usize| (times[*a] - t).abs().total_cmp(&(times[*b] - t).abs());
        let near = self.sources(n..n + 1).filter(echoes).min_by(distance);
        near.unwrap_or(n)
    }

    /// Divides compressed `pulses`, which start at raw sample `start`, by the pattern of
    /// the antenna, and calibrates them as far as that depends on the range of the echo.
    ///
    /// The samples have been prepared for the kernel of the interpolation by then, which
    /// is exact only for a factor that is the same all over the kernel. NISAR's weights on
    /// receive change in steps, and with the pattern 2x6 is off by 2e-4 rms instead of
    /// 4e-5 (`docs/performance.md`).
    fn correct(&self, pulses: &[usize], start: usize, echoes: &mut [Complex32]) {
        // The atmosphere delays an echo, but does not belong to its range here.
        let near = self.range_of_lag(start);
        let spacing = self.spacing() / self.settings.interpolation.factor() as f64;
        if let Some(pattern) = &self.settings.pattern {
            let sent = pulses.iter().map(|&n| (self.nearest(n), self.sent[n]));
            let sent: Vec<(usize, f64)> = sent.collect();
            pattern.remove(&sent, (near, spacing), echoes);
        }
        if let Some(calibration) = &self.settings.calibration {
            // The amplitude of echoes falls with the square of the range. The other
            // power of it is in the duration of the beam.
            let len = echoes.len() / pulses.len().max(1);
            echoes.par_chunks_mut(len.max(1)).for_each(|row| {
                for (i, v) in row.iter_mut().enumerate() {
                    let range = near + i as f64 * spacing;
                    *v *= (range / calibration.reference_range) as f32;
                }
            });
        }
    }

    /// The compressed echoes of the raw samples `samples` of `pulses`, from the cache,
    /// and when these pulses were sent.
    fn gather(
        &self,
        cache: &EchoCache,
        pulses: &Range<usize>,
        samples: &Range<usize>,
    ) -> Result<(RangeCompressedData, Vec<f64>)> {
        let kept = {
            let position = |pulse| cache.kept.partition_point(|&n| n < pulse);
            position(pulses.start)..position(pulses.end)
        };
        let times: Vec<f64> = cache.kept[kept.clone()]
            .iter()
            .map(|&n| self.sent[n])
            .collect();
        let factor = self.settings.interpolation.factor();
        let len = factor * (samples.len() - self.replica_len()?) + 1;
        let from = factor * (samples.start - cache.window.start);
        let mut gathered = vec![Complex32::ZERO; times.len() * len];
        gathered
            .par_chunks_mut(len)
            .zip(kept.clone())
            .for_each(|(row, k)| {
                let segment = &cache.segments[&(cache.kept[k] / SEGMENT)];
                let pulse = &segment.samples[(k - segment.first) * segment.len..][..segment.len];
                row.copy_from_slice(&pulse[from..from + len]);
            });
        let axis = RangeAxis {
            start: self.range_of_lag(samples.start),
            spacing: self.spacing() / factor as f64,
            len,
        };
        Ok((
            RangeCompressedData::new(gathered, axis, self.wavelength()),
            times,
        ))
    }
}

/// Range between the start of the pulse and the first sample of the replica, m. Negative if
/// the replica is longer.
fn replica_start(channel: &Channel) -> f64 {
    let (duration, rate) = (channel.chirp_duration(), channel.sample_rate());
    let half = nisar_half_length(duration, rate) as f64;
    0.5 * SPEED_OF_LIGHT * (0.5 * duration - half / rate)
}

/// [`Settings::range_delay`] that puts an image of band B where its echoes are, by a model
/// inferred from products, not documented (`docs/band-b.md`): the grid starts later than `slantRange`
/// says ([`Channel::range_start_error`]), the pulse is centred, and the delay is
/// [`EMPIRICAL_BAND_B_DELAY`]. Not what NISAR's RSLC products do.
///
/// # Errors
/// If the channel is not of band B, or the product lacks the telemetry.
pub fn aligned_band_b_delay(channel: &Channel) -> std::result::Result<f64, L0bError> {
    if channel.id().frequency != 'B' {
        let reason = format!("{} is not an image of band B", channel.id());
        return Err(L0bError::Request(reason));
    }
    let error = channel.range_start_error()?.ok_or_else(|| {
        let reason = format!("no RD, WD and sampleRateDBF for {}", channel.id());
        L0bError::Request(reason)
    })?;
    Ok(EMPIRICAL_BAND_B_DELAY - error - replica_start(channel))
}

/// Stage of [`Block::profile`] that is all of the back-projection. Those beginning with
/// `gpu:` are parts of it.
pub const BACK_PROJECTION: &str = "back-projection";

/// Mean interval between the `times`, which ascend, within the aperture `first` to
/// `last`. `None` if there are fewer than two.
fn mean_interval(times: &[f64], (first, last): (f64, f64)) -> Option<f64> {
    let begin = times.partition_point(|&t| t < first);
    let end = times.partition_point(|&t| t <= last);
    let inside = times.get(begin..end)?;
    let (&[from, .., to], n) = (inside, inside.len()) else {
        return None;
    };
    Some((to - from) / (n - 1) as f64)
}

/// `centroid` over the time and the ranges of the channel, for [`Balance::Resampled`]. Errors
/// matter little: it only has to be well within the Doppler spectrum. So the ground is the
/// ellipsoid.
fn centroids(
    channel: &Channel,
    orbit: &Orbit,
    centroid: &Centroid,
    recorded: (f64, f64),
) -> Result<DopplerTable> {
    let ends = |i| channel.slant_range(i);
    let ranges = (ends(0), ends(channel.n_samples().max(2) - 1));
    let (attitude, boresight) = match centroid {
        Centroid::Table(table) => return Ok(table.clone()),
        Centroid::Doppler(hertz) => {
            let ranges = vec![ranges.0, ranges.1];
            // One value, wherever it is asked for.
            let table = DopplerTable::new(vec![0.0, 1.0], ranges, vec![*hertz; 4]);
            return table.ok_or_else(|| FocusError::Geometry("no samples".into()));
        }
        Centroid::Attitude {
            attitude,
            boresight,
        } => (attitude, *boresight),
    };
    let state = orbit.state(recorded.0)?;
    let [_, _, forward] = attitude
        .axes(recorded.0)
        .ok_or_else(|| FocusError::Geometry(format!("no attitude at {} s", recorded.0)))?;
    let left = state.position.cross(state.velocity);
    let geometry = Geometry {
        orbit,
        attitude,
        side: if forward.dot(left) > 0.0 {
            LookSide::Left
        } else {
            LookSide::Right
        },
        ground: &ConstantHeight(0.0),
        wavelength: SPEED_OF_LIGHT / channel.centre_frequency(),
    };
    let table = geometry.doppler_centroid(recorded, ranges, boresight);
    table.map_err(FocusError::Geometry)
}

/// First start and last end.
fn hull(apertures: &[(f64, f64)]) -> (f64, f64) {
    let first = apertures.iter().map(|a| a.0).fold(f64::MAX, f64::min);
    let last = apertures.iter().map(|a| a.1).fold(f64::MIN, f64::max);
    (first, last)
}

/// Neighbours on either side that can stand in for a blind pulse.
const REACH: usize = 3;
/// Share of the energy around a pulse below which it is not raised further.
const LEAST_SHARE: f32 = 0.25;

/// Weights for the pulses of a segment.
struct Balancer<'a> {
    compressed: &'a Compressed,
    /// The pulses compressed.
    pulses: &'a Range<usize>,
    /// Numbers of all pulses with echoes, and the times of all pulses.
    kept: &'a [usize],
    times: &'a [f64],
    /// Interval of a pulse of weight 1.
    interval: f64,
    how: Balance,
}

impl Balancer<'_> {
    /// Interval that the pulse at position `k` of `kept` stands for: half way to the
    /// neighbours on both sides.
    fn weight(&self, k: usize) -> f32 {
        if matches!(self.how, Balance::None | Balance::Resampled) {
            return 1.0;
        }
        let (before, after) = (k.saturating_sub(1), (k + 1).min(self.kept.len() - 1));
        let length = self.times[self.kept[after]] - self.times[self.kept[before]];
        (length / (after - before).max(1) as f64 / self.interval) as f32
    }

    /// The weighted samples of the pulses at the positions `own` in `kept`, all in the
    /// segment, given the invalid raw samples of any pulse.
    fn weighted(
        &self,
        own: Range<usize>,
        invalid: &(dyn Fn(usize) -> Vec<Range<usize>> + Sync),
    ) -> Vec<Complex32> {
        let around = own.start.saturating_sub(REACH)..(own.end + REACH).min(self.kept.len());
        let weights: Vec<f32> = around.clone().map(|k| self.weight(k)).collect();
        let coverage: Vec<Vec<f32>> = match self.how {
            Balance::Gaps => around
                .clone()
                .into_par_iter()
                .map(|k| self.compressed.coverage_with(&invalid(self.kept[k])))
                .collect(),
            _ => Vec::new(),
        };
        let len = self.compressed.data.range_axis().len;
        let mut out = vec![Complex32::ZERO; own.len() * len];
        out.par_chunks_mut(len).zip(own).for_each(|(row, k)| {
            let pulse = self.compressed.data.pulse(self.kept[k] - self.pulses.start);
            let weight = weights[k - around.start];
            let Some(first) = coverage.first() else {
                for (o, v) in row.iter_mut().zip(pulse) {
                    *o = v * weight;
                }
                return;
            };
            // Weighted share of the energy that arrived in this and the pulses around.
            let mut share = vec![0.0f32; first.len()];
            let mut total = 0.0;
            for j in k.saturating_sub(REACH)..(k + REACH + 1).min(self.kept.len()) {
                let w = weights[j - around.start] * (REACH + 1 - j.abs_diff(k)) as f32;
                total += w;
                for (s, c) in share.iter_mut().zip(&coverage[j - around.start]) {
                    *s += w * c;
                }
            }
            for s in &mut share {
                *s = weight / (*s / total).max(LEAST_SHARE);
            }
            // One value per sample of the receiver; linear in between.
            let factor = if len > 1 {
                (len - 1) / (share.len() - 1)
            } else {
                1
            };
            for (i, (o, v)) in row.iter_mut().zip(pulse).enumerate() {
                let (whole, part) = (i / factor, i % factor);
                let mut gain = share[whole];
                if part > 0 {
                    gain += (share[whole + 1] - gain) * (part as f32 / factor as f32);
                }
                *o = v * gain;
            }
        });
        out
    }
}
