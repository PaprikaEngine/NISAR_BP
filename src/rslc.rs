//! Reader for NISAR Level-1 "RSLC" (range-Doppler single look complex) products,
//! as far as they are needed to focus the same scene and compare with them.
//!
//! Specification: JPL D-102268. `docs/real-data.md` has what was found in a real
//! product and in the software that made it, `focus.py` of isce3.
//!
//! # Conventions of the product
//!
//! - The image is on a grid of zero-Doppler time and slant range. The point on the
//!   ground of a pixel is that which is at this range at this time, on the surface
//!   the product was focused on (a DEM).
//! - Pixels carry the phase `-4π r / λ`, with `r` the slant range *of the grid* and
//!   `λ` from `processedCenterFrequency`: isce3 back-projects, which removes the
//!   phase of the distance, and multiplies the result by `exp(-j 4π r / λ)` to bring
//!   the range spectrum to zero frequency (`get_range_deramp`).

use std::{ops::Range, path::Path};

use hdf5::File;
use num_complex::Complex32;

use crate::{
    geolocation::{Attitude, LookSide},
    geometry::SPEED_OF_LIGHT,
    l0b::{self, L0bError, number, optional, unexpected, vector},
    orbit::Orbit,
    utc::UtcTime,
};

type Result<T> = std::result::Result<T, L0bError>;

/// Below `/science/LSAR` or `/science/SSAR`.
mod paths {
    pub const SWATHS: &str = "RSLC/swaths";
    pub const METADATA: &str = "RSLC/metadata";
    pub const PARAMETERS: &str = "RSLC/metadata/processingInformation/parameters";
    pub const CALIBRATION: &str = "RSLC/metadata/calibrationInformation";
    pub const TIME: &str = "zeroDopplerTime";
    pub const SLANT_RANGE: &str = "slantRange";
}

/// Bit of `inputDataExceptionMask` that marks fully focused pixels of `HH`; the
/// other polarisations follow in the order HV, VH, VV.
const VALID_HH: u16 = 256;

/// Sampling of an image in zero-Doppler time and slant range.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RadarGrid {
    /// Time of the first line, s since the epoch asked for.
    pub first_time: f64,
    pub line_interval: f64,
    pub lines: usize,
    /// Slant range of the first sample, m.
    pub near_range: f64,
    pub range_spacing: f64,
    pub samples: usize,
}

impl RadarGrid {
    pub fn time(&self, line: usize) -> f64 {
        self.first_time + line as f64 * self.line_interval
    }

    pub fn range(&self, sample: usize) -> f64 {
        self.near_range + sample as f64 * self.range_spacing
    }

    /// Part of the grid.
    pub fn window(&self, lines: Range<usize>, samples: Range<usize>) -> Self {
        Self {
            first_time: self.time(lines.start),
            lines: lines.len(),
            near_range: self.range(samples.start),
            samples: samples.len(),
            ..*self
        }
    }
}

/// Doppler centroid as a function of time and range, on a regular grid.
#[derive(Debug, Clone, PartialEq)]
pub struct DopplerTable {
    times: Vec<f64>,
    ranges: Vec<f64>,
    values: Vec<f64>,
}

impl DopplerTable {
    /// `values` run along the ranges first. `None` unless both axes have at least two
    /// increasing values and there is a value for each pair.
    pub fn new(times: Vec<f64>, ranges: Vec<f64>, values: Vec<f64>) -> Option<Self> {
        let sound = |axis: &[f64]| axis.len() >= 2 && axis.windows(2).all(|w| w[0] < w[1]);
        let complete = values.len() == times.len() * ranges.len();
        (sound(&times) && sound(&ranges) && complete).then_some(Self {
            times,
            ranges,
            values,
        })
    }

    /// Interpolated value, Hz, of the nearest point covered. The time is that at
    /// which the target is in the middle of the beam, not that of zero Doppler.
    pub fn value(&self, time: f64, range: f64) -> f64 {
        let place = |axis: &[f64], v: f64| {
            let last = axis.len() - 1;
            let v = v.clamp(axis[0], axis[last]);
            let after = axis.partition_point(|&a| a <= v).clamp(1, last);
            let share = (v - axis[after - 1]) / (axis[after] - axis[after - 1]);
            (after - 1, share)
        };
        let ((i, a), (j, b)) = (place(&self.times, time), place(&self.ranges, range));
        let at = |i: usize, j: usize| self.values[i * self.ranges.len() + j];
        (1.0 - a) * ((1.0 - b) * at(i, j) + b * at(i, j + 1))
            + a * ((1.0 - b) * at(i + 1, j) + b * at(i + 1, j + 1))
    }
}

/// An open product.
#[derive(Debug, Clone)]
pub struct RslcFile {
    file: File,
    band: &'static str,
}

impl RslcFile {
    pub fn open(path: &Path) -> Result<Self> {
        let name = path.display().to_string();
        let file = File::open(path).map_err(l0b::failed(&name))?;
        let band = l0b::paths::BANDS
            .into_iter()
            .find(|band| l0b::exists(&file, &format!("{band}/{}", paths::SWATHS)))
            .ok_or_else(|| unexpected(&name, "is not an RSLC product"))?;
        Ok(Self { file, band })
    }

    fn path(&self, group: &str, name: &str) -> String {
        format!("{}/{group}/{name}", self.band)
    }

    fn in_swath(&self, frequency: char, name: &str) -> String {
        self.path(paths::SWATHS, &format!("frequency{frequency}/{name}"))
    }

    /// Reference of the line times in the file.
    pub fn epoch(&self) -> Result<UtcTime> {
        l0b::epoch(&self.file, &self.path(paths::SWATHS, paths::TIME))
    }

    /// The orbit used for focusing, with times in seconds since `epoch`.
    pub fn orbit(&self, epoch: UtcTime) -> Result<Orbit> {
        l0b::read_orbit(&self.file, &self.path(paths::METADATA, "orbit"), epoch)
    }

    /// Kind of the orbit: `FOE` (forecast), `NOE`, `MOE`, `POE` (precise).
    pub fn orbit_type(&self) -> Result<String> {
        l0b::string(&self.file, &self.path(paths::METADATA, "orbit/orbitType"))
    }

    pub fn attitude(&self, epoch: UtcTime) -> Result<Attitude> {
        l0b::read_attitude(&self.file, &self.path(paths::METADATA, "attitude"), epoch)
    }

    pub fn look_side(&self) -> Result<LookSide> {
        l0b::read_look_side(&self.file, &self.path("identification", "lookDirection"))
    }

    /// Grid of the images of a frequency (`A` or `B`).
    pub fn grid(&self, frequency: char, epoch: UtcTime) -> Result<RadarGrid> {
        let (first_time, line_interval, lines) = {
            let path = self.path(paths::SWATHS, paths::TIME);
            let offset = l0b::epoch(&self.file, &path)?.seconds_since(epoch);
            let (first, spacing, n) = self.regular(&path)?;
            (first + offset, spacing, n)
        };
        let path = self.in_swath(frequency, paths::SLANT_RANGE);
        let (near_range, range_spacing, samples) = self.regular(&path)?;
        Ok(RadarGrid {
            first_time,
            line_interval,
            lines,
            near_range,
            range_spacing,
            samples,
        })
    }

    /// First value, spacing and number of the values of a uniform axis.
    fn regular(&self, path: &str) -> Result<(f64, f64, usize)> {
        let axis: Vec<f64> = vector(&self.file, path, None)?;
        let n = axis.len();
        if n < 2 {
            return Err(unexpected(path, "has less than two values"));
        }
        let spacing = (axis[n - 1] - axis[0]) / (n - 1) as f64;
        let uniform =
            |(i, v): (usize, &f64)| (v - axis[0] - i as f64 * spacing).abs() < 1e-3 * spacing.abs();
        if spacing.is_nan() || spacing <= 0.0 || !axis.iter().enumerate().all(uniform) {
            return Err(unexpected(path, "is not uniform and increasing"));
        }
        Ok((axis[0], spacing, n))
    }

    /// Centre frequency of the image, Hz. In mixed-mode products it can differ from
    /// that of the raw data.
    pub fn centre_frequency(&self, frequency: char) -> Result<f64> {
        let path = self.in_swath(frequency, "processedCenterFrequency");
        number(&self.file, &path)
    }

    pub fn wavelength(&self, frequency: char) -> Result<f64> {
        Ok(SPEED_OF_LIGHT / self.centre_frequency(frequency)?)
    }

    /// Doppler bandwidth that went into the image, Hz.
    pub fn azimuth_bandwidth(&self, frequency: char) -> Result<f64> {
        let path = self.in_swath(frequency, "processedAzimuthBandwidth");
        number(&self.file, &path)
    }

    /// Correction added to the slant range of the raw data, m: that common to all
    /// polarisations plus that of `polarisation`, such as `HV`.
    pub fn range_delay(&self, frequency: char, polarisation: &str) -> Result<f64> {
        let group = format!("frequency{frequency}");
        let common = self.path(paths::CALIBRATION, &format!("{group}/commonDelay"));
        let own = format!("{group}/{polarisation}/differentialDelay");
        let own = self.path(paths::CALIBRATION, &own);
        Ok(number(&self.file, &common)? + number(&self.file, &own)?)
    }

    /// Phase correction of a polarisation, rad.
    pub fn phase_offset(&self, frequency: char, polarisation: &str) -> Result<f64> {
        let name = format!("frequency{frequency}/{polarisation}/differentialPhase");
        number(&self.file, &self.path(paths::CALIBRATION, &name))
    }

    /// Doppler centroid used for focusing, with times in seconds since `epoch`.
    pub fn doppler(&self, frequency: char, epoch: UtcTime) -> Result<DopplerTable> {
        let group = format!("frequency{frequency}");
        let path = |name| self.path(paths::PARAMETERS, &format!("{group}/{name}"));
        let time_path = path(paths::TIME);
        let offset = l0b::epoch(&self.file, &time_path)?.seconds_since(epoch);
        let times: Vec<f64> = vector(&self.file, &time_path, None)?;
        let ranges: Vec<f64> = vector(&self.file, &path(paths::SLANT_RANGE), None)?;
        let value_path = path("dopplerCentroid");
        let data = l0b::dataset(&self.file, &value_path)?;
        if data.shape() != [times.len(), ranges.len()] || times.len() < 2 || ranges.len() < 2 {
            let reason = format!("unexpected shape {:?}", data.shape());
            return Err(unexpected(&value_path, reason));
        }
        Ok(DopplerTable {
            times: times.iter().map(|t| t + offset).collect(),
            ranges,
            values: data.read_raw().map_err(l0b::failed(&value_path))?,
        })
    }

    /// Part of an image, row by row.
    pub fn read(
        &self,
        frequency: char,
        polarisation: &str,
        lines: Range<usize>,
        samples: Range<usize>,
    ) -> Result<Vec<Complex32>> {
        let path = self.in_swath(frequency, polarisation);
        let data = l0b::dataset(&self.file, &path)?;
        Self::check(&data.shape(), &path, &lines, &samples)?;
        let values = data
            .read_slice_2d((lines, samples))
            .map_err(l0b::failed(&path))?;
        Ok(values.into_iter().collect())
    }

    /// Which pixels the product declares fully focused; `None` if it does not say.
    pub fn fully_focused(
        &self,
        frequency: char,
        polarisation: &str,
        lines: Range<usize>,
        samples: Range<usize>,
    ) -> Result<Option<Vec<bool>>> {
        let order = ["HH", "HV", "VH", "VV"];
        let Some(bit) = order.iter().position(|p| *p == polarisation) else {
            return Ok(None);
        };
        let path = self.in_swath(frequency, "inputDataExceptionMask");
        let Some(data) = optional(l0b::dataset(&self.file, &path))? else {
            return Ok(None);
        };
        Self::check(&data.shape(), &path, &lines, &samples)?;
        let values = data
            .read_slice_2d::<u16, _>((lines, samples))
            .map_err(l0b::failed(&path))?;
        let bit = VALID_HH << bit;
        Ok(Some(values.into_iter().map(|v| v & bit != 0).collect()))
    }

    fn check(
        shape: &[usize],
        path: &str,
        lines: &Range<usize>,
        samples: &Range<usize>,
    ) -> Result<()> {
        let [rows, columns] = shape[..] else {
            return Err(unexpected(path, format!("unexpected shape {shape:?}")));
        };
        let empty = lines.is_empty() || samples.is_empty();
        if empty || lines.end > rows || samples.end > columns {
            let reason = format!("lines {lines:?}, samples {samples:?} of {path}, {shape:?}");
            return Err(L0bError::Request(reason));
        }
        Ok(())
    }
}
