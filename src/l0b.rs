//! Reader for NISAR Level-0B "RRSD" (radar raw signal data) products.
//!
//! The layout follows the product specification JPL D-102267 Rev G and the reader
//! of isce3; `docs/l0b.md` gives the source of every item and what is still
//! uncertain. All names are in [`paths`]. `examples/l0b_info.rs` prints what a
//! file contains, for comparison.
//!
//! Products are tens of gigabytes. Opening one reads only metadata, opening a
//! [`Channel`] its pulse times, and [`Channel::read`] the block it is asked for.
//!
//! # From a product to focused data
//!
//! ```no_run
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use nisar_bp::{l0b::L0bFile, rangecomp::compress};
//!
//! let file = L0bFile::open("NISAR_L0_PR_RRSD_....h5".as_ref())?;
//! let id = file.channels()?[0];
//! let channel = file.channel(id)?;
//! let orbit = file.orbit(channel.epoch())?;
//! let block = channel.read(1000..5000, 0..channel.n_samples())?;
//! let replica = channel.chirp()?.replica(channel.sample_rate());
//! let compressed = compress(&block.raw, &replica, None);
//! // Half the two-way delay of the scene centre; see `Orbit::trajectory`.
//! let delay = channel.slant_range(channel.n_samples() / 2) / 299_792_458.0;
//! let times: Vec<f64> = block.times.iter().map(|t| t + delay).collect();
//! let trajectory = orbit.trajectory(&times)?;
//! # Ok(()) }
//! ```
//!
//! # Conventions of the product
//!
//! - `slantRange` is `c t / 2` with `t` counted from the *start* of the transmitted
//!   pulse. The time reference of [`Chirp`] is its centre, so the
//!   [`ReceiveWindow`] of a block starts half a pulse length earlier than
//!   `2 slantRange / c`.
//! - Samples are pairs of 16-bit indices into a table (`BFPQLUT`).
//! - The phase of the samples refers to the opening of the receive window;
//!   `basebandPhaseCorrection` refers it to the transmission.
//! - Valid samples are given as `[start, end)` per sub-swath and pulse.

use std::{fmt, ops::Range, path::Path};

use hdf5::{
    Container, Dataset, File, H5Type,
    types::{FixedAscii, FixedUnicode, TypeDescriptor, VarLenAscii, VarLenUnicode},
};
use num_complex::Complex32;
use rayon::prelude::*;

pub use crate::geolocation::LookSide;
use crate::{
    geolocation::Attitude,
    geometry::{SPEED_OF_LIGHT, Vec3},
    orbit::{Orbit, StateVector},
    rangecomp::{Chirp, ChirpDirection, RawData, ReceiveWindow},
    utc::UtcTime,
};

/// Names of groups, datasets and attributes. To adapt the reader to a product
/// that names things differently, change them here.
pub mod paths {
    /// Groups of the two radars; the first one present is read.
    pub const BANDS: [&str; 2] = ["/science/LSAR", "/science/SSAR"];

    // Below the band group.
    pub const IDENTIFICATION: &str = "identification";
    pub const SWATHS: &str = "RRSD/swaths";
    pub const ORBIT: &str = "RRSD/lowRateTelemetry/orbit";
    pub const ATTITUDE: &str = "RRSD/lowRateTelemetry/attitude";

    // In the identification group.
    pub const LOOK_DIRECTION: &str = "lookDirection";
    pub const START_TIME: &str = "zeroDopplerStartTime";
    pub const END_TIME: &str = "zeroDopplerEndTime";

    // Subgroups of the swaths group, followed by one letter each.
    pub const FREQUENCY: &str = "frequency";
    pub const TX: &str = "tx";
    pub const RX: &str = "rx";

    // In the transmit polarisation group.
    pub const CENTRE_FREQUENCY: &str = "centerFrequency";
    pub const RANGE_BANDWIDTH: &str = "rangeBandwidth";
    pub const CHIRP_DURATION: &str = "chirpDuration";
    pub const CHIRP_SLOPE: &str = "chirpSlope";
    pub const CHIRP_WAVEFORM: &str = "chirpWaveform";
    pub const SLANT_RANGE: &str = "slantRange";
    pub const SLANT_RANGE_SPACING: &str = "slantRangeSpacing";
    pub const NOMINAL_PRF: &str = "nominalAcquisitionPRF";
    /// Pulse times. The second spelling occurs in old files.
    pub const PULSE_TIME: [&str; 2] = ["UTCtime", "UTCTime"];
    pub const RANGE_LINE_INDEX: &str = "rangeLineIndex";
    pub const SUB_SWATH_COUNT: &str = "numberOfSubSwaths";
    /// Followed by the number of the sub-swath, from 1.
    pub const VALID_SAMPLES: &str = "validSamplesSubSwath";
    pub const CAL_TYPE: &str = "calType";

    // In the receive polarisation group, next to the samples (`HH`, `HV`, ...).
    pub const LUT: &str = "BFPQLUT";
    pub const PHASE_CORRECTION: &str = "basebandPhaseCorrection";
    pub const PULSE_VALID: &str = "pulseHasValidSamples";
    /// Per pulse and receiver, when the receive window opens: round trip and offset, ticks.
    pub const WINDOW_OPENING: [&str; 2] = ["RD", "WD"];
    /// Clock of these, Hz.
    pub const WINDOW_CLOCK: &str = "sampleRateDBF";
    /// Attribute of the samples.
    pub const RECEIVE_ONLY: &str = "isReceiveOnly";

    // In the attitude group, besides the time.
    pub const QUATERNIONS: &str = "quaternions";

    // In the orbit group.
    pub const TIME: &str = "time";
    pub const POSITION: &str = "position";
    pub const VELOCITY: &str = "velocity";
    /// Attribute of time datasets, `seconds since <epoch>`.
    pub const UNITS: &str = "units";
}

/// Why something could not be read.
#[derive(Debug)]
pub enum L0bError {
    /// `path` is not in the file: `missing` is its first part that does not exist.
    Missing { path: String, missing: String },
    /// The HDF5 library failed on `path`.
    Hdf5 { path: String, source: hdf5::Error },
    /// `path` exists but is not what was expected.
    Unexpected { path: String, reason: String },
    /// The caller asked for something impossible.
    Request(String),
}

impl fmt::Display for L0bError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Missing { path, missing } if path == missing => {
                write!(f, "{path} does not exist")
            }
            Self::Missing { path, missing } => {
                write!(f, "{path} does not exist ({missing} is missing)")
            }
            Self::Hdf5 { path, source } => write!(f, "cannot read {path}: {source}"),
            Self::Unexpected { path, reason } => write!(f, "{path}: {reason}"),
            Self::Request(reason) => f.write_str(reason),
        }
    }
}

impl std::error::Error for L0bError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Hdf5 { source, .. } => Some(source),
            _ => None,
        }
    }
}

pub(crate) type Result<T> = std::result::Result<T, L0bError>;

pub(crate) fn unexpected(path: &str, reason: impl Into<String>) -> L0bError {
    L0bError::Unexpected {
        path: path.into(),
        reason: reason.into(),
    }
}

/// For `map_err`.
pub(crate) fn failed(path: &str) -> impl Fn(hdf5::Error) -> L0bError + '_ {
    |source| L0bError::Hdf5 {
        path: path.into(),
        source,
    }
}

/// First part of the absolute `path` that does not exist.
fn first_missing(file: &File, path: &str) -> Option<String> {
    let ends = path.match_indices('/').map(|(i, _)| i).skip(1);
    ends.chain([path.len()])
        .map(|end| &path[..end])
        .find(|part| !file.link_exists(part))
        .map(String::from)
}

pub(crate) fn exists(file: &File, path: &str) -> bool {
    first_missing(file, path).is_none()
}

pub(crate) fn dataset(file: &File, path: &str) -> Result<Dataset> {
    if let Some(missing) = first_missing(file, path) {
        return Err(L0bError::Missing {
            path: path.into(),
            missing,
        });
    }
    file.dataset(path).map_err(failed(path))
}

pub(crate) fn optional<T>(result: Result<T>) -> Result<Option<T>> {
    match result {
        Ok(value) => Ok(Some(value)),
        Err(L0bError::Missing { .. }) => Ok(None),
        Err(error) => Err(error),
    }
}

/// A dataset with one element, whether scalar or an array.
pub(crate) fn scalar<T: H5Type + Copy>(file: &File, path: &str) -> Result<T> {
    let data = dataset(file, path)?;
    if data.size() != 1 {
        let reason = format!("expected one value, the shape is {:?}", data.shape());
        return Err(unexpected(path, reason));
    }
    Ok(data.read_raw::<T>().map_err(failed(path))?[0])
}

/// A numeric scalar that has to be finite.
pub(crate) fn number(file: &File, path: &str) -> Result<f64> {
    let value: f64 = scalar(file, path)?;
    if value.is_finite() {
        Ok(value)
    } else {
        Err(unexpected(path, format!("the value is {value}")))
    }
}

/// A whole vector, of length `len` if given.
pub(crate) fn vector<T: H5Type>(file: &File, path: &str, len: Option<usize>) -> Result<Vec<T>> {
    let data = dataset(file, path)?;
    let shape = data.shape();
    if shape.len() != 1 || len.is_some_and(|len| shape[0] != len) {
        let expected = len.map_or("one dimension".into(), |len| format!("shape [{len}]"));
        let reason = format!("expected {expected}, the shape is {shape:?}");
        return Err(unexpected(path, reason));
    }
    data.read_raw().map_err(failed(path))
}

/// Reads a string dataset or attribute of any of the four HDF5 kinds. Bytes that
/// are not UTF-8 are replaced.
pub fn read_strings(data: &Container) -> std::result::Result<Vec<String>, hdf5::Error> {
    /// Longest fixed-length string that can be read.
    const MAX: usize = 1 << 16;
    let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).trim_end().to_string();
    match data.dtype()?.to_descriptor()? {
        TypeDescriptor::FixedAscii(n) if n <= MAX => {
            let values = data.read_raw::<FixedAscii<MAX>>()?;
            Ok(values.iter().map(|s| text(s.as_bytes())).collect())
        }
        TypeDescriptor::FixedUnicode(n) if n <= MAX => {
            let values = data.read_raw::<FixedUnicode<MAX>>()?;
            Ok(values.iter().map(|s| text(s.as_bytes())).collect())
        }
        TypeDescriptor::VarLenAscii => {
            let values = data.read_raw::<VarLenAscii>()?;
            Ok(values.iter().map(|s| text(s.as_bytes())).collect())
        }
        TypeDescriptor::VarLenUnicode => {
            let values = data.read_raw::<VarLenUnicode>()?;
            Ok(values.iter().map(|s| text(s.as_bytes())).collect())
        }
        other => Err(format!("not a string of at most {MAX} bytes but {other}").into()),
    }
}

pub(crate) fn string(file: &File, path: &str) -> Result<String> {
    let data = dataset(file, path)?;
    let values = read_strings(&data).map_err(failed(path))?;
    values
        .into_iter()
        .next()
        .ok_or_else(|| unexpected(path, "is empty"))
}

/// Epoch in the `units` attribute of a time dataset.
pub(crate) fn epoch(file: &File, path: &str) -> Result<UtcTime> {
    let data = dataset(file, path)?;
    let name = format!("{path}@{}", paths::UNITS);
    if !data
        .attr_names()
        .map_err(failed(path))?
        .iter()
        .any(|a| a == paths::UNITS)
    {
        return Err(L0bError::Missing {
            path: name.clone(),
            missing: name,
        });
    }
    let units = data
        .attr(paths::UNITS)
        .and_then(|a| read_strings(&a))
        .map_err(failed(&name))?;
    UtcTime::from_units(units.first().map_or("", String::as_str))
        .map_err(|e| unexpected(&name, e.to_string()))
}

/// An image: frequency band and polarisation. Displays as e.g. `A/HV`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ChannelId {
    /// `A` or `B`.
    pub frequency: char,
    /// Transmitted polarisation, `H`, `V`, `L` or `R`.
    pub tx: char,
    /// Received polarisation, `H` or `V`.
    pub rx: char,
}

impl fmt::Display for ChannelId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}/{}{}", self.frequency, self.tx, self.rx)
    }
}

/// An open product.
#[derive(Debug, Clone)]
pub struct L0bFile {
    file: File,
    /// One of [`paths::BANDS`].
    band: &'static str,
}

impl L0bFile {
    pub fn open(path: &Path) -> Result<Self> {
        let name = path.display().to_string();
        let file = File::open(path).map_err(failed(&name))?;
        let band = paths::BANDS.into_iter().find(|band| exists(&file, band));
        let band = band.ok_or_else(|| {
            unexpected(
                &name,
                format!("contains none of {}", paths::BANDS.join(", ")),
            )
        })?;
        Ok(Self { file, band })
    }

    /// The underlying HDF5 file.
    pub fn hdf5(&self) -> &File {
        &self.file
    }

    pub(crate) fn path(&self, relative: &str) -> String {
        format!("{}/{relative}", self.band)
    }

    /// String from the identification group, such as `granuleId`.
    pub fn identification(&self, name: &str) -> Result<String> {
        string(
            &self.file,
            &self.path(&format!("{}/{name}", paths::IDENTIFICATION)),
        )
    }

    pub fn look_side(&self) -> Result<LookSide> {
        let path = format!("{}/{}", paths::IDENTIFICATION, paths::LOOK_DIRECTION);
        read_look_side(&self.file, &self.path(&path))
    }

    /// The images in the product, found by the names of the groups.
    pub fn channels(&self) -> Result<Vec<ChannelId>> {
        /// Letters following `prefix` in the names of the members of a group.
        fn letters(file: &File, path: &str, prefix: &str, allowed: &str) -> Result<Vec<char>> {
            if let Some(missing) = first_missing(file, path) {
                return Err(L0bError::Missing {
                    path: path.into(),
                    missing,
                });
            }
            let group = file.group(path).map_err(failed(path))?;
            let mut letters: Vec<char> = group
                .member_names()
                .map_err(failed(path))?
                .iter()
                .filter_map(|name| {
                    let mut rest = name.strip_prefix(prefix)?.chars();
                    let letter = rest.next()?;
                    (rest.next().is_none() && allowed.contains(letter)).then_some(letter)
                })
                .collect();
            letters.sort_unstable();
            Ok(letters)
        }

        let swaths = self.path(paths::SWATHS);
        let mut channels = Vec::new();
        for frequency in letters(&self.file, &swaths, paths::FREQUENCY, "AB")? {
            let group = format!("{swaths}/{}{frequency}", paths::FREQUENCY);
            for tx in letters(&self.file, &group, paths::TX, "HVLR")? {
                let group = format!("{group}/{}{tx}", paths::TX);
                for rx in letters(&self.file, &group, paths::RX, "HV")? {
                    channels.push(ChannelId { frequency, tx, rx });
                }
            }
        }
        if channels.is_empty() {
            return Err(unexpected(&swaths, "contains no images"));
        }
        Ok(channels)
    }

    /// Opens an image, reading its metadata and pulse times.
    pub fn channel(&self, id: ChannelId) -> Result<Channel> {
        Channel::open(self, id)
    }

    /// The orbit in the product, with times in seconds since `epoch`.
    ///
    /// The positions are those of the antenna phase centre, in ECEF, according to
    /// the specification (section 4.5.1).
    pub fn orbit(&self, epoch: UtcTime) -> Result<Orbit> {
        read_orbit(&self.file, &self.path(paths::ORBIT), epoch)
    }

    /// The orientation of the antenna, with times in seconds since `epoch`.
    pub fn attitude(&self, epoch: UtcTime) -> Result<Attitude> {
        read_attitude(&self.file, &self.path(paths::ATTITUDE), epoch)
    }
}

pub(crate) fn read_look_side(file: &File, path: &str) -> Result<LookSide> {
    let side = string(file, path)?;
    match side.to_ascii_lowercase().as_str() {
        "left" => Ok(LookSide::Left),
        "right" => Ok(LookSide::Right),
        _ => Err(unexpected(path, format!("unknown side {side:?}"))),
    }
}

/// `[n, N]` numbers.
fn rows<const N: usize>(file: &File, path: &str, n: usize) -> Result<Vec<[f64; N]>> {
    let data = dataset(file, path)?;
    if data.shape() != [n, N] {
        let reason = format!("expected shape {:?}, it is {:?}", [n, N], data.shape());
        return Err(unexpected(path, reason));
    }
    let values: Vec<f64> = data.read_raw().map_err(failed(path))?;
    Ok(values.as_chunks().0.to_vec())
}

/// Reads a group with `time`, `position` and `velocity`.
pub(crate) fn read_orbit(file: &File, group: &str, epoch: UtcTime) -> Result<Orbit> {
    let path = |name| format!("{group}/{name}");
    let time_path = path(paths::TIME);
    let times: Vec<f64> = vector(file, &time_path, None)?;
    let offset = self::epoch(file, &time_path)?.seconds_since(epoch);
    let positions = rows(file, &path(paths::POSITION), times.len())?;
    let velocities = rows(file, &path(paths::VELOCITY), times.len())?;
    let vectors = times
        .iter()
        .zip(positions.iter().zip(&velocities))
        .map(|(&time, (&[x, y, z], &[vx, vy, vz]))| StateVector {
            time: time + offset,
            position: Vec3::new(x, y, z),
            velocity: Vec3::new(vx, vy, vz),
        })
        .collect();
    Orbit::new(vectors).map_err(|e| unexpected(group, e.to_string()))
}

/// Reads a group with `time` and `quaternions`.
pub(crate) fn read_attitude(file: &File, group: &str, epoch: UtcTime) -> Result<Attitude> {
    let path = |name| format!("{group}/{name}");
    let time_path = path(paths::TIME);
    let times: Vec<f64> = vector(file, &time_path, None)?;
    let offset = self::epoch(file, &time_path)?.seconds_since(epoch);
    let quaternions = rows(file, &path(paths::QUATERNIONS), times.len())?;
    let samples = times.iter().map(|t| t + offset).zip(quaternions).collect();
    Attitude::new(samples).ok_or_else(|| unexpected(&time_path, "too few or not increasing"))
}

/// How samples are stored.
#[derive(Debug, Clone, PartialEq)]
pub enum SampleEncoding {
    /// Pairs of indices into this table.
    LookupTable(Vec<f32>),
    /// Complex floating-point numbers, of half or single precision.
    Float,
}

/// Path a calibration signal took during a pulse (`calType`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CalType {
    /// Through the transmit amplifier: a normal pulse.
    Hpa,
    /// Through the receive amplifier. Nothing is transmitted.
    Lna,
    /// Past both. Nothing is transmitted.
    Bypass,
    /// Any other value; 255 stands for a corrupted entry.
    Unknown(u8),
}

impl CalType {
    pub(crate) fn from_code(code: u8) -> Self {
        match code {
            0 => Self::Hpa,
            1 => Self::Lna,
            2 => Self::Bypass,
            other => Self::Unknown(other),
        }
    }

    /// Whether the pulse holds noise but no echo.
    pub fn is_noise_only(self) -> bool {
        matches!(self, Self::Lna | Self::Bypass)
    }
}

/// What [`Channel::read_with`] does to the samples. The default is right for
/// focusing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadOptions {
    /// Multiply by `basebandPhaseCorrection`, if the product has it.
    pub phase_correction: bool,
    /// Declare pulses without transmission invalid (see [`CalType`]).
    pub exclude_noise_only: bool,
}

impl Default for ReadOptions {
    fn default() -> Self {
        Self {
            phase_correction: true,
            exclude_noise_only: true,
        }
    }
}

/// Part of an image, decoded.
#[derive(Debug, Clone, PartialEq)]
pub struct RawBlock {
    /// Samples with their invalid ranges. The receive window refers to the centre
    /// of the pulse, like [`Channel::chirp`].
    pub raw: RawData,
    /// Transmit time of each pulse, s since [`Channel::epoch`].
    pub times: Vec<f64>,
    /// Pulses of the image contained in the block.
    pub pulses: Range<usize>,
    /// Range samples of the image contained in the block.
    pub samples: Range<usize>,
}

/// Statistics of the intervals between pulses.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PulseIntervals {
    /// Shortest, mean and longest interval, s.
    pub min: f64,
    pub mean: f64,
    pub max: f64,
    /// Number of times the interval changes by more than 10 ns, the criterion of
    /// isce3 for a varying ("dithered") pulse repetition frequency.
    pub changes: usize,
}

/// Pair of table indices as stored in the file.
#[derive(Debug, Clone, Copy, H5Type)]
#[repr(C)]
struct Indices {
    r: u16,
    i: u16,
}

/// An open image.
#[derive(Debug, Clone)]
pub struct Channel {
    file: File,
    id: ChannelId,
    tx_group: String,
    rx_group: String,
    samples_path: String,
    samples: Dataset,
    encoding: SampleEncoding,
    centre_frequency: f64,
    bandwidth: f64,
    chirp_duration: f64,
    chirp_slope: f64,
    range_start: f64,
    range_spacing: f64,
    n_samples: usize,
    epoch: UtcTime,
    times: Vec<f64>,
}

impl Channel {
    fn open(product: &L0bFile, id: ChannelId) -> Result<Self> {
        let file = &product.file;
        let ChannelId { frequency, tx, rx } = id;
        let band = format!("{}/{}{frequency}", paths::SWATHS, paths::FREQUENCY);
        let tx_group = product.path(&format!("{band}/{}{tx}", paths::TX));
        let rx_group = format!("{tx_group}/{}{rx}", paths::RX);
        let in_tx = |name: &str| format!("{tx_group}/{name}");

        let samples_path = format!("{rx_group}/{tx}{rx}");
        let samples = dataset(file, &samples_path)?;

        // The range axis: isce3 also relies on the spacing and only checks the end.
        let range_path = in_tx(paths::SLANT_RANGE);
        let ranges: Vec<f64> = vector(file, &range_path, None)?;
        let spacing_path = in_tx(paths::SLANT_RANGE_SPACING);
        let range_spacing = number(file, &spacing_path)?;
        if range_spacing <= 0.0 {
            return Err(unexpected(&spacing_path, format!("{range_spacing} m")));
        }
        let (Some(&range_start), Some(&range_end)) = (ranges.first(), ranges.last()) else {
            return Err(unexpected(&range_path, "is empty"));
        };
        let error = range_start + (ranges.len() - 1) as f64 * range_spacing - range_end;
        if error.is_nan() || error.abs() > 1e-2 * range_spacing {
            let reason = format!("does not have the uniform spacing of {spacing_path}");
            return Err(unexpected(&range_path, reason));
        }

        let time_path = paths::PULSE_TIME
            .map(in_tx)
            .into_iter()
            .find(|path| exists(file, path))
            .unwrap_or_else(|| in_tx(paths::PULSE_TIME[0]));
        let times: Vec<f64> = vector(file, &time_path, None)?;

        let shape = samples.shape();
        if shape.len() < 2 || shape[shape.len() - 2..] != [times.len(), ranges.len()] {
            let reason = format!(
                "shape {shape:?} does not match {} pulse times and {} slant ranges",
                times.len(),
                ranges.len()
            );
            return Err(unexpected(&samples_path, reason));
        }

        Ok(Self {
            id,
            encoding: Self::detect_encoding(file, &samples, &samples_path, &rx_group)?,
            centre_frequency: number(file, &in_tx(paths::CENTRE_FREQUENCY))?,
            bandwidth: number(file, &in_tx(paths::RANGE_BANDWIDTH))?,
            chirp_duration: number(file, &in_tx(paths::CHIRP_DURATION))?,
            chirp_slope: number(file, &in_tx(paths::CHIRP_SLOPE))?,
            range_start,
            range_spacing,
            n_samples: ranges.len(),
            epoch: epoch(file, &time_path)?,
            times,
            file: file.clone(),
            tx_group,
            rx_group,
            samples_path,
            samples,
        })
    }

    fn detect_encoding(
        file: &File,
        samples: &Dataset,
        path: &str,
        rx_group: &str,
    ) -> Result<SampleEncoding> {
        let descriptor = samples
            .dtype()
            .and_then(|t| t.to_descriptor())
            .map_err(failed(path))?;
        let TypeDescriptor::Compound(compound) = &descriptor else {
            return Err(unexpected(
                path,
                format!("expected pairs r, i, not {descriptor}"),
            ));
        };
        let field = |name| {
            compound
                .fields
                .iter()
                .find(|f| f.name == name)
                .map(|f| &f.ty)
        };
        match (field("r"), field("i")) {
            (Some(TypeDescriptor::Float(_)), Some(TypeDescriptor::Float(_))) => {
                Ok(SampleEncoding::Float)
            }
            (Some(TypeDescriptor::Unsigned(_)), Some(TypeDescriptor::Unsigned(_))) => {
                let table = vector(file, &format!("{rx_group}/{}", paths::LUT), None)?;
                Ok(SampleEncoding::LookupTable(table))
            }
            _ => Err(unexpected(
                path,
                format!("unsupported sample type {descriptor}"),
            )),
        }
    }

    pub fn id(&self) -> ChannelId {
        self.id
    }

    /// Path of the samples in the file.
    pub fn samples_path(&self) -> &str {
        &self.samples_path
    }

    /// Dimensions of the compressed blocks in which the samples are stored.
    /// Reading whole multiples of them is most efficient.
    pub fn chunk(&self) -> Option<Vec<usize>> {
        self.samples.chunk()
    }

    pub fn encoding(&self) -> &SampleEncoding {
        &self.encoding
    }

    pub fn n_pulses(&self) -> usize {
        self.times.len()
    }

    /// Range samples per pulse.
    pub fn n_samples(&self) -> usize {
        self.n_samples
    }

    /// Carrier frequency, Hz.
    pub fn centre_frequency(&self) -> f64 {
        self.centre_frequency
    }

    /// Nominal range bandwidth, Hz.
    pub fn bandwidth(&self) -> f64 {
        self.bandwidth
    }

    /// Length of the transmitted pulse, s.
    pub fn chirp_duration(&self) -> f64 {
        self.chirp_duration
    }

    /// Frequency rate of the pulse, Hz/s, negative for a down-chirp.
    pub fn chirp_slope(&self) -> f64 {
        self.chirp_slope
    }

    /// Complex sampling rate in range, Hz.
    pub fn sample_rate(&self) -> f64 {
        SPEED_OF_LIGHT / (2.0 * self.range_spacing)
    }

    /// Slant range of sample `i` as in the product, m: that of a target whose echo
    /// *starts* at this sample.
    pub fn slant_range(&self, i: usize) -> f64 {
        self.range_start + i as f64 * self.range_spacing
    }

    /// By how much [`Self::slant_range`] appears to be wrong, m, to be *subtracted* from it;
    /// zero or negative. `None` if the product lacks the telemetry of the receive window.
    ///
    /// **An inference from products, not a documented convention** (`docs/band-b.md`): found on
    /// four, and right about band B of a fifth, for which it was written down beforehand.
    /// The window opens at multiples of 5 ticks of 240 MHz, but a sample of band B lasts 40.
    /// When the window has moved within a product, the L0B processor resamples the lines to
    /// one grid: that of the lines whose opening lies furthest beyond a whole sample after the
    /// earliest one. `slantRange` still starts as if it were the grid of the earliest. The
    /// difference is less than a sample, constant within a product, and zero if all openings
    /// are whole samples apart. (A grid fixed at 25 ticks fitted the four products,
    /// too, but not the fifth.)
    pub fn range_start_error(&self) -> Result<Option<f64>> {
        let path = |name: &str| format!("{}/{name}", self.rx_group);
        let clock_path = path(paths::WINDOW_CLOCK);
        let Some(clock) = optional(number(&self.file, &clock_path))? else {
            return Ok(None);
        };
        let ticks = clock / self.sample_rate();
        if (ticks - ticks.round()).abs() > 1e-6 * ticks || ticks < 0.5 {
            let reason = format!("a sample lasts {ticks} ticks, not a whole number");
            return Err(unexpected(&clock_path, reason));
        }
        let mut openings = vec![0; self.n_pulses()];
        for name in paths::WINDOW_OPENING {
            let path = path(name);
            let Some(data) = optional(dataset(&self.file, &path))? else {
                return Ok(None);
            };
            let shape = data.shape();
            if shape.len() != 2 || shape[0] != openings.len() || shape[1] == 0 {
                return Err(unexpected(&path, format!("unexpected shape {shape:?}")));
            }
            // The first receiver, which is the first to see the near range.
            let first = data.read_slice_2d::<u32, _>((.., 0..1));
            for (sum, value) in openings.iter_mut().zip(first.map_err(failed(&path))?) {
                *sum += u64::from(value);
            }
        }
        let late = furthest_beyond_a_sample(&openings, ticks.round() as u64);
        // Zero rather than "-0".
        Ok(Some(0.0 - 0.5 * SPEED_OF_LIGHT * late as f64 / clock))
    }

    /// Reference of all times of this channel.
    pub fn epoch(&self) -> UtcTime {
        self.epoch
    }

    /// Transmit times of all pulses, s since [`Self::epoch`]. They are not checked:
    /// `Orbit::trajectory` reports values that do not increase.
    pub fn times(&self) -> &[f64] {
        &self.times
    }

    /// Pulse repetition frequency according to the metadata, Hz.
    pub fn nominal_prf(&self) -> Result<Option<f64>> {
        let path = format!("{}/{}", self.tx_group, paths::NOMINAL_PRF);
        optional(number(&self.file, &path))
    }

    /// Statistics of the actual pulse intervals; `None` for less than two pulses.
    pub fn pulse_intervals(&self) -> Option<PulseIntervals> {
        let intervals: Vec<f64> = self.times.windows(2).map(|w| w[1] - w[0]).collect();
        let n = intervals.len();
        (n > 0).then(|| PulseIntervals {
            min: intervals.iter().copied().fold(f64::INFINITY, f64::min),
            mean: (self.times[n] - self.times[0]) / n as f64,
            max: intervals.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            changes: intervals
                .windows(2)
                .filter(|w| (w[1] - w[0]).abs() > 1e-8)
                .count(),
        })
    }

    /// Number of pulses missing from the image according to `rangeLineIndex`.
    /// (Missing pulses are left out, not filled.)
    pub fn missing_pulses(&self) -> Result<Option<u64>> {
        let path = format!("{}/{}", self.tx_group, paths::RANGE_LINE_INDEX);
        let index: Option<Vec<u64>> = optional(vector(&self.file, &path, Some(self.n_pulses())))?;
        Ok(index.and_then(|index| {
            let span = index.last()?.checked_sub(*index.first()?)?;
            (span + 1).checked_sub(index.len() as u64)
        }))
    }

    /// Whether the image was recorded with the transmitter off. `None` if the
    /// product does not say, as before Rev G of the specification.
    pub fn receive_only(&self) -> Result<Option<bool>> {
        let path = format!("{}@{}", self.samples_path, paths::RECEIVE_ONLY);
        let names = self.samples.attr_names().map_err(failed(&path))?;
        if !names.iter().any(|n| n == paths::RECEIVE_ONLY) {
            return Ok(None);
        }
        let values = self
            .samples
            .attr(paths::RECEIVE_ONLY)
            .and_then(|a| read_strings(&a))
            .map_err(failed(&path))?;
        Ok(values.first().map(|v| v.eq_ignore_ascii_case("true")))
    }

    /// The nominal linear FM pulse, from which isce3 also derives its replica.
    pub fn chirp(&self) -> Result<Chirp> {
        let bandwidth = self.chirp_slope.abs() * self.chirp_duration;
        if !(bandwidth > 0.0 && self.chirp_duration > 0.0) {
            let reason = format!(
                "no chirp: {} = {} s, {} = {} Hz/s",
                paths::CHIRP_DURATION,
                self.chirp_duration,
                paths::CHIRP_SLOPE,
                self.chirp_slope
            );
            return Err(unexpected(&self.tx_group, reason));
        }
        Ok(Chirp {
            bandwidth,
            duration: self.chirp_duration,
            direction: if self.chirp_slope > 0.0 {
                ChirpDirection::Up
            } else {
                ChirpDirection::Down
            },
        })
    }

    /// The sampled pulse in the product (`chirpWaveform`), if there is one.
    ///
    /// The specification does not say where in time its samples lie, so it is not
    /// returned as a [`crate::rangecomp::Replica`].
    pub fn chirp_waveform(&self) -> Result<Option<Vec<Complex32>>> {
        let path = format!("{}/{}", self.tx_group, paths::CHIRP_WAVEFORM);
        optional(vector(&self.file, &path, None))
    }

    /// Fast time of samples from number `first` on, relative to the centre of the
    /// pulse.
    pub(crate) fn receive_window(&self, first: usize, len: usize) -> ReceiveWindow {
        ReceiveWindow {
            start: 2.0 * self.slant_range(first) / SPEED_OF_LIGHT - 0.5 * self.chirp_duration,
            sample_rate: self.sample_rate(),
            len,
        }
    }

    fn check_pulses(&self, pulses: &Range<usize>) -> Result<()> {
        if pulses.is_empty() || pulses.end > self.n_pulses() {
            let n = self.n_pulses();
            let reason = format!("pulses {pulses:?} of {}, which has {n}", self.id);
            return Err(L0bError::Request(reason));
        }
        Ok(())
    }

    /// Part of a vector with one element per pulse.
    fn per_pulse<T: H5Type>(&self, path: &str, pulses: &Range<usize>) -> Result<Vec<T>> {
        let data = dataset(&self.file, path)?;
        if data.shape() != [self.n_pulses()] {
            let n = self.n_pulses();
            let reason = format!("expected shape [{n}], it is {:?}", data.shape());
            return Err(unexpected(path, reason));
        }
        let values = data.read_slice_1d(pulses.clone()).map_err(failed(path))?;
        Ok(values.into_iter().collect())
    }

    /// Like [`Self::per_pulse`], for booleans as written by h5py or integers.
    fn flags(&self, path: &str, pulses: &Range<usize>) -> Result<Vec<bool>> {
        let kind = dataset(&self.file, path)?
            .dtype()
            .and_then(|t| t.to_descriptor())
            .map_err(failed(path))?;
        if kind == TypeDescriptor::Boolean {
            return self.per_pulse(path, pulses);
        }
        let values: Vec<u8> = self.per_pulse(path, pulses)?;
        Ok(values.into_iter().map(|v| v != 0).collect())
    }

    /// Calibration type of the given pulses, if the product has it.
    pub fn cal_types(&self, pulses: Range<usize>) -> Result<Option<Vec<CalType>>> {
        self.check_pulses(&pulses)?;
        let path = format!("{}/{}", self.tx_group, paths::CAL_TYPE);
        let codes: Option<Vec<u8>> = optional(self.per_pulse(&path, &pulses))?;
        Ok(codes.map(|codes| codes.into_iter().map(CalType::from_code).collect()))
    }

    /// For each of the given pulses, the valid sample ranges of the non-empty
    /// sub-swaths, between which other pulses were being transmitted.
    pub fn valid_samples(&self, pulses: Range<usize>) -> Result<Vec<Vec<Range<usize>>>> {
        self.check_pulses(&pulses)?;
        let count_path = format!("{}/{}", self.tx_group, paths::SUB_SWATH_COUNT);
        let count: u32 = scalar(&self.file, &count_path)?;
        let mut valid = vec![Vec::new(); pulses.len()];
        for i in 1..=count {
            let path = format!("{}/{}{i}", self.tx_group, paths::VALID_SAMPLES);
            let data = dataset(&self.file, &path)?;
            let expected = [self.n_pulses(), 2];
            if data.shape() != expected {
                let reason = format!("expected shape {expected:?}, it is {:?}", data.shape());
                return Err(unexpected(&path, reason));
            }
            let pairs = data
                .read_slice_2d::<u64, _>((pulses.clone(), 0..2))
                .map_err(failed(&path))?;
            for (ranges, pair) in valid.iter_mut().zip(pairs.outer_iter()) {
                // Files contain huge fill values; isce3 clips them in the same way.
                let clip = |v: u64| v.min(self.n_samples as u64) as usize;
                let range = clip(pair[0])..clip(pair[1]);
                if !range.is_empty() {
                    ranges.push(range);
                }
            }
        }
        Ok(valid)
    }

    /// The samples of the given pulses that hold echoes, without looking at them:
    /// [`Self::valid_samples`], or none for pulses that are marked as empty or, with
    /// [`ReadOptions::exclude_noise_only`], that contain no echo.
    pub fn echo_samples(
        &self,
        pulses: Range<usize>,
        options: ReadOptions,
    ) -> Result<Vec<Vec<Range<usize>>>> {
        let mut valid = self.valid_samples(pulses.clone())?;
        let mask_path = format!("{}/{}", self.rx_group, paths::PULSE_VALID);
        let mask = optional(self.flags(&mask_path, &pulses))?;
        let cal_types = if options.exclude_noise_only {
            self.cal_types(pulses)?
        } else {
            None
        };
        for (n, ranges) in valid.iter_mut().enumerate() {
            let empty = mask.as_ref().is_some_and(|m| !m[n])
                || cal_types.as_ref().is_some_and(|c| c[n].is_noise_only());
            if empty {
                ranges.clear();
            }
        }
        Ok(valid)
    }

    /// Reads and decodes a block for focusing; see [`Self::read_with`].
    pub fn read(&self, pulses: Range<usize>, samples: Range<usize>) -> Result<RawBlock> {
        self.read_with(pulses, samples, ReadOptions::default())
    }

    /// Reads and decodes a block.
    ///
    /// Invalid are the samples outside the sub-swaths, those that are not finite,
    /// and all samples of pulses that are marked as empty or, by default, contain
    /// no echo. Samples that are not finite are set to zero as well.
    pub fn read_with(
        &self,
        pulses: Range<usize>,
        samples: Range<usize>,
        options: ReadOptions,
    ) -> Result<RawBlock> {
        let valid = self.echo_samples(pulses.clone(), options)?;
        self.read_valid(pulses, samples, options, &valid)
    }

    /// [`Self::read_with`] with the [`Self::echo_samples`] of the pulses.
    pub(crate) fn read_valid(
        &self,
        pulses: Range<usize>,
        samples: Range<usize>,
        options: ReadOptions,
        valid: &[Vec<Range<usize>>],
    ) -> Result<RawBlock> {
        self.check_pulses(&pulses)?;
        if samples.is_empty() || samples.end > self.n_samples {
            let n = self.n_samples;
            let reason = format!("samples {samples:?} of {}, which has {n}", self.id);
            return Err(L0bError::Request(reason));
        }
        if self.centre_frequency <= 0.0 {
            let path = format!("{}/{}", self.tx_group, paths::CENTRE_FREQUENCY);
            return Err(unexpected(&path, "no carrier, so probably no transmission"));
        }
        let shape = self.samples.shape();
        if shape.len() != 2 {
            let reason = format!(
                "shape {shape:?} has a separate dimension for the receivers (diagnostic mode 2), \
                 which is not supported"
            );
            return Err(unexpected(&self.samples_path, reason));
        }

        let phase_path = format!("{}/{}", self.rx_group, paths::PHASE_CORRECTION);
        let phases: Option<Vec<Complex32>> = if options.phase_correction {
            optional(self.per_pulse(&phase_path, &pulses))?
        } else {
            None
        };

        let len = samples.len();
        let mut data = self.decode(&pulses, &samples)?;
        let invalid: Vec<Vec<Range<usize>>> = data
            .par_chunks_mut(len)
            .enumerate()
            .map(|(n, row)| {
                if let Some(phases) = &phases {
                    row.iter_mut().for_each(|v| *v *= phases[n]);
                }
                let mut invalid = not_finite(row);
                for range in &invalid {
                    row[range.clone()].fill(Complex32::ZERO);
                }
                invalid.extend(complement(&valid[n], &samples));
                invalid
            })
            .collect();

        let wavelength = SPEED_OF_LIGHT / self.centre_frequency;
        let mut raw = RawData::new(data, self.receive_window(samples.start, len), wavelength);
        for (n, ranges) in invalid.iter().enumerate() {
            raw.set_invalid(n, ranges);
        }
        Ok(RawBlock {
            raw,
            times: self.times[pulses.clone()].to_vec(),
            pulses,
            samples,
        })
    }

    /// Reads samples and converts them to floating point, and nothing else.
    fn decode(&self, pulses: &Range<usize>, samples: &Range<usize>) -> Result<Vec<Complex32>> {
        let path = &self.samples_path;
        let selection = (pulses.clone(), samples.clone());
        match &self.encoding {
            SampleEncoding::Float => {
                let data = self
                    .samples
                    .read_slice_2d(selection)
                    .map_err(failed(path))?;
                Ok(data.into_iter().collect())
            }
            SampleEncoding::LookupTable(table) => {
                let data = self
                    .samples
                    .read_slice_2d::<Indices, _>(selection)
                    .map_err(failed(path))?;
                let indices = data.as_slice().expect("read in standard layout");
                let decoded: Option<Vec<Complex32>> = indices
                    .par_iter()
                    .map(|v| {
                        let re = table.get(usize::from(v.r))?;
                        let im = table.get(usize::from(v.i))?;
                        Some(Complex32::new(*re, *im))
                    })
                    .collect();
                decoded.ok_or_else(|| {
                    let reason = format!("sample beyond the {} entries of the table", table.len());
                    unexpected(path, reason)
                })
            }
        }
    }
}

/// Largest remainder of the time since the earliest opening, in samples of `ticks` ticks.
fn furthest_beyond_a_sample(openings: &[u64], ticks: u64) -> u64 {
    let earliest = openings.iter().min().copied().unwrap_or(0);
    let beyond = openings.iter().map(|o| (o - earliest) % ticks);
    beyond.max().unwrap_or(0)
}

/// Runs of samples that are not finite.
fn not_finite(row: &[Complex32]) -> Vec<Range<usize>> {
    let mut runs: Vec<Range<usize>> = Vec::new();
    for (i, _) in row.iter().enumerate().filter(|(_, v)| !v.is_finite()) {
        match runs.last_mut() {
            Some(run) if run.end == i => run.end += 1,
            _ => runs.push(i..i + 1),
        }
    }
    runs
}

/// The parts of `window` outside all `valid` ranges, relative to its start.
pub(crate) fn complement(valid: &[Range<usize>], window: &Range<usize>) -> Vec<Range<usize>> {
    let mut valid = valid.to_vec();
    valid.sort_by_key(|r| r.start);
    let mut gaps = Vec::new();
    let mut covered = window.start;
    for range in valid {
        let start = range.start.min(window.end);
        if start > covered {
            gaps.push(covered - window.start..start - window.start);
        }
        covered = covered.max(range.end);
    }
    if covered < window.end {
        gaps.push(covered - window.start..window.len());
    }
    gaps
}

#[cfg(test)]
#[allow(clippy::single_range_in_vec_init)] // Lists of gaps are meant.
mod tests {
    use super::*;

    #[test]
    fn complement_of_valid_ranges() {
        let valid = [60..80, 10..30, 25..40];
        assert_eq!(complement(&valid, &(0..100)), [0..10, 40..60, 80..100]);
        assert_eq!(complement(&valid, &(20..70)), [20..40]);
        assert_eq!(complement(&valid, &(12..20)), []);
        assert_eq!(complement(&valid, &(85..95)), [0..10]);
        assert_eq!(complement(&[], &(5..8)), [0..3]);
    }

    /// The openings of the four products in docs/band-b.md, and what was measured there.
    #[test]
    fn grid_of_the_lines_left_alone() {
        let oklahoma = [
            1407390, 1407590, 1407795, 1408000, 1408210, 1408425, 1407965, 1408185,
        ];
        let tokyo = [
            1407885, 1408090, 1407625, 1407160, 1407375, 1408265, 1408485, 1409385,
        ];
        let rosamond = [
            1407875, 1407640, 1407405, 1407170, 1406260, 1406035, 1406480, 1406255, 1406705,
            1407160, 1406945, 1406730, 1406515, 1406985, 1407455, 1407925, 1407730, 1407535,
            1407345,
        ];
        assert_eq!(furthest_beyond_a_sample(&oklahoma, 40), 35);
        assert_eq!(furthest_beyond_a_sample(&oklahoma, 10), 5);
        assert_eq!(furthest_beyond_a_sample(&tokyo, 40), 25);
        assert_eq!(furthest_beyond_a_sample(&rosamond, 40), 30);
        assert_eq!(furthest_beyond_a_sample(&rosamond, 5), 0);
        assert_eq!(furthest_beyond_a_sample(&[1406810], 40), 0);
        assert_eq!(furthest_beyond_a_sample(&[], 40), 0);
    }

    /// The product of the blind test in docs/band-b.md. A grid fixed at 25 ticks, the other
    /// rule for the products above, would give 5, and 18.7 m less.
    #[test]
    fn grid_of_the_lines_left_alone_predicted() {
        let tanegashima = [
            1406960, 1407145, 1406660, 1406855, 1407050, 1407925, 1408130,
        ];
        assert_eq!(furthest_beyond_a_sample(&tanegashima, 40), 35);
        assert_eq!(furthest_beyond_a_sample(&tanegashima, 5), 0);
        let earliest = tanegashima.iter().min().unwrap();
        assert_eq!((25 + 40 - earliest % 40) % 40, 5);
    }

    #[test]
    fn runs_of_non_finite_samples() {
        let nan = Complex32::new(0.0, f32::NAN);
        let one = Complex32::ONE;
        assert_eq!(not_finite(&[nan, nan, one, nan]), [0..2, 3..4]);
        assert_eq!(not_finite(&[one; 3]), []);
    }
}
