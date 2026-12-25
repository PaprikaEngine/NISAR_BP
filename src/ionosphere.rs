//! Delay of the echoes in the ionosphere, from maps of its electron content.
//!
//! An ionosphere of `T` TECU (10¹⁶ electrons per m²) along the line of sight delays the
//! envelope of an echo at the frequency `f` by the one-way length
//!
//! `Δ = K T / f²`, `K` = 40.31 · 10¹⁶ m Hz² per TECU ([`group_delay`]),
//!
//! 0.263 m per TECU at 1239 MHz, and *advances* its carrier phase by as much. Ranges here are
//! one-way, so `Δ` is what is added to the range of a pixel; the echo is late by `2 Δ / c`.
//!
//! [`Profile`] holds the vertical electron content below the satellite along a pass, at
//! two ranges, and gives the delay of a pixel. It comes from
//!
//! - NISAR's own `TEC` files ([`TecFile`]), used as isce3 uses them for geocoded products
//!   (`python/packages/isce3/atmosphere/tec_product.py`), or
//! - global maps in the IONEX format ([`Ionex`]), which contain everything up to the GNSS
//!   satellites at 20000 km. The share below the satellite has to be given.
//!
//! A content that changes along the track also shifts the image along the track, as the phase
//! advance then has a slope over the aperture: [`Profile::azimuth_shift`].
//!
//! `docs/ionosphere.md` has the derivations, what isce3 neglects, and results.

use std::fmt;

use crate::{
    ancillary::{AncillaryError, error},
    geolocation::LookSide,
    geometry::{SPEED_OF_LIGHT, Vec3},
    orbit::{Orbit, WGS84},
    utc::UtcTime,
};

type Result<T> = std::result::Result<T, AncillaryError>;

/// Group delay as a length, one way, times the squared frequency, per TECU: m Hz². The
/// 40.31 m³/s² are those of isce3; `e² / (8 π² ε₀ m)` is 40.308.
pub const DELAY_CONSTANT: f64 = 40.31e16;

/// One-way delay of the envelope, m, for a content in TECU along the line of sight.
pub fn group_delay(tecu: f64, frequency: f64) -> f64 {
    DELAY_CONSTANT * tecu / (frequency * frequency)
}

/// From vertical to slant content.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Mapping {
    /// One over the cosine of the angle of incidence on the ground, as isce3 does. This is
    /// that of a flat Earth, some 4 % more than for a layer at 450 km.
    Incidence,
    /// One over the cosine of the angle at which the line of sight crosses a thin layer, a
    /// sphere of this radius, m.
    Shell(f64),
}

impl Mapping {
    /// Slant over vertical content for a line of sight from `x` on the ground to `antenna`.
    pub fn factor(self, antenna: Vec3, x: Vec3) -> f64 {
        let towards = (antenna - x).normalized();
        match self {
            Self::Incidence => 1.0 / towards.dot(WGS84.to_geodetic(x).up()),
            Self::Shell(radius) => {
                let vertical = towards.dot(x) / x.norm();
                let sine = x.norm() / radius * (1.0 - vertical * vertical).max(0.0).sqrt();
                1.0 / (1.0 - sine * sine).sqrt()
            }
        }
    }
}

/// Vertical content below the satellite where the line of sight to a slant range passes.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Node {
    range: f64,
    tecu: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Row {
    /// Seconds since the epoch given.
    time: f64,
    near: Node,
    far: Node,
}

impl Row {
    /// Linear in range, also a little beyond both ends.
    fn at(&self, range: f64) -> f64 {
        let part = (range - self.near.range) / (self.far.range - self.near.range);
        let part = part.clamp(-0.25, 1.25);
        self.near.tecu + part * (self.far.tecu - self.near.tecu)
    }
}

/// Electron content below the satellite during a pass.
#[derive(Debug, Clone, PartialEq)]
pub struct Profile {
    /// At least two, in order of time.
    rows: Vec<Row>,
    mapping: Mapping,
    /// What it was made from and how, for records.
    pub source: String,
}

/// Time a profile must reach beyond the first and the last pulse, s. Pixels seen by these pass
/// at zero Doppler some 3 s earlier or later, and gradients refer to the middle between samples.
const MARGIN: f64 = 10.0;
/// Time around the pulses that is kept, as in isce3, s.
const KEPT: f64 = 40.0;

/// Fraction of the way from `a` to `b` at which `v` is, 0 to 1.
fn part(v: f64, a: f64, b: f64) -> f64 {
    ((v - a) / (b - a)).clamp(0.0, 1.0)
}

impl Profile {
    /// From the time (s), and slant range (m) and vertical content (TECU) at near and far range,
    /// of at least two samples. `None` if they are too few, or not in order.
    pub fn new(
        samples: &[(f64, [(f64, f64); 2])],
        mapping: Mapping,
        source: impl Into<String>,
    ) -> Option<Self> {
        let node = |(range, tecu)| Node { range, tecu };
        let row = |&(time, [near, far]): &(f64, [(f64, f64); 2])| Row {
            time,
            near: node(near),
            far: node(far),
        };
        let rows: Vec<Row> = samples.iter().map(row).collect();
        let sound = rows.len() >= 2
            && rows.windows(2).all(|w| w[0].time < w[1].time)
            && rows.iter().all(|r| r.near.range < r.far.range);
        sound.then(|| Self {
            rows,
            mapping,
            source: source.into(),
        })
    }

    /// Vertical content in TECU below the satellite, for the time of zero Doppler and the
    /// slant range of a pixel. Before the first and after the last sample it is constant.
    pub fn vertical(&self, time: f64, range: f64) -> f64 {
        let k = self.rows.partition_point(|r| r.time <= time);
        let k = k.clamp(1, self.rows.len() - 1);
        let (a, b) = (&self.rows[k - 1], &self.rows[k]);
        let (before, after) = (a.at(range), b.at(range));
        before + part(time, a.time, b.time) * (after - before)
    }

    /// Change of [`Self::vertical`] with time, TECU/s. As in isce3, differences of
    /// neighbouring samples hold in the middle between them, and it is linear in between.
    pub fn gradient(&self, time: f64, range: f64) -> f64 {
        let middle = |k: usize| 0.5 * (self.rows[k].time + self.rows[k + 1].time);
        let slope = |k: usize| {
            let (a, b) = (&self.rows[k], &self.rows[k + 1]);
            (b.at(range) - a.at(range)) / (b.time - a.time)
        };
        let n = self.rows.len() - 1;
        if n == 1 {
            return slope(0);
        }
        let k = (0..n).find(|&k| middle(k) > time).unwrap_or(n);
        let k = k.clamp(1, n - 1);
        let (before, after) = (slope(k - 1), slope(k));
        before + part(time, middle(k - 1), middle(k)) * (after - before)
    }

    /// One-way delay of the envelope for the pixel `x` that is at zero Doppler at `time`,
    /// when the platform is at `antenna`, m.
    pub fn delay(&self, time: f64, antenna: Vec3, x: Vec3, frequency: f64) -> f64 {
        let vertical = self.vertical(time, antenna.distance(x));
        group_delay(vertical * self.mapping.factor(antenna, x), frequency)
    }

    /// How much later than its time of zero Doppler a point appears in an image, s, for a
    /// platform at `speed`: `K r / (v² f²) dT/dt`.
    ///
    /// This is isce3's `tec_lut2d_from_json_az`, with the vertical content and its change along
    /// the swath. For a point on the ground the line of sight moves through the ionosphere more
    /// slowly, but aslant; see `docs/ionosphere.md`.
    pub fn azimuth_shift(&self, time: f64, range: f64, speed: f64, frequency: f64) -> f64 {
        // Written as there: the Doppler rate, and the slope of the phase over it.
        let rate = -2.0 * speed * speed * frequency / (SPEED_OF_LIGHT * range);
        let slope = self.gradient(time, range);
        -2.0 * DELAY_CONSTANT * slope / (SPEED_OF_LIGHT * rate * frequency)
    }
}

/// The ionosphere, to be corrected for in an image.
#[derive(Debug, Clone, PartialEq)]
pub struct Ionosphere {
    pub profile: Profile,
    /// Also undo the shift along the track.
    pub azimuth: bool,
}

/// From `origin` along the unit vector `direction` to the ellipsoid, m.
fn distance_to_ground(origin: Vec3, direction: Vec3) -> Option<f64> {
    let polar = WGS84.semi_major * (1.0 - WGS84.flattening);
    let scale = |v: Vec3| Vec3::new(v.x / WGS84.semi_major, v.y / WGS84.semi_major, v.z / polar);
    first_crossing(scale(origin), scale(direction), 1.0)
}

/// Least `t > 0` with `|origin + t direction| = radius`.
fn first_crossing(origin: Vec3, direction: Vec3, radius: f64) -> Option<f64> {
    let a = direction.dot(direction);
    let b = origin.dot(direction);
    let c = origin.dot(origin) - radius * radius;
    let root = (b * b - a * c).sqrt();
    let t = (-b - root) / a;
    (t > 0.0).then_some(t)
}

/// Whether `x` is on this side of the track.
fn on_side(position: Vec3, velocity: Vec3, x: Vec3, side: LookSide) -> bool {
    let left = velocity.cross(-position).dot(x - position) > 0.0;
    left == (side == LookSide::Left)
}

// ---------------------------------------------------------------------------
// NISAR's TEC files

/// One of the two lines of sight of a [`Sample`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sight {
    /// Where it crosses the layer, Earth-fixed.
    pub pierce: Vec3,
    /// Vertical content up to the GNSS satellites, TECU.
    pub total: f64,
    /// ... and of the part above NISAR.
    pub topside: f64,
    /// Standard deviations, where the file has them.
    pub total_error: Option<f64>,
    pub topside_error: Option<f64>,
    /// The file calls the topside unreliable.
    pub flagged: bool,
}

impl Sight {
    /// Vertical content below the satellite, TECU.
    pub fn below(&self) -> f64 {
        self.total - self.topside
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sample {
    pub time: UtcTime,
    pub satellite: Vec3,
    pub near: Sight,
    pub far: Sight,
}

/// A file of the collection `NISAR_TEC`: electron content along NISAR's orbit for a day.
#[derive(Debug, Clone, PartialEq)]
pub struct TecFile {
    pub version: String,
    /// In order of time.
    pub samples: Vec<Sample>,
}

/// What follows `"key":` in a JSON object.
fn json_value<'a>(json: &'a str, key: &str) -> Result<&'a str> {
    let quoted = format!("\"{key}\"");
    // The names of the variables are also listed as strings.
    let values = json.match_indices(&quoted).filter_map(|(at, _)| {
        let after = json[at + quoted.len()..].trim_start();
        Some(after.strip_prefix(':')?.trim_start())
    });
    let mut values = values;
    values.next().ok_or_else(|| error(format!("no {key:?}")))
}

fn json_string<'a>(json: &'a str, key: &str) -> Result<&'a str> {
    let value = json_value(json, key)?.strip_prefix('"');
    let value = value.and_then(|v| Some(v.split_once('"')?.0));
    value.ok_or_else(|| error(format!("{key:?} is not a text")))
}

/// The elements of an array of numbers or of strings without commas.
fn json_array<'a>(json: &'a str, key: &str) -> Result<Vec<&'a str>> {
    let inside = json_value(json, key)?.strip_prefix('[');
    let inside = inside.and_then(|v| Some(v.split_once(']')?.0));
    let inside = inside.ok_or_else(|| error(format!("{key:?} is not an array")))?;
    Ok(inside.split(',').map(str::trim).collect())
}

impl TecFile {
    pub fn parse(json: &str) -> Result<Self> {
        if json_string(json, "productType").ok() != Some("TEC") {
            return Err(error("not a TEC file of NISAR"));
        }
        let invalid: f64 = json_value(json, "invalidData")?
            .split([',', '}', '\n'])
            .next()
            .and_then(|v| v.trim().parse().ok())
            .ok_or_else(|| error("\"invalidData\" is not a number"))?;
        let times: Vec<UtcTime> = json_array(json, "utc")?
            .iter()
            .map(|t| t.trim_matches('"').parse())
            .collect::<std::result::Result<_, _>>()
            .map_err(|e| error(format!("\"utc\": {e}")))?;
        let numbers = |key: &str| -> Result<Vec<f64>> {
            let values = json_array(json, key)?;
            if values.len() != times.len() {
                let (n, m) = (values.len(), times.len());
                return Err(error(format!("{key:?} has {n} values for {m} times")));
            }
            let parse = |v: &str| {
                let number = v.parse().ok().filter(|v: &f64| v.is_finite());
                number.ok_or_else(|| error(format!("{v:?} in {key:?} is not a number")))
            };
            values.into_iter().map(parse).collect()
        };
        let vectors = |suffix: &str| -> Result<Vec<Vec3>> {
            let [x, y, z] = ["x", "y", "z"].map(|axis| numbers(&format!("{axis}{suffix}")));
            let (x, y, z) = (x?, y?, z?);
            let xy = x.into_iter().zip(y);
            Ok(xy.zip(z).map(|((x, y), z)| Vec3::new(x, y, z)).collect())
        };
        let known = |v: f64| (v != invalid).then_some(v);
        let sights = |side: &str| -> Result<Vec<Sight>> {
            let pierce = vectors(&format!("Ipp{side}"))?;
            let column = |name: &str| numbers(&format!("{name}{side}"));
            let (total, total_error) = (column("totTec")?, column("totTecErr")?);
            let (topside, topside_error) = (column("topTec")?, column("topTecErr")?);
            let flags = numbers(&format!("topTec{side}DataFlag"))?;
            let sight = |i: usize| Sight {
                pierce: pierce[i],
                total: known(total[i]).unwrap_or(f64::NAN),
                topside: known(topside[i]).unwrap_or(f64::NAN),
                total_error: known(total_error[i]),
                topside_error: known(topside_error[i]),
                flagged: flags[i] != 0.0 || topside[i] == invalid,
            };
            Ok((0..times.len()).map(sight).collect())
        };
        let (satellites, near, far) = (vectors("Sat")?, sights("Nr")?, sights("Fr")?);
        let sample = |i: usize| Sample {
            time: times[i],
            satellite: satellites[i],
            near: near[i],
            far: far[i],
        };
        let samples: Vec<Sample> = (0..times.len()).map(sample).collect();
        if samples.len() < 2 || !samples.windows(2).all(|w| w[0].time < w[1].time) {
            return Err(error("\"utc\" does not increase"));
        }
        Ok(Self {
            version: json_string(json, "product version")?.to_string(),
            samples,
        })
    }

    /// The samples from [`KEPT`] before to as much after a pass from `first` to `last`. An
    /// error if they do not cover it.
    pub fn during(&self, first: UtcTime, last: UtcTime) -> Result<&[Sample]> {
        let (from, to) = (first.plus(-KEPT), last.plus(KEPT));
        let start = self.samples.partition_point(|s| s.time < from);
        let end = self.samples.partition_point(|s| s.time <= to);
        let kept = &self.samples[start..end];
        covering(kept.iter().map(|s| s.time), (first, last)).map_err(|_| {
            let (a, b) = (&self.samples[0], &self.samples[self.samples.len() - 1]);
            not_covered("the TEC file", (a.time, b.time), (first, last))
        })?;
        let longest = kept.windows(2).map(|w| w[1].time.seconds_since(w[0].time));
        if longest.fold(0.0, f64::max) > 30.0 {
            return Err(error("the TEC file has a gap of over 30 s during the pass"));
        }
        Ok(kept)
    }

    /// The content below the satellite for the pass from `first` to `last` over `orbit`, with
    /// times relative to `epoch`.
    ///
    /// Like isce3 (`should_use_only_total_tec`), the part above the satellite is not
    /// subtracted anywhere if the file flags a value of it during the pass.
    pub fn profile(
        &self,
        epoch: UtcTime,
        (first, last): (f64, f64),
        orbit: &Orbit,
        side: LookSide,
    ) -> Result<Profile> {
        let kept = self.during(epoch.plus(first), epoch.plus(last))?;
        let flagged = |s: &Sample| {
            let time = s.time.seconds_since(epoch);
            let inside = time >= first - MARGIN && time <= last + MARGIN;
            inside && (s.near.flagged || s.far.flagged)
        };
        let total_only = kept.iter().any(flagged);
        let mut rows = Vec::new();
        for sample in kept {
            let time = sample.time.seconds_since(epoch);
            // Of the right satellite, orbit and side?
            if let Ok(state) = orbit.state(time) {
                let off = state.position.distance(sample.satellite);
                if off > 1000.0 {
                    return Err(error(format!(
                        "the TEC file has the satellite {:.0} km away from the orbit at {}",
                        off / 1e3,
                        sample.time
                    )));
                }
                let sights = [&sample.near, &sample.far];
                if !(sights.iter()).all(|s| on_side(state.position, state.velocity, s.pierce, side))
                {
                    return Err(error("the TEC file is for the other side of the track"));
                }
            }
            let node = |sight: &Sight| -> Result<Node> {
                let direction = (sight.pierce - sample.satellite).normalized();
                let range = distance_to_ground(sample.satellite, direction);
                let tecu = if total_only {
                    sight.total
                } else {
                    sight.below()
                };
                match range {
                    Some(range) if tecu.is_finite() => Ok(Node { range, tecu }),
                    _ => Err(error(format!("no content at {}", sample.time))),
                }
            };
            let (near, far) = (node(&sample.near)?, node(&sample.far)?);
            if near.range >= far.range {
                return Err(error("near and far range of the TEC file are swapped"));
            }
            rows.push(Row { time, near, far });
        }
        let what = if total_only {
            "TOTAL content, as the part above the satellite is flagged"
        } else {
            "total minus topside content"
        };
        Ok(Profile {
            rows,
            mapping: Mapping::Incidence,
            source: format!("NISAR TEC version {}, {what}", self.version),
        })
    }
}

/// An error, without details, unless the `times` reach [`MARGIN`] beyond the pass.
fn covering(
    times: impl Iterator<Item = UtcTime> + Clone,
    (first, last): (UtcTime, UtcTime),
) -> std::result::Result<(), ()> {
    let start = times.clone().next().ok_or(())?;
    let end = times.last().ok_or(())?;
    let covered = start <= first.plus(-MARGIN) && end >= last.plus(MARGIN);
    covered.then_some(()).ok_or(())
}

fn not_covered(
    what: &str,
    (start, end): (UtcTime, UtcTime),
    (first, last): (UtcTime, UtcTime),
) -> AncillaryError {
    error(format!(
        "{what} covers {start} to {end}, but the pass, {first} to {last}, needs {MARGIN} s more on \
         either side"
    ))
}

// ---------------------------------------------------------------------------
// Global maps

/// Global maps of the vertical content, from an IONEX 1.0 file with a single layer.
#[derive(Clone, PartialEq)]
pub struct Ionex {
    epochs: Vec<UtcTime>,
    /// First value, step (degrees) and number, geocentric.
    latitudes: (f64, f64, usize),
    longitudes: (f64, f64, usize),
    /// Of the layer, m.
    radius: f64,
    /// TECU, by latitude and longitude; NaN where unknown.
    maps: Vec<Vec<f64>>,
    /// An offset the producer says it has added, for example JPL. It is not removed.
    pub offset_note: Option<String>,
}

impl fmt::Debug for Ionex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Ionex({} maps from {})", self.maps.len(), self.epochs[0])
    }
}

/// Columns `from..from + 6 n` of a line, as `n` numbers of six columns.
fn six_columns<const N: usize>(line: &str, from: usize) -> Option<[f64; N]> {
    let mut out = [0.0; N];
    for (k, value) in out.iter_mut().enumerate() {
        let text = line.get(from + 6 * k..from + 6 * (k + 1))?;
        *value = text.trim().parse().ok().filter(|v: &f64| v.is_finite())?;
    }
    Some(out)
}

/// First value, last value and step as first value, step and number.
fn axis([first, last, step]: [f64; 3]) -> Option<(f64, f64, usize)> {
    let count = (last - first) / step;
    let whole = (count - count.round()).abs() < 1e-6 && (1.0..=10_000.0).contains(&count);
    whole.then(|| (first, step, count.round() as usize + 1))
}

/// Share of the content of a map that is below the satellite.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Share(f64);

impl Share {
    /// `None` unless in (0, 1].
    pub fn new(below: f64) -> Option<Self> {
        (below > 0.0 && below <= 1.0).then_some(Self(below))
    }
}

/// Angles from the nadir of the lines of sight in NISAR's TEC files, degrees.
pub const LOOK_ANGLES: [f64; 2] = [30.0, 41.2];

impl Ionex {
    pub fn parse(text: &str) -> Result<Self> {
        let mut exponent = -1;
        let (mut base, mut height) = (6371.0, None);
        let (mut latitudes, mut longitudes) = (None, None);
        let (mut epochs, mut maps) = (Vec::new(), Vec::new());
        let mut offset_note = None;
        // The map being read, and how many values of its present row are missing.
        let mut map: Option<Vec<f64>> = None;
        let mut missing = 0;
        for (number, line) in text.lines().enumerate() {
            let bad = || error(format!("line {}: {line:?}", number + 1));
            if missing > 0 {
                let map = map.as_mut().ok_or_else(bad)?;
                let line = line.trim_end();
                for k in 0..line.len().div_ceil(5) {
                    let value = line.get(5 * k..(5 * k + 5).min(line.len()));
                    let value: i32 = value.and_then(|v| v.trim().parse().ok()).ok_or_else(bad)?;
                    map.push(match value {
                        9999 => f64::NAN,
                        v => f64::from(v) * 10f64.powi(exponent),
                    });
                    missing = usize::checked_sub(missing, 1).ok_or_else(bad)?;
                }
                continue;
            }
            let (content, label) = (line.get(..60).unwrap_or(line), line.get(60..).unwrap_or(""));
            match label.trim() {
                "EXPONENT" => exponent = content.trim().parse().map_err(|_| bad())?,
                "BASE RADIUS" => base = content.trim().parse().map_err(|_| bad())?,
                "HGT1 / HGT2 / DHGT" => {
                    let [first, last, _] = six_columns::<3>(line, 2).ok_or_else(bad)?;
                    if first != last {
                        return Err(error("maps in several layers are not supported"));
                    }
                    height = Some(first);
                }
                "LAT1 / LAT2 / DLAT" => {
                    latitudes = Some(six_columns(line, 2).and_then(axis).ok_or_else(bad)?);
                }
                "LON1 / LON2 / DLON" => {
                    longitudes = Some(six_columns(line, 2).and_then(axis).ok_or_else(bad)?);
                }
                "DESCRIPTION" | "COMMENT" if content.contains("TECU offset") => {
                    offset_note = Some(content.trim().to_string());
                }
                "START OF TEC MAP" => map = Some(Vec::new()),
                // Maps of the RMS come after all maps of the content, and are not read.
                "EPOCH OF CURRENT MAP" if map.is_some() => {
                    let [y, mo, d, h, m, s] = six_columns::<6>(line, 0).ok_or_else(bad)?;
                    let day: UtcTime =
                        (format!("{y:04}-{mo:02}-{d:02}").parse()).map_err(|_| bad())?;
                    // The last may be at 24 h.
                    epochs.push(day.plus(3600.0 * h + 60.0 * m + s));
                }
                "LAT/LON1/LON2/DLON/H" if map.is_some() => {
                    let (Some(rows), Some(columns)) = (latitudes, longitudes) else {
                        return Err(error("a map before the size of the maps"));
                    };
                    let [latitude, ..] = six_columns::<1>(line, 2).ok_or_else(bad)?;
                    let row = map.as_ref().map_or(0, Vec::len) / columns.2;
                    if (latitude - (rows.0 + row as f64 * rows.1)).abs() > 1e-6 {
                        return Err(bad());
                    }
                    missing = columns.2;
                }
                "END OF TEC MAP" => maps.push(map.take().ok_or_else(bad)?),
                _ => {}
            }
        }
        let (Some(latitudes), Some(longitudes), Some(height)) = (latitudes, longitudes, height)
        else {
            return Err(error("not an IONEX file, or its header is incomplete"));
        };
        let size = latitudes.2 * longitudes.2;
        let complete = maps.len() == epochs.len() && maps.iter().all(|m| m.len() == size);
        if !complete || maps.len() < 2 || !epochs.windows(2).all(|w| w[0] < w[1]) {
            return Err(error(
                "incomplete maps, less than two, or not in order of time",
            ));
        }
        Ok(Self {
            epochs,
            latitudes,
            longitudes,
            radius: (base + height) * 1e3,
            maps,
            offset_note,
        })
    }

    /// Of the layer, m.
    pub fn radius(&self) -> f64 {
        self.radius
    }

    /// Times of the first and the last map.
    pub fn covers(&self) -> (UtcTime, UtcTime) {
        (self.epochs[0], self.epochs[self.epochs.len() - 1])
    }

    /// Bilinear in one map; degrees. NaN outside.
    fn value(&self, map: usize, latitude: f64, longitude: f64) -> f64 {
        let (first, step, rows) = self.latitudes;
        let y = (latitude - first) / step;
        if !(0.0..=(rows - 1) as f64).contains(&y) {
            return f64::NAN;
        }
        let (first, step, columns) = self.longitudes;
        let x = (longitude - first).rem_euclid(360.0) / step;
        let i = (y as usize).min(rows - 2);
        let j = x as usize;
        if j + 1 >= columns {
            return f64::NAN;
        }
        let (y, x) = (y - i as f64, x - j as f64);
        let at = |i: usize, j: usize| self.maps[map][i * columns + j];
        let row = |i: usize| at(i, j) + x * (at(i, j + 1) - at(i, j));
        row(i) + y * (row(i + 1) - row(i))
    }

    /// Vertical content in TECU at the Earth-fixed position `x`, whatever its height. Between
    /// maps, both are turned with the Sun and blended, as the format recommends.
    pub fn vertical(&self, time: UtcTime, x: Vec3) -> Result<f64> {
        let (start, end) = self.covers();
        if time < start || time > end {
            return Err(error(format!(
                "the maps end before {time}, or start after it"
            )));
        }
        let latitude = (x.z / x.norm()).asin().to_degrees();
        let longitude = x.y.atan2(x.x).to_degrees();
        let k = self.epochs.partition_point(|e| *e <= time);
        let k = k.clamp(1, self.epochs.len() - 1);
        let turned = |map: usize| {
            let since = time.seconds_since(self.epochs[map]);
            self.value(map, latitude, longitude + since / 240.0)
        };
        let whole = self.epochs[k].seconds_since(self.epochs[k - 1]);
        let part = time.seconds_since(self.epochs[k - 1]) / whole;
        let (before, after) = (turned(k - 1), turned(k));
        let value = before + part * (after - before);
        if value.is_nan() {
            return Err(error(format!(
                "the maps have no value at latitude {latitude:.1}, longitude {longitude:.1}"
            )));
        }
        Ok(value)
    }

    /// The content below the satellite for the pass from `first` to `last` over `orbit`, with
    /// times relative to `epoch`: the maps where the lines of sight at the angles of NISAR's
    /// own files cross their layer, every 10 s, times the `share` below the satellite.
    pub fn profile(
        &self,
        epoch: UtcTime,
        (first, last): (f64, f64),
        orbit: &Orbit,
        side: LookSide,
        share: Share,
    ) -> Result<Profile> {
        const STEP: f64 = 10.0;
        let pass = (epoch.plus(first), epoch.plus(last));
        let (start, end) = self.covers();
        covering([start, end].into_iter(), pass)
            .map_err(|()| not_covered("the IONEX file", (start, end), pass))?;
        let from = (first - MARGIN).max(orbit.start());
        let to = (last + MARGIN).min(orbit.end());
        let steps = ((to - from) / STEP).ceil().max(1.0);
        let rows = (0..=steps as usize).map(|i| {
            let time = from + (to - from) * i as f64 / steps;
            let state = orbit.state(time).map_err(|e| error(e.to_string()))?;
            let down = -state.position.normalized();
            let left = state.velocity.cross(-state.position).normalized();
            let aside = if side == LookSide::Left { left } else { -left };
            let node = |look: f64| -> Result<Node> {
                let (sin, cos) = look.to_radians().sin_cos();
                let sight = down * cos + aside * sin;
                let missed = || error("the orbit is not above the layer");
                let ground = distance_to_ground(state.position, sight).ok_or_else(missed)?;
                let layer =
                    first_crossing(state.position, sight, self.radius).ok_or_else(missed)?;
                let content = self.vertical(epoch.plus(time), state.position + sight * layer)?;
                Ok(Node {
                    range: ground,
                    tecu: content * share.0,
                })
            };
            let [near, far] = LOOK_ANGLES.map(node);
            Ok(Row {
                time,
                near: near?,
                far: far?,
            })
        });
        Ok(Profile {
            rows: rows.collect::<Result<_>>()?,
            mapping: Mapping::Shell(self.radius),
            source: format!("IONEX, {} of it below the satellite", share.0),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{geolocation::locate_zero_doppler, orbit::StateVector};

    /// Fourteen samples of the real file of 8 December 2026, during the pass over Tokyo.
    const FILE: &str = include_str!("../tests/data/nisar_tec_tokyo.json");
    const A: f64 = 1239e6;
    const B: f64 = 1293.5e6;

    fn utc(time: &str) -> UtcTime {
        format!("2026-12-08T{time}").parse().unwrap()
    }

    /// Through the satellites of the file, relative to 19:56:42.
    fn orbit(file: &TecFile) -> Orbit {
        let s = &file.samples;
        let state = |i: usize| StateVector {
            time: s[i].time.seconds_since(utc("19:56:42")),
            position: s[i].satellite,
            velocity: (s[i + 1].satellite - s[i - 1].satellite) * 0.05,
        };
        Orbit::new((1..s.len() - 1).map(state).collect()).unwrap()
    }

    #[test]
    fn delays_by_hand() {
        // 40.31e16 / 1.535121e18 and / 1.67314225e18.
        assert!((group_delay(1.0, A) - 0.262_585).abs() < 1e-6);
        assert!((group_delay(1.0, B) - 0.240_924).abs() < 1e-6);
        assert!((group_delay(10.0, A) - group_delay(10.0, B) - 0.216_61).abs() < 1e-5);
    }

    #[test]
    fn mappings() {
        let x = Vec3::new(WGS84.semi_major, 0.0, 0.0);
        let at = |degrees: f64| {
            let (sin, cos) = degrees.to_radians().sin_cos();
            x + Vec3::new(cos, sin, 0.0) * 9e5
        };
        let shell = Mapping::Shell(6821e3);
        assert!((Mapping::Incidence.factor(at(60.0), x) - 2.0).abs() < 1e-9);
        assert!((shell.factor(at(0.0), x) - 1.0).abs() < 1e-12);
        // sin z = 6378.137 / 6821 sin 39 degrees = 0.588460; 1 / cos z = 1.236811.
        assert!((shell.factor(at(39.0), x) - 1.236_811).abs() < 1e-5);
        assert!((Mapping::Incidence.factor(at(39.0), x) - 1.286_760).abs() < 1e-5);
    }

    #[test]
    fn a_tec_file_is_read() {
        let file = TecFile::parse(FILE).unwrap();
        assert_eq!((file.version.as_str(), file.samples.len()), ("015", 14));
        let s = &file.samples[6];
        assert_eq!(s.time, utc("19:56:42"));
        assert!((s.satellite.norm() - 7_125_198.8).abs() < 0.1);
        assert_eq!((s.near.total, s.near.topside), (6.4, 2.1727));
        assert_eq!(s.near.total_error, Some(0.2631));
        assert!(!s.near.flagged && s.far.below() > 3.0);
        // The same with the names in another order and no spaces.
        let dense = TecFile::parse(&FILE.replace(": ", ":").replace(", ", ",")).unwrap();
        assert_eq!(dense, file);
    }

    #[test]
    fn damaged_tec_files_are_refused() {
        for (from, to, reason) in [
            ("\"TEC\"", "\"RPT\"", "not a TEC file"),
            ("\"totTecNr\": [", "\"other\": [", "no \"totTecNr\""),
            (
                "\"totTecFr\": [",
                "\"totTecFr\": [1.0, ",
                "15 values for 14 times",
            ),
            ("\"topTecFr\": [", "\"topTecFr\": [x", "is not a number"),
            ("19:55:42", "19:55:62", "\"utc\""),
            ("19:55:42", "19:57:42", "does not increase"),
        ] {
            assert!(FILE.contains(from), "{from}");
            let error = TecFile::parse(&FILE.replacen(from, to, 1)).unwrap_err();
            assert!(error.to_string().contains(reason), "{error}");
        }
    }

    /// What `tec_product.py` computes at the nodes of its table: total minus topside content
    /// over the cosine of the incidence angle on the ellipsoid.
    #[test]
    fn delays_are_those_of_isce3() {
        let file = TecFile::parse(FILE).unwrap();
        let (epoch, orbit) = (utc("19:56:42"), orbit(&file));
        let profile = file.profile(epoch, (-20.0, 20.0), &orbit, LookSide::Left);
        let profile = profile.unwrap();
        assert!(profile.source.contains("minus topside"));
        let ground = |time: f64, range: f64| {
            let height = crate::geolocation::ConstantHeight(0.0);
            let x = locate_zero_doppler(&orbit, time, range, LookSide::Left, &height);
            x.unwrap().unwrap()
        };
        for (k, time) in [(6, 0.0), (7, 10.0)] {
            let sample = &file.samples[k];
            // Ranges to the ground at 30 and 41.2 degrees, from a script of its own.
            let sights = [
                (&sample.near, 888_786.0, 33.949),
                (&sample.far, 1_052_318.0, 47.391),
            ];
            for (sight, range, incidence) in sights {
                let expected = 40.31e16 * (sight.total - sight.topside)
                    / (A * A)
                    / f64::to_radians(incidence).cos();
                let delay = profile.delay(time, sample.satellite, ground(time, range), A);
                assert!((delay - expected).abs() < 1e-3, "{delay} {expected}");
            }
        }
        // Half way between samples and ranges.
        let (a, b) = (&file.samples[6], &file.samples[7]);
        let mean = 0.25 * (a.near.below() + a.far.below() + b.near.below() + b.far.below());
        assert!((profile.vertical(5.0, 970_552.0) - mean).abs() < 1e-3);
        // `tec_lut2d_from_json_az`, half way between the samples.
        let slope = (b.near.below() - a.near.below()) / 10.0;
        let (speed, c) = (7558.0, SPEED_OF_LIGHT);
        let rate = -2.0 * speed * speed * (A / c) / 888_786.0;
        let expected = -2.0 * 40.31 / (c * rate * A) * slope * 1e16;
        let shift = profile.azimuth_shift(5.0, 888_786.0, speed, A);
        // The ranges of the nodes differ by some metres from sample to sample.
        assert!((shift / expected - 1.0).abs() < 3e-3, "{shift} {expected}");
        assert!(expected > 0.0 && slope > 0.0);
    }

    #[test]
    fn flagged_topside_is_not_subtracted() {
        let flags = "\"topTecFrDataFlag\": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, ";
        assert!(FILE.contains(flags));
        let json = FILE.replace(flags, &format!("{}1.0, ", &flags[..flags.len() - 5]));
        let file = TecFile::parse(&json).unwrap();
        assert!(file.samples[5].far.flagged);
        let orbit = orbit(&file);
        let of = |pass| file.profile(utc("19:56:42"), pass, &orbit, LookSide::Left);
        let profile = of((-5.0, 5.0)).unwrap();
        assert!(profile.source.contains("TOTAL"));
        assert!((profile.vertical(0.0, 888_786.0) - 6.4).abs() < 1e-3);
        // Not during another pass.
        assert!(of((25.0, 40.0)).unwrap().source.contains("minus topside"));
    }

    #[test]
    fn a_pass_that_is_not_covered_is_refused() {
        let file = TecFile::parse(FILE).unwrap();
        let orbit = orbit(&file);
        let of = |epoch: UtcTime, side| {
            let profile = file.profile(epoch, (-5.0, 5.0), &orbit, side);
            profile.unwrap_err().to_string()
        };
        // The pass over Rosamond.
        let error = of("2026-12-24T02:40:00".parse().unwrap(), LookSide::Left);
        assert!(error.contains("covers 2026-12-08T19:55:42"), "{error}");
        assert!(error.contains("the pass, 2026-12-24T02:39:55"), "{error}");
        // At the end, without the margin.
        assert!(of(utc("19:57:42"), LookSide::Left).contains("covers"));
        assert!(of(utc("19:56:42"), LookSide::Right).contains("other side"));
        // The epoch is wrong by a sample: the satellite is elsewhere.
        assert!(of(utc("19:56:32"), LookSide::Left).contains("76 km away"));
        let holey = TecFile {
            samples: [&file.samples[..4], &file.samples[8..]].concat(),
            ..file.clone()
        };
        let error = holey.during(utc("19:56:30"), utc("19:57:00")).unwrap_err();
        assert!(error.to_string().contains("gap"));
    }

    /// Two maps, 2 hours apart, of 10 TECU plus 0.1 per degree of latitude and 0.01 per degree
    /// of longitude from -180, the second twice that; and a map of the RMS.
    fn maps() -> String {
        let line = |content: String, label: &str| format!("{content:<60}{label}\n");
        let mut text = line(
            "     1.0            IONOSPHERE MAPS     GPS".into(),
            "IONEX VERSION / TYPE",
        );
        text += &line(
            "This product incorporates a 2 TECU offset".into(),
            "DESCRIPTION",
        );
        text += &line("  6371.0".into(), "BASE RADIUS");
        text += &line("   450.0 450.0   0.0".into(), "HGT1 / HGT2 / DHGT");
        text += &line("    50.0 -50.0 -25.0".into(), "LAT1 / LAT2 / DLAT");
        text += &line("  -180.0 180.0  20.0".into(), "LON1 / LON2 / DLON");
        text += &line("    -2".into(), "EXPONENT");
        text += &line(String::new(), "END OF HEADER");
        for (kind, hour, scale) in [("TEC", 22, 1.0), ("TEC", 24, 2.0), ("RMS", 22, 0.1)] {
            text += &line("     1".into(), &format!("START OF {kind} MAP"));
            let epoch = format!("  2026    12     8{hour:>6}     0     0");
            text += &line(epoch, "EPOCH OF CURRENT MAP");
            for i in 0..5 {
                let latitude = 50.0 - 25.0 * f64::from(i);
                let row = format!("  {latitude:>6.1}-180.0 180.0  20.0 450.0");
                text += &line(row, "LAT/LON1/LON2/DLON/H");
                for j in 0..19 {
                    let value = scale * (1000.0 + 10.0 * latitude + 20.0 * f64::from(j));
                    text += &format!("{:>5}", value.round());
                    if j % 16 == 15 || j == 18 {
                        text += "\n";
                    }
                }
            }
            text += &line("     1".into(), &format!("END OF {kind} MAP"));
        }
        text + &line(String::new(), "END OF FILE")
    }

    #[test]
    fn maps_are_read_and_turned_with_the_sun() {
        let maps = Ionex::parse(&maps()).unwrap();
        assert_eq!(maps.radius(), 6821e3);
        assert_eq!(
            maps.covers(),
            (utc("22:00:00"), "2026-12-09".parse().unwrap())
        );
        assert!(maps.offset_note.as_ref().unwrap().contains("2 TECU"));
        let at = |time: &str, latitude: f64, longitude: f64| {
            let (sin, cos) = latitude.to_radians().sin_cos();
            let (y, x) = longitude.to_radians().sin_cos();
            maps.vertical(utc(time), Vec3::new(cos * x, cos * y, sin) * 6821e3)
        };
        assert!((at("22:00:00", 30.0, 130.0).unwrap() - (13.0 + 3.1)).abs() < 1e-6);
        // An hour later the first map has moved by 15 degrees to the west, and the second is
        // still 15 degrees to the east.
        let expected = 0.5 * (13.0 + 3.25) + 0.5 * 2.0 * (13.0 + 2.95);
        assert!((at("23:00:00", 30.0, 130.0).unwrap() - expected).abs() < 1e-6);
        // Across the date line.
        assert!((at("23:00:00", 0.0, 175.0).unwrap() - (5.05 + 13.4)).abs() < 1e-6);
        assert!(at("21:59:00", 30.0, 130.0).is_err());
        assert!(at("23:00:00", 60.0, 130.0).is_err());
    }

    #[test]
    fn damaged_maps_are_refused() {
        let good = maps();
        assert!(Ionex::parse("nothing").is_err());
        for (from, to) in [
            ("   450.0 450.0", "   350.0 450.0"),
            (" 1500 1520", " 1500 15x0"),
            ("    25.0-180.0", "    35.0-180.0"),
            (
                "     1                                                      END OF TEC MAP\n",
                "",
            ),
        ] {
            assert!(good.contains(from), "{from}");
            assert!(Ionex::parse(&good.replacen(from, to, 1)).is_err(), "{from}");
        }
    }

    #[test]
    fn a_share_of_the_maps_is_below_the_satellite() {
        let file = TecFile::parse(FILE).unwrap();
        let orbit = orbit(&file);
        // The orbit of the file, at a time of the maps.
        let epoch = utc("23:00:00");
        let maps = Ionex::parse(&maps()).unwrap();
        let of = |share| {
            let share = Share::new(share).unwrap();
            maps.profile(epoch, (-20.0, 20.0), &orbit, LookSide::Left, share)
        };
        let (all, some) = (of(1.0).unwrap(), of(0.7).unwrap());
        // Where the line of sight crosses the layer, 2 to 3 km below that of the file.
        let expected = maps.vertical(epoch, file.samples[6].near.pierce).unwrap();
        let vertical = all.vertical(0.0, 888_786.0);
        assert!((vertical - expected).abs() < 5e-3, "{vertical} {expected}");
        assert!((some.vertical(0.0, 888_786.0) / vertical - 0.7).abs() < 1e-9);
        assert_eq!(all.mapping, Mapping::Shell(6821e3));
        let late = utc("23:59:50");
        let share = Share::new(0.7).unwrap();
        let error = maps.profile(late, (-20.0, 20.0), &orbit, LookSide::Left, share);
        assert!(
            error
                .unwrap_err()
                .to_string()
                .contains("the IONEX file covers")
        );
        assert!(
            [0.0, -0.1, 1.1, f64::NAN]
                .iter()
                .all(|&s| Share::new(s).is_none())
        );
    }

    #[test]
    fn profiles_are_linear_and_constant_outside() {
        let sample = |time: f64, near: f64, far: f64| (time, [(900e3, near), (1000e3, far)]);
        let samples = [
            sample(0.0, 1.0, 3.0),
            sample(10.0, 2.0, 5.0),
            sample(20.0, 5.0, 5.0),
        ];
        let profile = Profile::new(&samples, Mapping::Incidence, "").unwrap();
        assert!((profile.vertical(5.0, 950e3) - 2.75).abs() < 1e-12);
        assert_eq!(profile.vertical(-9.0, 900e3), 1.0);
        assert_eq!(profile.vertical(99.0, 1000e3), 5.0);
        assert_eq!(profile.vertical(0.0, 910e3 - 20e3), 0.8);
        // Differences hold in the middle of the intervals.
        assert!((profile.gradient(5.0, 900e3) - 0.1).abs() < 1e-12);
        assert!((profile.gradient(10.0, 900e3) - 0.2).abs() < 1e-12);
        assert!((profile.gradient(19.0, 900e3) - 0.3).abs() < 1e-12);
        assert!((profile.gradient(1.0, 1000e3) - 0.2).abs() < 1e-12);
        let two = Profile::new(&samples[..2], Mapping::Incidence, "").unwrap();
        assert!((two.gradient(9.0, 900e3) - 0.1).abs() < 1e-12);
        assert!(Profile::new(&samples[..1], Mapping::Incidence, "").is_none());
    }
}
