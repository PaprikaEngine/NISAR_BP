//! Readers for the ancillary files of NISAR that are text: ephemerides, radar pointing
//! and external calibration. `docs/ancillary.md` tells which files there are and what is
//! used of them.
//!
//! These are not general XML or YAML parsers. They understand the layout JPL writes and
//! refuse what they do not.

use std::{collections::BTreeMap, fmt, fs, path::Path};

use crate::{
    geolocation::Attitude,
    geometry::Vec3,
    orbit::{Orbit, StateVector},
    utc::UtcTime,
};

/// Why a file could not be used.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AncillaryError(String);

impl fmt::Display for AncillaryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for AncillaryError {}

type Result<T> = std::result::Result<T, AncillaryError>;

pub(crate) fn error(reason: impl Into<String>) -> AncillaryError {
    AncillaryError(reason.into())
}

/// Reads the file at `path` with `parse`, and names it in errors.
pub fn read<T>(path: &Path, parse: impl FnOnce(&str) -> Result<T>) -> Result<T> {
    let fail = |e: &dyn fmt::Display| error(format!("cannot use {}: {e}", path.display()));
    let text = fs::read_to_string(path).map_err(|e| fail(&e))?;
    parse(&text).map_err(|e| fail(&e))
}

// ---------------------------------------------------------------------------
// Ephemerides and pointing

/// Text of the first element `name` in `xml`.
fn element<'a>(xml: &'a str, name: &str) -> Option<&'a str> {
    elements(xml, name).next()
}

/// Texts of all elements `name` in `xml`, which must not contain each other.
fn elements<'a>(xml: &'a str, name: &str) -> impl Iterator<Item = &'a str> {
    let (open, close) = (format!("<{name}"), format!("</{name}>"));
    let mut rest = xml;
    std::iter::from_fn(move || {
        loop {
            let after = &rest[rest.find(&open)? + open.len()..];
            // Not an element whose name merely starts with this one.
            if !after.starts_with(['>', ' ']) {
                rest = after;
                continue;
            }
            let content = &after[after.find('>')? + 1..];
            let end = content.find(&close)?;
            rest = &content[end + close.len()..];
            return Some(content[..end].trim());
        }
    })
}

/// Time and finite numbers in the elements `names` of a state vector.
fn state<const N: usize>(xml: &str, names: [&str; N], epoch: UtcTime) -> Result<(f64, [f64; N])> {
    let text = |name: &str| element(xml, name).ok_or_else(|| error(format!("no <{name}>")));
    let time: UtcTime = text("utc")?
        .parse()
        .map_err(|e| error(format!("<utc>: {e}")))?;
    let mut values = [0.0; N];
    for (value, name) in values.iter_mut().zip(names) {
        let text = text(name)?;
        *value = text
            .parse()
            .ok()
            .filter(|v: &f64| v.is_finite())
            .ok_or_else(|| error(format!("<{name}> is {text:?}")))?;
    }
    Ok((time.seconds_since(epoch), values))
}

/// An orbit ephemeris file (`NISAR_ANC_J_PR_MOE`, `POE`, `FOE`, ...), with times in
/// seconds since `epoch`. Positions and velocities are Earth-fixed.
pub fn parse_orbit(xml: &str, epoch: UtcTime) -> Result<Orbit> {
    let vectors = elements(xml, "orbitStateVector")
        .map(|v| {
            let (time, [x, y, z, vx, vy, vz]) = state(v, ["x", "y", "z", "vx", "vy", "vz"], epoch)?;
            Ok(StateVector {
                time,
                position: Vec3::new(x, y, z),
                velocity: Vec3::new(vx, vy, vz),
            })
        })
        .collect::<Result<Vec<_>>>()?;
    Orbit::new(vectors).map_err(|e| error(e.to_string()))
}

/// A radar pointing file (`NISAR_ANC_L_PR_NRP`, `FRP`, ...) for the L-band radar, with
/// times in seconds since `epoch`. `q0` is the scalar part of the quaternions.
pub fn parse_attitude(xml: &str, epoch: UtcTime) -> Result<Attitude> {
    let band = element(xml, "LSAR").ok_or_else(|| error("no <LSAR>"))?;
    let samples = elements(band, "radarPointingStateVector")
        .map(|v| state(v, ["q0", "q1", "q2", "q3"], epoch))
        .collect::<Result<Vec<_>>>()?;
    Attitude::new(samples).ok_or_else(|| error("too few quaternions, or not in order of time"))
}

// ---------------------------------------------------------------------------
// External calibration

/// Constants for one channel, from an `EXT_CAL` file.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChannelCalibration {
    /// Common and differential delay together, to be added to slant ranges, m.
    pub range_delay: f64,
    /// Phase of the channel, rad. The image is multiplied by `exp(-j phase)`: isce3
    /// puts `exp(+j phase)` on the replica, which range compression conjugates.
    pub phase: f64,
    /// Radiometric scale factor, an amplitude.
    pub scale: f64,
    /// Range at which the correction for the distance is 1, m.
    pub reference_range: f64,
}

/// An `EXT_CAL` file, as isce3 reads it (`nisar/products/readers/rslc_cal.py`).
#[derive(Debug, Clone, PartialEq)]
pub struct ExternalCalibration {
    /// Values by the keys that lead to them.
    values: BTreeMap<Vec<String>, String>,
}

impl ExternalCalibration {
    pub fn parse(yaml: &str) -> Result<Self> {
        let mut values = BTreeMap::new();
        // Keys of the enclosing mappings, with their indentation.
        let mut keys: Vec<(usize, String)> = Vec::new();
        // Indentation of the key whose value is the block of text being read.
        let mut text: Option<usize> = None;
        for (number, line) in yaml.lines().enumerate() {
            let content = line.trim_start();
            let indent = line.len() - content.len();
            if content.is_empty() || text.is_some_and(|t| indent > t) {
                continue;
            }
            text = None;
            if content.starts_with('#') || content == "---" {
                continue;
            }
            let content = content.split(" #").next().unwrap_or("").trim_end();
            let bad = || error(format!("line {}: not \"key: value\"", number + 1));
            let (key, value) = content.split_once(':').ok_or_else(bad)?;
            let value = value.trim();
            keys.retain(|(i, _)| *i < indent);
            keys.push((indent, key.trim().to_string()));
            if value.starts_with(['>', '|']) {
                text = Some(indent);
            } else if !value.is_empty() && value != "null" && value != "~" {
                let path = keys.iter().map(|(_, k)| k.clone()).collect();
                values.insert(path, value.trim_matches(['"', '\'']).to_string());
            }
        }
        Ok(Self { values })
    }

    fn text(&self, keys: &[&str]) -> Option<&str> {
        let keys: Vec<String> = keys.iter().map(|k| k.to_string()).collect();
        self.values.get(&keys).map(String::as_str)
    }

    fn number(&self, keys: &[&str]) -> Result<Option<f64>> {
        let parse = |v: &str| {
            let number = v.parse().ok().filter(|v: &f64| v.is_finite());
            number.ok_or_else(|| error(format!("{} is {v:?}", keys.join("/"))))
        };
        self.text(keys).map(parse).transpose()
    }

    /// An error if the file is not for data taken at `time`.
    pub fn check_validity(&self, time: UtcTime) -> Result<()> {
        let bound = |key: &str| {
            let parse = |v: &str| {
                v.parse::<UtcTime>()
                    .map_err(|e| error(format!("{key}: {e}")))
            };
            self.text(&[key]).map(parse).transpose()
        };
        let after = bound("Valid for Data Acquired After Date")?;
        let before = bound("Valid for Data Acquired Before Date")?;
        if after.is_some_and(|t| time < t) || before.is_some_and(|t| time > t) {
            return Err(error(format!("the calibration is not valid at {time}")));
        }
        Ok(())
    }

    /// Constants for a channel of the given transmitted bandwidth, Hz, such as `HV`.
    ///
    /// The section for the bandwidth replaces *whole* entries of the default section:
    /// what is missing in its `HH` is not looked up in the default `HH`.
    pub fn channel(&self, bandwidth: f64, polarisation: &str) -> Result<ChannelCalibration> {
        let mode = match bandwidth {
            b if b > 60e6 => "Override 77 MHz",
            b if b > 30e6 => "Override 40 MHz",
            b if b > 10e6 => "Override 20 MHz",
            _ => "Override 5 MHz",
        };
        let section = |key: &str| {
            let has = |section: &str| {
                self.values
                    .keys()
                    .any(|k| k.len() > 2 && k[0] == "Calibration" && k[1] == section && k[2] == key)
            };
            [mode, "Default"].into_iter().find(|s| has(s))
        };
        let common = match section("Common Delay (m)") {
            Some(s) => self.number(&["Calibration", s, "Common Delay (m)"])?,
            None => None,
        };
        let own =
            section(polarisation).ok_or_else(|| error(format!("nothing about {polarisation}")))?;
        let own = |key: &str| self.number(&["Calibration", own, polarisation, key]);
        if own("Radiometric Scale Factor Slope (/degree)")?.is_some_and(|slope| slope != 0.0) {
            // Not implemented in isce3 either.
            return Err(error(
                "a scale factor that varies with elevation is not supported",
            ));
        }
        let reference_range = self.number(&["Reference Range (m)"])?.unwrap_or(900e3);
        if reference_range <= 0.0 {
            return Err(error("the reference range is not positive"));
        }
        Ok(ChannelCalibration {
            range_delay: common.unwrap_or(0.0) + own("Differential Delay (m)")?.unwrap_or(0.0),
            phase: own("Differential Phase (degrees)")?
                .unwrap_or(0.0)
                .to_radians(),
            scale: own("Radiometric Scale Factor")?.unwrap_or(1.0),
            reference_range,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn epoch() -> UtcTime {
        "2026-12-12T00:00:00".parse().unwrap()
    }

    #[test]
    fn orbits_are_read() {
        let vector = |i: usize| {
            format!(
                "<orbitStateVector index=\"{i}\">\n<utc>2026-12-12T00:00:{:02}.500000</utc>\n\
                 <x> {}.25</x><y>-2.0</y><z>3e6</z>\n<vx>7000.0</vx><vy>1.0</vy><vz>0</vz>\n\
                 <covariance><x>9 9</x></covariance></orbitStateVector>",
                10 * i,
                70_000 * i
            )
        };
        let vectors: String = (0..5).map(vector).collect();
        let xml = format!(
            "<orbitEphemeris><orbitStateVectorList count=\"5\">{vectors}</orbitStateVectorList>\
             </orbitEphemeris>"
        );
        let orbit = parse_orbit(&xml, epoch()).unwrap();
        assert_eq!(orbit.state_vectors().len(), 5);
        let v = orbit.state_vectors()[2];
        assert_eq!(v.time, 20.5);
        assert_eq!(v.position, Vec3::new(140_000.25, -2.0, 3e6));
        assert_eq!(v.velocity, Vec3::new(7000.0, 1.0, 0.0));
        assert!(parse_orbit("<orbitEphemeris/>", epoch()).is_err());
        let e = parse_orbit(&xml.replace("<vz>0</vz>", "<vz>nan</vz>"), epoch());
        assert_eq!(e.unwrap_err().to_string(), "<vz> is \"nan\"");
    }

    #[test]
    fn pointing_is_that_of_the_l_band() {
        let vector = |s: usize, q: f64| {
            format!(
                "<radarPointingStateVector index=\"1\"><utc>2026-12-12T00:00:0{s}</utc>\
                 <yaw>1</yaw><q0>{q}</q0><q1>0</q1><q2>0</q2><q3>0</q3>\
                 </radarPointingStateVector>"
            )
        };
        let list = |q| {
            format!(
                "<radarPointingStateVectorList count=\"2\">{}{}</radarPointingStateVectorList>",
                vector(1, q),
                vector(2, q)
            )
        };
        let xml = format!("<SSAR>{}</SSAR>\n<LSAR>{}</LSAR>", list(0.5), list(1.0));
        let expected = [1.0, 2.0].map(|t| (t, [1.0, 0.0, 0.0, 0.0]));
        assert_eq!(
            parse_attitude(&xml, epoch()).unwrap(),
            Attitude::new(expected.to_vec()).unwrap()
        );
        assert!(parse_attitude(&list(1.0), epoch()).is_err());
    }

    const YAML: &str = "\
# A comment: with a colon
Notes: >-
  Some text: not a key
  more

Valid for Data Acquired After Date: 2025-08-01T00:00:00
Valid for Data Acquired Before Date:
Reference Range (m): 850e3
Calibration:
  Default:
    # indented comment
    Common Delay (m): -57.0
    HH:
      Differential Delay (m): 0.5
      Differential Phase (degrees): 10
      Radiometric Scale Factor: 100.0
    HV:
      Differential Phase (degrees): -90 # trailing
      Radiometric Scale Factor: 200.0
      Radiometric Scale Factor Slope (/degree): 0.0
  Override 5 MHz:
    HH:
      Radiometric Scale Factor: 300.0
  Override 20 MHz:
    Common Delay (m): -53.0
";

    #[test]
    fn overrides_replace_whole_entries() {
        let cal = ExternalCalibration::parse(YAML).unwrap();
        let hh = cal.channel(20e6, "HH").unwrap();
        assert_eq!((hh.range_delay, hh.scale), (-52.5, 100.0));
        assert_eq!(hh.phase, 10f64.to_radians());
        assert_eq!(hh.reference_range, 850e3);
        let hv = cal.channel(20e6, "HV").unwrap();
        assert_eq!((hv.range_delay, hv.phase), (-53.0, (-90f64).to_radians()));
        // The entry for 5 MHz has no delay and no phase of its own.
        let hh = cal.channel(5e6, "HH").unwrap();
        assert_eq!((hh.range_delay, hh.phase, hh.scale), (-57.0, 0.0, 300.0));
        assert!(cal.channel(20e6, "VV").is_err());
        assert!(cal.check_validity(epoch()).is_ok());
        assert!(cal.check_validity("2025-07-31".parse().unwrap()).is_err());
    }

    #[test]
    fn what_is_not_understood_is_refused() {
        assert!(ExternalCalibration::parse("just text").is_err());
        let slope = YAML.replace("Slope (/degree): 0.0", "Slope (/degree): 0.1");
        let cal = ExternalCalibration::parse(&slope).unwrap();
        assert!(cal.channel(20e6, "HV").is_err());
        let bad = ExternalCalibration::parse(&YAML.replace("850e3", "far")).unwrap();
        assert!(bad.channel(20e6, "HH").is_err());
    }
}
