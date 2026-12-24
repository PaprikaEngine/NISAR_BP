//! Surveyed corner reflectors: where they should appear in an image, and where they do.
//!
//! The surveys come from NISAR's `CORNER_REFLECTORS` files, whose columns
//! `nisar/cal/corner_reflector.py` in isce3 describes. A position is moved from the time
//! of its survey to that of the image with the velocity given there, which is that of the
//! tectonic plate. The tides of the solid Earth, up to some 0.2 m, are *not* included,
//! nor is the ionosphere, which delays L-band echoes by metres.

use crate::{
    ancillary::{AncillaryError, error},
    compare::{PointResponse, TARGET_CHIP, View, point_response},
    geolocation::time_at_sine,
    geometry::Vec3,
    orbit::{Geodetic, Orbit, OrbitError, WGS84},
    utc::UtcTime,
};

/// One survey of a reflector.
#[derive(Debug, Clone, PartialEq)]
pub struct Reflector {
    pub id: String,
    /// Position of the apex at the time of the survey.
    pub place: Geodetic,
    /// Heading of its base and tilt, rad.
    pub azimuth: f64,
    pub elevation: f64,
    /// Length of a leg, m.
    pub side_length: f64,
    pub survey: UtcTime,
    /// What it can be used for at L-band: the shape of the response (1), radiometry
    /// (2), position (4). 0 if out of service. More bits are for S-band.
    pub validity: u32,
    /// Towards east, north and up, m/s.
    pub velocity: [f64; 3],
}

impl Reflector {
    /// Bit of `validity` for use of the position.
    pub const GEOMETRY: u32 = 4;

    /// Earth-fixed position at `time`.
    pub fn position(&self, time: UtcTime) -> Vec3 {
        let longitude = self.place.longitude;
        let east = Vec3::new(-longitude.sin(), longitude.cos(), 0.0);
        let up = self.place.up();
        let north = up.cross(east);
        let [e, n, u] = self.velocity;
        let moved = (east * e + north * n + up * u) * time.seconds_since(self.survey);
        WGS84.to_ecef(self.place) + moved
    }

    /// Zero-Doppler time and slant range of `position`, the coordinates of a radar
    /// grid. Times are relative to the epoch of the orbit; `guess` is where to start
    /// looking.
    pub fn radar_coordinates(
        position: Vec3,
        orbit: &Orbit,
        guess: f64,
    ) -> Result<(f64, f64), OrbitError> {
        let time = time_at_sine(orbit, position, 0.0, guess)?;
        Ok((time, orbit.state(time)?.position.distance(position)))
    }
}

/// Reads a `CORNER_REFLECTORS` file: all surveys, in the order of the file, and a
/// message for each line left out because its position is not on Earth. (Versions 007 and
/// 008 have one, `NZ01`, whose latitude and longitude are probably swapped.)
pub fn parse_reflectors(csv: &str) -> Result<(Vec<Reflector>, Vec<String>), AncillaryError> {
    let mut reflectors = Vec::new();
    let mut left_out = Vec::new();
    for (i, line) in csv.lines().enumerate() {
        let line = line.trim();
        let header = line
            .trim_start_matches('"')
            .starts_with("Corner reflector ID");
        if line.is_empty() || line.starts_with('#') || header {
            continue;
        }
        let bad = |what: &str| error(format!("line {}: {what}", i + 1));
        let fields: Vec<&str> = line
            .split(',')
            .map(|f| f.trim().trim_matches('"'))
            .collect();
        // The shape was added to the format later.
        if !(12..=13).contains(&fields.len()) {
            return Err(bad("not 12 or 13 columns"));
        }
        let number = |k: usize| {
            let value = fields[k].parse().ok().filter(|v: &f64| v.is_finite());
            value.ok_or_else(|| bad(&format!("{:?} is not a number", fields[k])))
        };
        let (latitude, longitude) = (number(1)?, number(2)?);
        if latitude.abs() > 90.0 || longitude.abs() > 360.0 {
            left_out.push(format!(
                "line {}: {} at latitude {latitude}, longitude {longitude}",
                i + 1,
                fields[0]
            ));
            continue;
        }
        reflectors.push(Reflector {
            id: fields[0].to_string(),
            place: Geodetic::from_degrees(latitude, longitude, number(3)?),
            azimuth: number(4)?.to_radians(),
            elevation: number(5)?.to_radians(),
            side_length: number(6)?,
            survey: fields[7].parse().map_err(|_| bad("no survey date"))?,
            validity: fields[8].parse().map_err(|_| bad("no validity"))?,
            velocity: [number(9)?, number(10)?, number(11)?],
        });
    }
    Ok((reflectors, left_out))
}

/// The reflectors in service at `time`: the last survey of each before then, unless that
/// says it is not valid for anything.
pub fn in_service(surveys: &[Reflector], time: UtcTime) -> Vec<Reflector> {
    let mut latest: Vec<&Reflector> = Vec::new();
    for survey in surveys.iter().filter(|s| s.survey <= time) {
        match latest.iter_mut().find(|l| l.id == survey.id) {
            Some(known) if survey.survey > known.survey => *known = survey,
            Some(_) => {}
            None => latest.push(survey),
        }
    }
    let valid = latest.into_iter().filter(|r| r.validity != 0);
    valid.cloned().collect()
}

/// A reflector found in an image.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sighting {
    pub response: PointResponse,
    /// Rows and columns from the expected to the measured position.
    pub offset: (f64, f64),
    /// Peak power over the mean power around it, dB.
    pub contrast_db: f64,
}

/// Looks for the brightest point within `reach` rows and columns of the `expected` place
/// and measures it. `centre` is the Doppler centroid in cycles per row.
///
/// `None` if there is too little image around it or the peak is no point response. A
/// small contrast means that no reflector was seen: some pixel is always the brightest.
pub fn find(
    image: View,
    expected: (f64, f64),
    reach: (usize, usize),
    centre: f64,
) -> Option<Sighting> {
    let half = TARGET_CHIP / 2;
    let columns = image.columns;
    let around = |place: f64, reach: usize, len: usize| {
        let place = place.round();
        let inside = place >= half as f64 && place + half as f64 <= len as f64;
        inside.then(|| {
            let place = place as usize;
            place.saturating_sub(reach).max(half)..(place + reach + 1).min(len - half + 1)
        })
    };
    let rows = around(expected.0, reach.0, image.rows())?;
    let samples = around(expected.1, reach.1, columns)?;
    let power = |(r, c): (usize, usize)| image.at(r, c).norm_sqr();
    let peak = rows
        .flat_map(|r| samples.clone().map(move |c| (r, c)))
        .max_by(|&a, &b| power(a).total_cmp(&power(b)))?;
    let response = point_response(image, peak, centre).ok()?;
    let mut surroundings = (0.0, 0);
    for r in peak.0 - half..peak.0 + half {
        for c in peak.1 - half..peak.1 + half {
            // Without the sidelobes, which are along the axes.
            if r.abs_diff(peak.0) > 8 && c.abs_diff(peak.1) > 8 {
                surroundings = (surroundings.0 + power((r, c)), surroundings.1 + 1);
            }
        }
    }
    let mean = surroundings.0 / f64::from(surroundings.1);
    Some(Sighting {
        response,
        offset: (
            response.position.0 - expected.0,
            response.position.1 - expected.1,
        ),
        contrast_db: 10.0 * (response.peak.norm_sqr() / mean).log10(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex32;

    const CSV: &str = "\
Corner reflector ID,Latitude (deg),Longitude (deg),Height above ellipsoid (m),Azimuth (deg),\
Tilt / Elevation (deg),Side length (m),Survey Date,Validity,Velocity East (m/s),\
Velocity North (m/s),Velocity Up (m/s),Shape
A1,30.0,131.0,40.0,350,14,2.4, 2024-01-01T00:00:00.0000,7,1e-9,-2e-9,0,Triangular
A1,30.1,131.0,40.0,350,14,2.4, 2025-01-01T00:00:00.0000,7,1e-9,-2e-9,3e-9,Triangular
A1,30.2,131.0,40.0,350,14,2.4, 2027-01-01T00:00:00.0000,7,0,0,0,Triangular
B2,10.0,-20.0,0.0,0,0,1.0,2024-06-01T00:00:00,7,0,0,0
B2,10.0,-20.0,0.0,0,0,1.0,2025-06-01T00:00:00,0,0,0,0
";

    #[test]
    fn the_last_survey_before_the_image_counts() {
        let (surveys, left_out) = parse_reflectors(CSV).unwrap();
        assert!(left_out.is_empty());
        assert_eq!(surveys.len(), 5);
        let now: UtcTime = "2026-01-01".parse().unwrap();
        let found = in_service(&surveys, now);
        // B2 was taken out of service.
        assert_eq!(found, surveys[1..2]);
        let earlier = in_service(&surveys, "2024-07-01".parse().unwrap());
        assert_eq!(earlier, [surveys[0].clone(), surveys[3].clone()]);
    }

    #[test]
    fn positions_drift_with_the_plate() {
        let reflector = &parse_reflectors(CSV).unwrap().0[1];
        let year = 365.0 * 86400.0;
        let moved = reflector.position("2026-01-01".parse().unwrap());
        let place = WGS84.to_geodetic(moved);
        let north = (place.latitude - reflector.place.latitude) * 6.352e6;
        let east = (place.longitude - reflector.place.longitude) * 6.378e6 * 0.866;
        assert!((north + 2e-9 * year).abs() < 1e-3, "{north}");
        assert!((east - 1e-9 * year).abs() < 1e-3, "{east}");
        assert!((place.height - 40.0 - 3e-9 * year).abs() < 1e-3);
    }

    #[test]
    fn malformed_lines_are_named() {
        for (from, to) in [
            ("B2,10.0", "B2,north"),
            ("2024-06-01", "June"),
            ("-20.0,0.0,", "-20.0,"),
        ] {
            let error = parse_reflectors(&CSV.replacen(from, to, 1)).unwrap_err();
            assert!(error.to_string().starts_with("line 5: "), "{error}");
        }
        let swapped = CSV.replacen("B2,10.0,-20.0", "B2,169.2,-44.7", 1);
        let (surveys, left_out) = parse_reflectors(&swapped).unwrap();
        assert_eq!(surveys.len(), 4);
        assert_eq!(left_out, ["line 5: B2 at latitude 169.2, longitude -44.7"]);
    }

    #[test]
    fn a_shifted_target_is_measured() {
        let (rows, columns) = (100, 120);
        let (y, x) = (51.3, 63.8);
        let sinc = |v: f64| {
            if v == 0.0 {
                1.0
            } else {
                (std::f64::consts::PI * v).sin() / (std::f64::consts::PI * v)
            }
        };
        let value = |i: usize| {
            let (r, c) = ((i / columns) as f64, (i % columns) as f64);
            100.0 * sinc((r - y) * 0.7) * sinc((c - x) * 0.8)
        };
        let clutter = |i: usize| if i * 7 % 5 < 2 { 0.1 } else { -0.1 };
        let image: Vec<Complex32> = (0..rows * columns)
            .map(|i| Complex32::new(value(i) as f32, clutter(i)))
            .collect();
        let view = View::new(&image, columns);
        let found = find(view, (50.0, 64.0), (4, 4), 0.0).unwrap();
        assert!((found.offset.0 - 1.3).abs() < 0.01, "{found:?}");
        assert!((found.offset.1 + 0.2).abs() < 0.01, "{found:?}");
        assert!(found.contrast_db > 40.0);
        // Too close to the edge.
        assert_eq!(find(view, (20.0, 64.0), (4, 4), 0.0), None);
    }
}
