//! Surveyed corner reflectors: where they should appear in an image, and where they do.
//!
//! The surveys come from NISAR's `CORNER_REFLECTORS` files, whose columns
//! `nisar/cal/corner_reflector.py` in isce3 describes. A position is moved from the time
//! of its survey to that of the image with the velocity given there, which is that of the
//! tectonic plate. The tides of the solid Earth, up to some 0.2 m, are *not* included
//! ([`crate::tides`] has them), nor is the ionosphere, which delays L-band echoes by metres.
//!
//! A trihedral reflector answers only a radar that is in front of all three of its
//! plates. [`Reflector::cross_section`] tells how strongly, and [`Visibility`] whether
//! there is any point in looking for it.

use std::fmt;

use crate::{
    ancillary::{AncillaryError, error},
    compare::{PointResponse, TARGET_CHIP, View, point_response},
    geolocation::time_at_sine,
    geometry::Vec3,
    orbit::{Geodetic, Orbit, OrbitError, WGS84},
    utc::UtcTime,
};

/// Shape of the three plates.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shape {
    Triangular,
    Square,
}

/// One survey of a reflector.
#[derive(Debug, Clone, PartialEq)]
pub struct Reflector {
    pub id: String,
    /// Position of the apex at the time of the survey.
    pub place: Geodetic,
    /// Heading of its base, rad, clockwise from north. It looks 90 degrees to the right
    /// of that: at an azimuth of 170 degrees, to 260 degrees, about west.
    pub azimuth: f64,
    /// Angle by which it is tilted backwards, rad. Without, it looks up by 35.3 degrees.
    pub elevation: f64,
    /// Length of a leg, m.
    pub side_length: f64,
    pub shape: Shape,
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

    /// Bit of `validity` for use of the shape of the response.
    pub const RESPONSE: u32 = 1;

    /// Unit vectors along its three legs, Earth-fixed, as defined by `cr_to_enu_rotation`
    /// in isce3. The last is the one that is upright without a tilt.
    pub fn legs(&self) -> [Vec3; 3] {
        let up = self.place.up();
        let longitude = self.place.longitude;
        let east = Vec3::new(-longitude.sin(), longitude.cos(), 0.0);
        let north = up.cross(east);
        let (sin, cos) = self.azimuth.sin_cos();
        let ahead = east * cos - north * sin;
        let right = -(east * sin + north * cos);
        let (sin, cos) = self.elevation.sin_cos();
        let level = ahead * cos + up * sin;
        let half = std::f64::consts::FRAC_1_SQRT_2;
        [
            (level + right) * half,
            (level - right) * half,
            up * cos - ahead * sin,
        ]
    }

    /// Unit vector of the direction it looks to, Earth-fixed.
    pub fn boresight(&self) -> Vec3 {
        let [a, b, c] = self.legs();
        (a + b + c).normalized()
    }

    /// Radar cross-section, m², seen from the direction of the unit vector `towards`,
    /// for a wavelength in m. `None` if that is behind one of the plates.
    ///
    /// Three reflections at perfect plates (Bonkowski et al. 1953; Doerry and Brock,
    /// SAND2009-2993), as in isce3's `eval_trihedral_rcs_model`.
    pub fn cross_section(&self, towards: Vec3, wavelength: f64) -> Option<f64> {
        let mut cosines = self.legs().map(|leg| leg.dot(towards));
        cosines.sort_by(f64::total_cmp);
        let [p1, p2, p3] = cosines;
        if p1 <= 0.0 {
            return None;
        }
        let area = match self.shape {
            Shape::Triangular => {
                let sum = p1 + p2 + p3;
                if p1 + p2 > p3 {
                    sum - 2.0 / sum
                } else {
                    4.0 * p1 * p2 / sum
                }
            }
            Shape::Square if p2 >= 0.5 * p3 => p1 * (4.0 - p3 / p2),
            Shape::Square => 4.0 * p1 * p2 / p3,
        };
        let area = area * self.side_length.powi(2);
        Some(4.0 * std::f64::consts::PI * (area / wavelength).powi(2))
    }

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
            shape: match fields.get(12).map(|s| s.to_lowercase()).as_deref() {
                None | Some("" | "triangular") => Shape::Triangular,
                Some("square") => Shape::Square,
                Some(_) => return Err(bad("unknown shape")),
            },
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

/// Whether a reflector can be expected in an image.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Visibility {
    Visible,
    /// On the side of the track the radar does not look to, or not passed at all.
    WrongSide,
    /// The beam passes over it while, or where, nothing is recorded.
    NotRecorded,
    /// Recorded, but it looks elsewhere.
    FacesAway,
    /// Looks towards the radar, but its cross-section is too small.
    Weak,
}

impl fmt::Display for Visibility {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Visible => "visible",
            Self::WrongSide => "wrong side",
            Self::NotRecorded => "not recorded",
            Self::FacesAway => "faces away",
            Self::Weak => "weak",
        })
    }
}

impl Visibility {
    /// From the side it is on, the share of the beam during which it was recorded, its
    /// cross-section, and the least cross-section worth looking for, m².
    pub fn of(right_side: bool, coverage: f64, cross_section: Option<f64>, least: f64) -> Self {
        match cross_section {
            _ if !right_side => Self::WrongSide,
            _ if coverage <= 0.0 => Self::NotRecorded,
            None => Self::FacesAway,
            Some(area) if area < least => Self::Weak,
            Some(_) => Self::Visible,
        }
    }
}

/// Whether `x` is to the left of the track, as seen from `antenna`.
pub fn is_left(antenna: Vec3, velocity: Vec3, x: Vec3) -> bool {
    velocity.cross(-antenna).dot(x - antenna) > 0.0
}

/// Standard deviation of the measured position of a point in clutter, in the unit of
/// `resolution` (the reciprocal of the bandwidth, not the -3 dB width):
/// `sqrt(3 / (2 SCR)) / π` times that, for a ratio `scr` of the peak power to the mean
/// power of the clutter. R. Bamler and M. Eineder, IEEE Geosci. Remote Sens. Lett. 2(2),
/// 2005.
pub fn position_noise(resolution: f64, scr: f64) -> f64 {
    resolution * (1.5 / scr).sqrt() / std::f64::consts::PI
}

/// Mean and scatter of some values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ensemble {
    pub count: usize,
    pub mean: f64,
    /// Standard deviation of a single value, with `count - 1`; NaN for one value.
    pub deviation: f64,
}

impl Ensemble {
    /// `None` if there are no values.
    pub fn of(values: &[f64]) -> Option<Self> {
        let n = values.len() as f64;
        let mean = values.iter().sum::<f64>() / n;
        let squares: f64 = values.iter().map(|v| (v - mean).powi(2)).sum();
        (!values.is_empty()).then(|| Self {
            count: values.len(),
            mean,
            deviation: (squares / (n - 1.0)).sqrt(),
        })
    }

    /// Standard error of the mean, if the values are independent.
    pub fn error(&self) -> f64 {
        self.deviation / (self.count as f64).sqrt()
    }
}

/// Slope of `y` over `x` by least squares, with its standard error. `None` for less than
/// three points, or if all `x` are the same.
pub fn slope(x: &[f64], y: &[f64]) -> Option<(f64, f64)> {
    assert_eq!(x.len(), y.len());
    let (mx, my) = (Ensemble::of(x)?.mean, Ensemble::of(y)?.mean);
    let sxx: f64 = x.iter().map(|x| (x - mx).powi(2)).sum();
    let sxy: f64 = x.iter().zip(y).map(|(x, y)| (x - mx) * (y - my)).sum();
    if x.len() < 3 || sxx <= 0.0 {
        return None;
    }
    let slope = sxy / sxx;
    let rest = x
        .iter()
        .zip(y)
        .map(|(x, y)| (y - my - slope * (x - mx)).powi(2));
    let variance = rest.sum::<f64>() / (x.len() - 2) as f64;
    Some((slope, (variance / sxx).sqrt()))
}

/// A reflector found in an image.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sighting {
    pub response: PointResponse,
    /// Rows and columns from the expected to the measured position.
    pub offset: (f64, f64),
    /// Peak power over the mean power around it, dB.
    pub contrast_db: f64,
    /// Peak power over that of the clutter: like the contrast, but the mean is derived from
    /// the median as for speckle, so other bright targets nearby do not matter. dB.
    pub clutter_db: f64,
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
    let mut surroundings = Vec::new();
    for r in peak.0 - half..peak.0 + half {
        for c in peak.1 - half..peak.1 + half {
            // Without the sidelobes, which are along the axes.
            if r.abs_diff(peak.0) > 8 && c.abs_diff(peak.1) > 8 {
                surroundings.push(power((r, c)));
            }
        }
    }
    let mean = surroundings.iter().sum::<f64>() / surroundings.len() as f64;
    surroundings.sort_by(f64::total_cmp);
    // The power of speckle is distributed exponentially.
    let clutter = surroundings[surroundings.len() / 2] / std::f64::consts::LN_2;
    let above = |power: f64| 10.0 * (response.peak.norm_sqr() / power).log10();
    Some(Sighting {
        response,
        offset: (
            response.position.0 - expected.0,
            response.position.1 - expected.1,
        ),
        contrast_db: above(mean),
        clutter_db: above(clutter),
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

    /// Heading and height above the horizon of a direction at the reflector, degrees.
    fn direction(r: &Reflector, v: Vec3) -> (f64, f64) {
        let (up, longitude) = (r.place.up(), r.place.longitude);
        let east = Vec3::new(-longitude.sin(), longitude.cos(), 0.0);
        let north = up.cross(east);
        let heading = v.dot(east).atan2(v.dot(north)).to_degrees();
        (heading.rem_euclid(360.0), v.dot(up).asin().to_degrees())
    }

    fn towards(r: &Reflector, heading: f64, height: f64) -> Vec3 {
        let (up, longitude) = (r.place.up(), r.place.longitude);
        let east = Vec3::new(-longitude.sin(), longitude.cos(), 0.0);
        let north = up.cross(east);
        let (h, e) = (heading.to_radians(), height.to_radians());
        (north * h.cos() + east * h.sin()) * e.cos() + up * e.sin()
    }

    #[test]
    fn reflectors_look_to_the_right_of_their_heading() {
        let reflector = &parse_reflectors(CSV).unwrap().0[0];
        let mut reflector = reflector.clone();
        // The Rosamond array: at 350 degrees "the boresight points to 80 degrees", at 170
        // to 260.
        for (azimuth, heading) in [(350.0f64, 80.0), (170.0, 260.0), (0.0, 90.0)] {
            for tilt in [0.0f64, 12.0] {
                reflector.azimuth = azimuth.to_radians();
                reflector.elevation = tilt.to_radians();
                let (h, e) = direction(&reflector, reflector.boresight());
                assert!((h - heading).abs() < 1e-9, "{h}");
                assert!((e - tilt - 35.264_389_7).abs() < 1e-6, "{e}");
                let [a, b, c] = reflector.legs();
                for (u, v) in [(a, b), (b, c), (c, a)] {
                    assert!(u.dot(v).abs() < 1e-12 && (u.norm() - 1.0).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn cross_sections_are_those_of_the_textbook() {
        const WAVELENGTH: f64 = 0.24;
        let mut r = parse_reflectors(CSV).unwrap().0[0].clone();
        let pi = std::f64::consts::PI;
        let fourth = r.side_length.powi(4) / WAVELENGTH.powi(2);
        let best = r.cross_section(r.boresight(), WAVELENGTH).unwrap();
        assert!((best / (4.0 * pi / 3.0 * fourth) - 1.0).abs() < 1e-9);
        // Falls off to about half at 20 degrees (Doerry and Brock), nothing from behind.
        let (h, e) = direction(&r, r.boresight());
        let aside = r.cross_section(towards(&r, h + 20.0, e), WAVELENGTH);
        let share = aside.unwrap() / best;
        assert!((0.4..0.8).contains(&share), "{share}");
        for heading in [h + 180.0, h + 60.0] {
            assert_eq!(r.cross_section(towards(&r, heading, e), WAVELENGTH), None);
        }
        r.shape = Shape::Square;
        let best = r.cross_section(r.boresight(), WAVELENGTH).unwrap();
        assert!((best / (12.0 * pi * fourth) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn what_can_be_seen() {
        use Visibility::*;
        for (side, coverage, area, expected) in [
            (true, 1.0, Some(2e3), Visible),
            (true, 0.3, Some(2e3), Visible),
            (true, 1.0, Some(9.0), Weak),
            (true, 1.0, None, FacesAway),
            (true, 0.0, Some(2e3), NotRecorded),
            (false, 1.0, Some(2e3), WrongSide),
        ] {
            assert_eq!(Visibility::of(side, coverage, area, 100.0), expected);
        }
        // Southwards over the equator, looking left means looking east.
        let antenna = Vec3::new(7.1e6, 0.0, 0.0);
        let south = Vec3::new(0.0, 0.0, -7.5e3);
        let east = Vec3::new(6.3e6, 6e5, 0.0);
        assert!(is_left(antenna, south, east) && !is_left(antenna, -south, east));
    }

    #[test]
    fn ensembles_and_slopes() {
        let e = Ensemble::of(&[1.0, 2.0, 3.0, 6.0]).unwrap();
        assert_eq!((e.count, e.mean), (4, 3.0));
        assert!((e.deviation - (14.0f64 / 3.0).sqrt()).abs() < 1e-12);
        assert!((e.error() - 0.5 * e.deviation).abs() < 1e-12);
        assert_eq!(Ensemble::of(&[]), None);
        let (a, error) = slope(&[0.0, 1.0, 3.0, 4.0], &[1.0, 3.0, 7.0, 9.0]).unwrap();
        assert!((a - 2.0).abs() < 1e-12 && error < 1e-12);
        assert_eq!(slope(&[1.0, 1.0, 1.0], &[1.0, 2.0, 3.0]), None);
        // 40 dB: 0.4 % of a resolution cell.
        assert!((position_noise(1.0, 1e4) - 0.0039).abs() < 1e-4);
    }

    #[test]
    fn malformed_lines_are_named() {
        for (from, to) in [
            ("B2,10.0", "B2,north"),
            ("2024-06-01", "June"),
            ("-20.0,0.0,", "-20.0,"),
            ("7,0,0,0\nB2", "7,0,0,0,Round\nB2"),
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
