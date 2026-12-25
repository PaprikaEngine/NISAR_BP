//! Tides of the solid Earth.
//!
//! The ground rises and falls by up to some 0.3 m twice a day under the pull of Moon and
//! Sun, and a surveyed point with it: coordinates in the ITRF are free of this motion.
//! [`displacement`] follows the IERS Conventions (2010), section 7.1.1: the elastic
//! response of degrees 2 and 3 (their step 1, equations 7.5 and 7.6), and of step 2 only
//! the largest term, that of the tide K1. What is left out (the response out of phase and the
//! other frequencies) is a few millimetres. With the positions of [`sun_and_moon`],
//! which are good to some 0.1°, the error is below 1 cm; the test compares it with the
//! example of the IERS.
//!
//! As there, the permanent part of the tide is included, as it is to be added to
//! coordinates of the ITRF. The load of the ocean tides (up to 1 or 2 cm near the coast) and
//! the motion of the pole (below 1 cm) are not.

use std::f64::consts::TAU;

use crate::{geometry::Vec3, orbit::WGS84, utc::UtcTime};

/// Mass of the Moon and of the Sun over that of the Earth.
const MOON_MASS: f64 = 0.012_300_037_1;
const SUN_MASS: f64 = 332_946.048_2;
/// Equatorial radius of the conventions, m.
const EARTH_RADIUS: f64 = 6_378_136.6;

/// Earth-fixed positions of the Sun and the Moon, m, by the short series of
/// O. Montenbruck and E. Gill, Satellite Orbits (2000), section 3.3.2.
pub fn sun_and_moon(time: UtcTime) -> (Vec3, Vec3) {
    let noon: UtcTime = "2000-01-01T12:00:00".parse().expect("is a time");
    let days = time.seconds_since(noon) / 86_400.0;
    // Terrestrial time is ahead of UTC by 69.2 s since 2017, and by at most 5 s less in
    // the 20 years before; the Moon moves by 0.001 degrees in 7 s.
    let centuries = (days + 69.184 / 86_400.0) / 36_525.0;
    // Angles in degrees, from the mean equinox of the date.
    let precession = 1.3972 * centuries;
    let sin = |degrees: f64| degrees.to_radians().sin();
    let cos = |degrees: f64| degrees.to_radians().cos();

    let anomaly = 357.5256 + 35_999.049 * centuries;
    let longitude = 282.94
        + anomaly
        + (6892.0 * sin(anomaly) + 72.0 * sin(2.0 * anomaly)) / 3600.0
        + precession;
    let distance = (149.619 - 2.499 * cos(anomaly) - 0.021 * cos(2.0 * anomaly)) * 1e9;
    let sun = (longitude, 0.0, distance);

    let mean = 218.31617 + 481_267.880_88 * centuries - precession;
    let l = 134.96292 + 477_198.867_53 * centuries;
    let s = 357.52543 + 35_999.049_44 * centuries;
    let f = 93.27283 + 483_202.018_73 * centuries;
    let d = 297.85027 + 445_267.111_35 * centuries;
    let excess = 22_640.0 * sin(l) + 769.0 * sin(2.0 * l) - 4586.0 * sin(l - 2.0 * d)
        + 2370.0 * sin(2.0 * d)
        - 668.0 * sin(s)
        - 412.0 * sin(2.0 * f)
        - 212.0 * sin(2.0 * l - 2.0 * d)
        - 206.0 * sin(l + s - 2.0 * d)
        + 192.0 * sin(l + 2.0 * d)
        - 165.0 * sin(s - 2.0 * d)
        + 148.0 * sin(l - s)
        - 125.0 * sin(d)
        - 110.0 * sin(l + s)
        - 55.0 * sin(2.0 * f - 2.0 * d);
    let argument = f + (excess + 412.0 * sin(2.0 * f) + 541.0 * sin(s)) / 3600.0;
    let latitude = 18_520.0 * sin(argument) - 526.0 * sin(f - 2.0 * d)
        + 44.0 * sin(l + f - 2.0 * d)
        - 31.0 * sin(-l + f - 2.0 * d)
        - 25.0 * sin(-2.0 * l + f)
        - 23.0 * sin(s + f - 2.0 * d)
        + 21.0 * sin(-l + f)
        + 11.0 * sin(-s + f - 2.0 * d);
    let distance = 385_000.0
        - 20_905.0 * cos(l)
        - 3699.0 * cos(2.0 * d - l)
        - 2956.0 * cos(2.0 * d)
        - 570.0 * cos(2.0 * l)
        + 246.0 * cos(2.0 * l - 2.0 * d)
        - 205.0 * cos(s - 2.0 * d)
        - 171.0 * cos(l + 2.0 * d)
        - 152.0 * cos(l + s - 2.0 * d);
    let moon = (
        mean + excess / 3600.0 + precession,
        latitude / 3600.0,
        distance * 1e3,
    );

    let obliquity = 23.4393 - 0.0130 * centuries;
    let earth_fixed = |(longitude, latitude, distance): (f64, f64, f64)| {
        let x = cos(longitude) * cos(latitude);
        let y = sin(longitude) * cos(latitude);
        let z = sin(latitude);
        let (y, z) = (
            y * cos(obliquity) - z * sin(obliquity),
            y * sin(obliquity) + z * cos(obliquity),
        );
        let turn = sidereal_angle(days);
        let (sin, cos) = turn.sin_cos();
        Vec3::new(x * cos + y * sin, y * cos - x * sin, z) * distance
    };
    (earth_fixed(sun), earth_fixed(moon))
}

/// Mean sidereal time at Greenwich, rad, some days after noon of 1 January 2000.
fn sidereal_angle(days: f64) -> f64 {
    (280.460_618_37 + 360.985_647_366_29 * days)
        .to_radians()
        .rem_euclid(TAU)
}

/// How far the solid Earth at the Earth-fixed position `x` is displaced at `time`, m.
pub fn displacement(x: Vec3, time: UtcTime) -> Vec3 {
    let (sun, moon) = sun_and_moon(time);
    let noon: UtcTime = "2000-01-01T12:00:00".parse().expect("is a time");
    let sidereal = sidereal_angle(time.seconds_since(noon) / 86_400.0);
    pulled(x, sun, moon, sidereal)
}

/// The displacement for given positions of the Sun and the Moon, and sidereal time.
fn pulled(x: Vec3, sun: Vec3, moon: Vec3, sidereal: f64) -> Vec3 {
    let up = x.normalized();
    let sine = up.z;
    let zonal = 0.5 * (3.0 * sine * sine - 1.0);
    // Love and Shida numbers of degree 2 and 3.
    let (h2, l2) = (0.6078 - 0.0006 * zonal, 0.0847 + 0.0002 * zonal);
    let (h3, l3) = (0.292, 0.015);
    let mut sum = Vec3::ZERO;
    for (body, mass) in [(sun, SUN_MASS), (moon, MOON_MASS)] {
        let (distance, towards) = (body.norm(), body.normalized());
        let ratio = EARTH_RADIUS / distance;
        let c = towards.dot(up);
        let aside = towards - up * c;
        let second = mass * EARTH_RADIUS * ratio.powi(3);
        let third = second * ratio;
        sum = sum
            + (up * (h2 * (1.5 * c * c - 0.5)) + aside * (3.0 * l2 * c)) * second
            + (up * (h3 * (2.5 * c * c * c - 1.5 * c)) + aside * (l3 * (7.5 * c * c - 1.5)))
                * third;
    }
    // K1, whose period is near a resonance of the core.
    let place = WGS84.to_geodetic(x);
    let cosine = (1.0 - sine * sine).sqrt();
    sum + up * (-0.0253 * sine * cosine * (sidereal + place.longitude).sin())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// First example in the program DEHANTTIDEINEL.F of the IERS Conventions, for 13
    /// April 2009, 0 h: a station in Germany, and the positions of Sun and Moon.
    const STATION: Vec3 = Vec3::new(4_075_578.385, 931_852.890, 4_801_570.154);
    const SUN: Vec3 = Vec3::new(137_859_926_952.015, 54_228_127_881.435, 23_509_422_341.696);
    const MOON: Vec3 = Vec3::new(
        -179_996_231.920_342,
        -312_468_450.131_567,
        -169_288_918.592_16,
    );
    const EXPECTED: Vec3 = Vec3::new(0.077_004_2, 0.063_040_6, 0.055_165_7);

    #[test]
    fn the_example_of_the_iers_is_met() {
        // Sun and Moon as given there.
        let noon: UtcTime = "2000-01-01T12:00:00".parse().unwrap();
        let days = |time: UtcTime| time.seconds_since(noon) / 86_400.0;
        let midnight: UtcTime = "2009-04-13".parse().unwrap();
        let found = pulled(STATION, SUN, MOON, sidereal_angle(days(midnight)));
        println!("{found:?}");
        assert!(found.distance(EXPECTED) < 0.006);

        // Relative to the stars they are right for 0 h. They were turned by some other
        // angle, the same for both.
        let (sun, moon) = sun_and_moon(midnight);
        let longitude = |x: Vec3| x.y.atan2(x.x);
        let (sin, cos) = (longitude(SUN) - longitude(sun)).sin_cos();
        let turned = |v: Vec3| Vec3::new(v.x * cos - v.y * sin, v.x * sin + v.y * cos, v.z);
        for (own, theirs) in [(sun, SUN), (moon, MOON)] {
            let error = turned(own).distance(theirs) / theirs.norm();
            println!("{error:e}");
            assert!(error < 2e-3);
        }
    }

    #[test]
    fn the_ground_rises_under_the_moon_and_opposite_it() {
        let time: UtcTime = "2026-12-24T02:40:00".parse().unwrap();
        let (sun, moon) = sun_and_moon(time);
        // The Sun is in the south at Greenwich at noon, within a minute at Christmas.
        let hours = 12.0 - sun.y.atan2(sun.x).to_degrees() / 15.0;
        assert!((hours - 2.0 - 40.0 / 60.0).abs() < 0.03, "{hours}");
        let r = 6.37e6;
        // A quarter turn from it the ground sinks.
        let aside = moon.cross(Vec3::new(0.0, 0.0, 1.0)).normalized();
        let height = |x: Vec3| displacement(x, time).dot(x.normalized());
        let towards = moon.normalized() * r;
        assert!(height(towards) > 0.1 && height(-towards) > 0.1);
        assert!(height(aside * r) < height(towards) - 0.2);
    }
}
