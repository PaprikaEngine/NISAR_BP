//! Where the antenna looks: the Doppler centroid, and the elevation angle at which each
//! range is seen, from orbit, attitude and terrain.
//!
//! As in isce3, both are tabulated over time and slant range
//! (`isce3/geometry/doppler.py` and `isce3/focus/calibration_luts.py`).

use rayon::prelude::*;

use crate::{
    geolocation::{Attitude, Heights, LookSide, locate},
    geometry::Vec3,
    orbit::Orbit,
    rslc::DopplerTable,
};

/// Spacing of the tables of isce3, s and m.
const TIME_STEP: f64 = 1.0;
const RANGE_STEP: f64 = 2000.0;

/// What the tables are computed from.
pub struct Geometry<'a> {
    pub orbit: &'a Orbit,
    pub attitude: &'a Attitude,
    pub side: LookSide,
    pub ground: &'a dyn Heights,
    pub wavelength: f64,
}

impl Geometry<'_> {
    /// `value(time, range)` over the given intervals.
    fn table(
        &self,
        (first, last): (f64, f64),
        (near, far): (f64, f64),
        value: impl Fn(f64, f64) -> Option<f64> + Sync,
    ) -> Result<DopplerTable, String> {
        let axis = |start: f64, end: f64, step: f64| -> Vec<f64> {
            let n = ((end - start) / step).ceil().max(1.0) as usize;
            let step = (end - start) / n as f64;
            (0..=n).map(|i| start + i as f64 * step).collect()
        };
        let times = axis(first, last, TIME_STEP);
        let ranges = axis(near, far, RANGE_STEP);
        let values = (0..times.len() * ranges.len())
            .into_par_iter()
            .map(|i| {
                let (time, range) = (times[i / ranges.len()], ranges[i % ranges.len()]);
                value(time, range).ok_or_else(|| {
                    format!("no orbit, attitude or ground at {time} s and a range of {range} m")
                })
            })
            .collect::<Result<_, _>>()?;
        DopplerTable::new(times, ranges, values).ok_or_else(|| "empty interval".into())
    }

    /// Doppler frequency at which the beam sees the ground, if its azimuth angle in the
    /// frame of the antenna is `boresight` rad.
    pub fn doppler_centroid(
        &self,
        times: (f64, f64),
        ranges: (f64, f64),
        boresight: f64,
    ) -> Result<DopplerTable, String> {
        self.table(times, ranges, |time, range| {
            let state = self.orbit.state(time).ok()?;
            let axis = self.attitude.azimuth_axis(time)?;
            let mut sine = boresight.sin();
            let mut line_of_sight = Vec3::ZERO;
            // The sine to the azimuth axis depends a little on the elevation.
            for _ in 0..4 {
                let cone = (axis, sine);
                let (p, v) = (state.position, state.velocity);
                line_of_sight = locate(p, v, cone, range, self.side, self.ground)? - p;
                let (_, azimuth) = self.attitude.antenna_angles(time, line_of_sight)?;
                sine += boresight - azimuth;
            }
            Some(2.0 / self.wavelength * line_of_sight.dot(state.velocity) / range)
        })
    }

    /// Elevation angle in the frame of the antenna, rad, of the ground at the Doppler
    /// frequency `doppler`.
    pub fn elevation(
        &self,
        times: (f64, f64),
        ranges: (f64, f64),
        doppler: &DopplerTable,
    ) -> Result<DopplerTable, String> {
        self.table(times, ranges, |time, range| {
            let state = self.orbit.state(time).ok()?;
            let (p, v) = (state.position, state.velocity);
            let sine = doppler.value(time, range) * self.wavelength / (2.0 * v.norm());
            let x = locate(p, v, (v.normalized(), sine), range, self.side, self.ground)?;
            Some(self.attitude.antenna_angles(time, x - p)?.0)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geolocation::{ConstantHeight, locate_zero_doppler, tests::orbit};

    /// Quaternion, scalar first, of the rotation that takes the unit vectors to `axes`.
    fn quaternion([x, y, z]: [Vec3; 3]) -> [f64; 4] {
        // Of the four equivalent formulas, the one with the largest divisor.
        let diagonal = [
            x.x + y.y + z.z,
            x.x - y.y - z.z,
            y.y - x.x - z.z,
            z.z - x.x - y.y,
        ];
        let k = (0..4).max_by(|&a, &b| diagonal[a].total_cmp(&diagonal[b]));
        let s = 2.0 * (1.0 + diagonal[k.unwrap()]).sqrt();
        let (a, b, c) = (y.z - z.y, z.x - x.z, x.y - y.x);
        let (d, e, f) = (y.x + x.y, z.x + x.z, z.y + y.z);
        let q = match k.unwrap() {
            0 => [s * s / 4.0, a, b, c],
            1 => [a, s * s / 4.0, d, e],
            2 => [b, d, s * s / 4.0, f],
            _ => [c, e, f, s * s / 4.0],
        };
        q.map(|v| v / s)
    }

    #[test]
    fn tables_agree_with_the_frame_of_the_antenna() {
        const WAVELENGTH: f64 = 0.24;
        const RANGE: f64 = 965e3;
        let (orbit, ground) = (orbit(), ConstantHeight(20.0));
        // Boresight at the ground at zero Doppler, azimuth axis along the velocity.
        let axes = |t: f64| {
            let state = orbit.state(t).unwrap();
            let x = locate_zero_doppler(&orbit, t, RANGE, LookSide::Left, &ground);
            let z = (x.unwrap().unwrap() - state.position).normalized();
            let y = state.velocity.normalized();
            [y.cross(z), y, z]
        };
        let samples = (-20..=20).map(|i| f64::from(i) * 0.25);
        let samples = samples.map(|t| (t, quaternion(axes(t)))).collect();
        let attitude = Attitude::new(samples).unwrap();
        for (a, b) in attitude.axes(1.0).unwrap().iter().zip(axes(1.0)) {
            assert!(a.distance(b) < 1e-9, "{a:?} {b:?}");
        }
        let geometry = Geometry {
            orbit: &orbit,
            attitude: &attitude,
            side: LookSide::Left,
            ground: &ground,
            wavelength: WAVELENGTH,
        };
        let (times, ranges) = ((-2.0, 2.0), (900e3, 1030e3));
        let boresight = 0.9f64.to_radians();
        let straight = geometry.doppler_centroid(times, ranges, 0.0).unwrap();
        let doppler = geometry.doppler_centroid(times, ranges, boresight).unwrap();
        let elevation = geometry.elevation(times, ranges, &doppler).unwrap();
        for time in [-2.0, 0.0, 1.0] {
            let state = orbit.state(time).unwrap();
            let speed = state.velocity.norm();
            // In the middle, at an elevation of zero, it is as simple as this.
            let simple = 2.0 * speed / WAVELENGTH * boresight.sin();
            let value = doppler.value(time, RANGE);
            assert!((value - simple).abs() < 0.05, "{value} {simple}");
            let middle = elevation.value(time, RANGE);
            // Turned by `b`, the line of sight meets the ground b²/2 cot(27°) lower.
            assert!((middle + 2.4e-4).abs() < 2e-5, "{middle}");
            assert!(elevation.value(time, 900e3) * elevation.value(time, 1030e3) < 0.0);
            for range in [900e3, RANGE, 1030e3] {
                assert!(straight.value(time, range).abs() < 1e-3);
                let hertz = doppler.value(time, range);
                let cone = (
                    state.velocity.normalized(),
                    hertz * WAVELENGTH / 2.0 / speed,
                );
                let (p, v) = (state.position, state.velocity);
                let x = locate(p, v, cone, range, LookSide::Left, &ground).unwrap();
                let (el, az) = attitude.antenna_angles(time, x - p).unwrap();
                assert!((az - boresight).abs() < 1e-6, "{az}");
                assert!((el - elevation.value(time, range)).abs() < 1e-5, "{el}");
            }
        }
        // Outside the attitude data.
        assert!(geometry.doppler_centroid((-2.0, 9.0), ranges, 0.0).is_err());
    }
}
