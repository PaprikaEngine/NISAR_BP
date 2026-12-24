//! Between radar coordinates (time, slant range) and points on the ground.
//!
//! An antenna at `p` and a point `x` are related by the range `r = |x - p|` and the
//! sine `s = a · (x - p) / r` of the angle between the line of sight and the plane
//! perpendicular to an axis `a`. With the direction of flight as the axis, `s` is the
//! Doppler frequency `2 |v| s / λ` in other units (as in [`crate::aperture`]), and
//! `s = 0` defines the *zero-Doppler* grid of NISAR's RSLC products. With the long
//! axis of the antenna it describes where a beam points.
//!
//! Heights are above the WGS84 ellipsoid, not above sea level.

use crate::{
    geometry::Vec3,
    orbit::{Ephemeris, Geodetic, Orbit, OrbitError, StateVector, WGS84},
};

/// Side of the track the radar looks to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LookSide {
    Left,
    Right,
}

/// Height of the ground above the WGS84 ellipsoid, m.
pub trait Heights: Sync {
    /// Latitude and longitude in rad.
    fn height(&self, latitude: f64, longitude: f64) -> f64;
}

/// The same height everywhere, m above the ellipsoid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConstantHeight(pub f64);

impl Heights for ConstantHeight {
    fn height(&self, _: f64, _: f64) -> f64 {
        self.0
    }
}

/// Lowest and highest ground on Earth with some margin, m above the ellipsoid.
const LOWEST: f64 = -1000.0;
const HIGHEST: f64 = 9500.0;
/// Accepted distance between a point and the ground, m; that of isce3.
const HEIGHT_TOLERANCE: f64 = 1e-5;

/// The point on the ground at `range` from `position`, at the sine `sine` from the
/// plane perpendicular to `axis` (a unit vector), on the given side of `velocity`.
///
/// `None` if the ground is out of reach. If there are several such points, in
/// layover, this is one of them, as in isce3.
pub fn locate(
    position: Vec3,
    velocity: Vec3,
    (axis, sine): (Vec3, f64),
    range: f64,
    side: LookSide,
    ground: &dyn Heights,
) -> Option<Vec3> {
    let cone = Cone::new(position, velocity, (axis, sine), range, side);
    let look = cone.search(ground)?;
    Some(cone.point(look))
}

/// The points at some range and angle from the axis, by look angle: the angle around the
/// axis, from the direction towards the centre of the Earth.
struct Cone {
    apex: Vec3,
    down: Vec3,
    outward: Vec3,
    radius: f64,
}

impl Cone {
    fn new(
        position: Vec3,
        velocity: Vec3,
        (axis, sine): (Vec3, f64),
        range: f64,
        side: LookSide,
    ) -> Self {
        let down = -position;
        let down = (down - axis * down.dot(axis)).normalized();
        let left = velocity.cross(down);
        let outward = axis.cross(down);
        let same = outward.dot(left) > 0.0;
        let outward = if same == (side == LookSide::Left) {
            outward
        } else {
            -outward
        };
        Self {
            apex: position + axis * (sine * range),
            down,
            outward,
            radius: range * (1.0 - sine * sine).sqrt(),
        }
    }

    fn point(&self, look: f64) -> Vec3 {
        let (sin, cos) = look.sin_cos();
        self.apex + (self.down * cos + self.outward * sin) * self.radius
    }

    /// Look angle of a point on the ground, found from one that should be close: that of
    /// a neighbour. `None` if it is not found within a few steps.
    fn refine(&self, guess: f64, ground: &dyn Heights) -> Option<f64> {
        /// Largest step that still is a refinement, rad: some 10 km.
        const NEAR: f64 = 0.01;
        let mut look = guess;
        let mut last: Option<(f64, f64)> = None;
        for _ in 0..12 {
            let (sin, cos) = look.sin_cos();
            let x = self.apex + (self.down * cos + self.outward * sin) * self.radius;
            let g = WGS84.to_geodetic(x);
            let f = g.height - ground.height(g.latitude, g.longitude);
            if f.abs() < HEIGHT_TOLERANCE {
                return Some(look);
            }
            let slope = match last {
                Some((l, h)) if l != look => (f - h) / (look - l),
                // Of level ground.
                _ => (self.outward * cos - self.down * sin).dot(g.up()) * self.radius,
            };
            last = Some((look, f));
            look -= f / slope;
            if look.is_nan() || (look - guess).abs() > NEAR {
                return None;
            }
        }
        None
    }

    /// Look angle of a point on the ground, wherever it is.
    fn search(&self, ground: &dyn Heights) -> Option<f64> {
        let point = |look: f64| self.point(look);

        // Between nadir and the horizon, height grows with the look angle.
        let above = |x: Vec3, height: f64| WGS84.to_geodetic(x).height - height;
        let look_at_height = |height: f64| {
            let (mut low, mut high) = (0.0, std::f64::consts::FRAC_PI_2);
            if above(point(low), height) > 0.0 || above(point(high), height) < 0.0 {
                return None;
            }
            // Only a bracket for what follows, so a few steps are enough.
            for _ in 0..20 {
                let middle = 0.5 * (low + high);
                if above(point(middle), height) > 0.0 {
                    high = middle;
                } else {
                    low = middle;
                }
            }
            Some((low, high))
        };
        let clearance = |look: f64| {
            let g = WGS84.to_geodetic(point(look));
            g.height - ground.height(g.latitude, g.longitude)
        };
        let mut low = look_at_height(LOWEST)?.0;
        let mut high =
            look_at_height(HIGHEST).map_or(std::f64::consts::FRAC_PI_2, |(_, high)| high);
        // Regula falsi (Illinois), falling back on bisection when it is slow.
        let (mut f_low, mut f_high) = (clearance(low), clearance(high));
        if !(f_low <= 0.0 && f_high >= 0.0) {
            return None;
        }
        let mut kept = 0;
        for i in 0..200 {
            let step = if i % 8 == 7 {
                0.5
            } else {
                f_low / (f_low - f_high)
            };
            let middle = low + (high - low) * step;
            let f = clearance(middle);
            if f.abs() < HEIGHT_TOLERANCE || high - low < 1e-13 {
                return Some(middle);
            }
            if f > 0.0 {
                (high, f_high) = (middle, f);
                if kept == 1 {
                    f_low *= 0.5;
                }
                kept = 1;
            } else {
                (low, f_low) = (middle, f);
                if kept == -1 {
                    f_high *= 0.5;
                }
                kept = -1;
            }
        }
        None
    }
}

/// [`locate_zero_doppler`] for several ranges, in order. Much faster if these are close
/// to each other, as the search for each point starts from the one before. In layover,
/// where several points are at the same range, it may give another one of them.
pub fn locate_zero_doppler_line(
    orbit: &impl Ephemeris,
    time: f64,
    ranges: impl IntoIterator<Item = f64>,
    side: LookSide,
    ground: &dyn Heights,
) -> Result<Vec<Option<Vec3>>, OrbitError> {
    let StateVector {
        position, velocity, ..
    } = orbit.state(time)?;
    let axis = velocity.normalized();
    let mut last = None;
    let points = ranges.into_iter().map(|range| {
        let cone = Cone::new(position, velocity, (axis, 0.0), range, side);
        let near = last.and_then(|look| cone.refine(look, ground));
        last = near.or_else(|| cone.search(ground));
        last.map(|look| cone.point(look))
    });
    Ok(points.collect())
}

/// The point on the ground that is at `range` and at zero Doppler at `time`.
pub fn locate_zero_doppler(
    orbit: &Orbit,
    time: f64,
    range: f64,
    side: LookSide,
    ground: &dyn Heights,
) -> Result<Option<Vec3>, OrbitError> {
    let state = orbit.state(time)?;
    let axis = state.velocity.normalized();
    let cone = (axis, 0.0);
    Ok(locate(
        state.position,
        state.velocity,
        cone,
        range,
        side,
        ground,
    ))
}

/// When the sine of the angle from broadside to `x` is `sine`, positive ahead: the
/// Doppler frequency of `x` is then `2 |v| sine / λ`. Starts looking at `guess`.
///
/// An error if that is outside the orbit or cannot be found.
pub fn time_at_sine(
    orbit: &impl Ephemeris,
    x: Vec3,
    sine: f64,
    guess: f64,
) -> Result<f64, OrbitError> {
    let (start, end) = orbit.span();
    let mut time = guess.clamp(start, end);
    for _ in 0..50 {
        let state = orbit.state(time)?;
        let line_of_sight = x - state.position;
        let range = line_of_sight.norm();
        let speed = state.velocity.norm();
        let error = line_of_sight.dot(state.velocity) / (range * speed) - sine;
        // The rate for a circular orbit at small angles, good to a few percent.
        let rate = -speed / range * (x.norm() / state.position.norm());
        let step = error / rate;
        if step.abs() < 1e-10 {
            return Ok(time - step);
        }
        // May pass the ends of the orbit once, but not stay there.
        let next = time - step;
        let clamped = next.clamp(start, end);
        if clamped == time {
            return Err(OrbitError::OutOfRange {
                time: next,
                start,
                end,
            });
        }
        time = clamped;
    }
    Err(OrbitError::OutOfRange { time, start, end })
}

/// One-way range delay of the dry atmosphere, m, for a line of sight from `x`
/// towards `antenna`.
///
/// This is the model `tsx` with which NISAR's RSLC products are focused: 2.3 m at the
/// zenith at sea level, decreasing with height with a scale of 6 km, over the cosine
/// of the incidence angle (isce3, `cxx/isce3/focus/DryTroposphereModel.icc`).
pub fn dry_troposphere(antenna: Vec3, x: Vec3) -> f64 {
    let ground: Geodetic = WGS84.to_geodetic(x);
    let cosine = (antenna - x).normalized().dot(ground.up());
    2.3 * (-ground.height / 6000.0).exp() / cosine
}

/// Orientation of the antenna over time, as quaternions `[w, x, y, z]` that rotate
/// from antenna axes (z: mechanical boresight, x: increasing elevation, y: increasing
/// azimuth) to ECEF ones.
#[derive(Debug, Clone, PartialEq)]
pub struct Attitude {
    samples: Vec<(f64, [f64; 4])>,
}

impl Attitude {
    /// Samples in order of time. `None` if there are fewer than two or the times do
    /// not increase.
    pub fn new(samples: Vec<(f64, [f64; 4])>) -> Option<Self> {
        let increasing = samples.windows(2).all(|w| w[0].0 < w[1].0);
        (samples.len() >= 2 && increasing).then_some(Self { samples })
    }

    /// Rotation from antenna to ECEF axes at `time`, normalised. `None` outside the
    /// time covered.
    ///
    /// Interpolates linearly between the quaternions. With samples 3 s apart, over
    /// which the antenna turns by 0.2 degrees, that is exact to 1e-8 rad.
    fn rotation(&self, time: f64) -> Option<[f64; 4]> {
        let after = self.samples.partition_point(|s| s.0 < time);
        let after = after.max(1);
        let (a, b) = (self.samples.get(after - 1)?, self.samples.get(after)?);
        let share = (time - a.0) / (b.0 - a.0);
        if !(0.0..=1.0).contains(&share) {
            return None;
        }
        // q and -q are the same rotation.
        let dot: f64 = a.1.iter().zip(&b.1).map(|(a, b)| a * b).sum();
        let sign = if dot < 0.0 { -1.0 } else { 1.0 };
        let q: [f64; 4] = std::array::from_fn(|i| a.1[i] * (1.0 - share) + sign * b.1[i] * share);
        let norm = q.iter().map(|v| v * v).sum::<f64>().sqrt();
        Some(q.map(|v| v / norm))
    }

    /// Unit vector of the azimuth axis (y) of the antenna, along the track or
    /// nearly so. `None` outside the time covered.
    pub fn azimuth_axis(&self, time: f64) -> Option<Vec3> {
        Some(self.axes(time)?[1])
    }

    /// Unit vectors of the axes x, y and z of the antenna. `None` outside the time
    /// covered.
    pub fn axes(&self, time: f64) -> Option<[Vec3; 3]> {
        let [w, x, y, z] = self.rotation(time)?;
        Some([
            Vec3::new(
                1.0 - 2.0 * (y * y + z * z),
                2.0 * (x * y + w * z),
                2.0 * (x * z - w * y),
            ),
            Vec3::new(
                2.0 * (x * y - w * z),
                1.0 - 2.0 * (x * x + z * z),
                2.0 * (y * z + w * x),
            ),
            Vec3::new(
                2.0 * (x * z + w * y),
                2.0 * (y * z - w * x),
                1.0 - 2.0 * (x * x + y * y),
            ),
        ])
    }

    /// Angles in elevation and azimuth, rad, at which the antenna sees the direction
    /// `towards`. `None` outside the time covered.
    ///
    /// These are the angles of NISAR's antenna patterns (`EL-AND-AZ` in isce3's
    /// `cxx/isce3/antenna/Frame.icc`): the angle from the boresight, split in proportion
    /// to the components along the two axes.
    pub fn antenna_angles(&self, time: f64, towards: Vec3) -> Option<(f64, f64)> {
        let u = towards.normalized();
        let [x, y, z] = self.axes(time)?.map(|axis| axis.dot(u));
        let across = x.hypot(y);
        if across == 0.0 {
            return Some((0.0, 0.0));
        }
        let angle = across.atan2(z) / across;
        Some((angle * x, angle * y))
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::orbit::StateVector;

    /// Inclined circular orbit seen from the rotating Earth.
    pub(crate) fn orbit() -> Orbit {
        let state = |t: f64| {
            let (radius, rate, inclination) = (7.118e6, 1.0512e-3, 98.4f64.to_radians());
            let (sin_u, cos_u) = (rate * t + 0.7).sin_cos();
            let (sin_i, cos_i) = inclination.sin_cos();
            let p = Vec3::new(cos_u, sin_u * cos_i, sin_u * sin_i) * radius;
            let v = Vec3::new(-sin_u, cos_u * cos_i, cos_u * sin_i) * (radius * rate);
            let spin = 7.292_115e-5;
            let (sin, cos) = (spin * t).sin_cos();
            let rotate = |v: Vec3| Vec3::new(cos * v.x + sin * v.y, cos * v.y - sin * v.x, v.z);
            let position = rotate(p);
            StateVector {
                time: t,
                position,
                velocity: rotate(v) - Vec3::new(0.0, 0.0, spin).cross(position),
            }
        };
        Orbit::new((-6..=6).map(|i| state(10.0 * f64::from(i))).collect()).unwrap()
    }

    /// Hills some hundred metres high and kilometres wide.
    struct Hills;

    impl Heights for Hills {
        fn height(&self, latitude: f64, longitude: f64) -> f64 {
            200.0 + 150.0 * (latitude * 4000.0).sin() * (longitude * 4000.0).cos()
        }
    }

    #[test]
    fn points_have_the_requested_coordinates() {
        let orbit = orbit();
        for side in [LookSide::Left, LookSide::Right] {
            for (time, range) in [(-3.0, 900e3), (0.0, 960e3), (2.0, 1040e3)] {
                for ground in [&ConstantHeight(31.0) as &dyn Heights, &Hills] {
                    let state = orbit.state(time).unwrap();
                    let axis = state.velocity.normalized();
                    for sine in [0.0, 0.0154, -0.03] {
                        let (p, v) = (state.position, state.velocity);
                        let x = locate(p, v, (axis, sine), range, side, ground).unwrap();
                        let g = WGS84.to_geodetic(x);
                        let height = ground.height(g.latitude, g.longitude);
                        assert!((g.height - height).abs() < 2e-5);
                        assert!((x.distance(p) - range).abs() < 1e-6);
                        let left = v.cross(-p).dot(x - p) > 0.0;
                        assert_eq!(left, side == LookSide::Left);
                        let back = time_at_sine(&orbit, x, sine, time + 7.0).unwrap();
                        assert!((back - time).abs() < 1e-9, "{back} {time}");
                    }
                    let x = locate_zero_doppler(&orbit, time, range, side, ground);
                    let x = x.unwrap().unwrap();
                    assert!((x - state.position).dot(axis).abs() < 1e-6);
                }
            }
        }
    }

    #[test]
    fn lines_are_located_as_single_points_are() {
        let orbit = orbit();
        for ground in [&ConstantHeight(31.0) as &dyn Heights, &Hills] {
            // 500 km is out of reach; then a jump from near to far range.
            let ranges = || {
                let near = (0..300).map(|i| 900e3 + 6.0 * f64::from(i));
                [500e3].into_iter().chain(near).chain([1040e3, 1040.1e3])
            };
            let line = locate_zero_doppler_line(&orbit, 1.0, ranges(), LookSide::Left, ground);
            let line = line.unwrap();
            assert_eq!(line.len(), 303);
            for (found, range) in line.into_iter().zip(ranges()) {
                let alone = locate_zero_doppler(&orbit, 1.0, range, LookSide::Left, ground);
                match (found, alone.unwrap()) {
                    (None, None) => assert_eq!(range, 500e3),
                    // The slopes are gentle enough for there to be no layover.
                    (Some(a), Some(b)) => assert!(a.distance(b) < 1e-4),
                    other => panic!("{other:?}"),
                }
            }
        }
    }

    #[test]
    fn what_cannot_be_reached_is_reported() {
        let orbit = orbit();
        let near = locate_zero_doppler(&orbit, 0.0, 500e3, LookSide::Left, &ConstantHeight(0.0));
        assert_eq!(near, Ok(None));
        let x = locate_zero_doppler(&orbit, 55.0, 900e3, LookSide::Left, &ConstantHeight(0.0));
        let x = x.unwrap().unwrap();
        // Seen from this angle some 14 s later, after the end of the orbit.
        assert!(time_at_sine(&orbit, x, -0.1, 0.0).is_err());
        assert!(time_at_sine(&orbit, x, 0.0, 0.0).is_ok());
    }

    #[test]
    fn troposphere_at_zenith_and_aslant() {
        let ground = Geodetic::from_degrees(30.0, 131.0, 0.0);
        let x = WGS84.to_ecef(ground);
        let zenith = dry_troposphere(x + ground.up() * 700e3, x);
        assert!((zenith - 2.3).abs() < 1e-9);
        let high = WGS84.to_ecef(Geodetic::from_degrees(30.0, 131.0, 6000.0));
        let above = dry_troposphere(high + ground.up() * 700e3, high);
        assert!((above - 2.3 / std::f64::consts::E).abs() < 1e-6);
        let across = ground.up().cross(Vec3::new(0.0, 0.0, 1.0)).normalized();
        let slant = dry_troposphere(x + (ground.up() + across) * 1e5, x);
        assert!((slant - 2.3 * 2f64.sqrt()).abs() < 1e-9);
    }

    #[test]
    fn attitude_axes_follow_the_quaternions() {
        // A turn by `a` around x takes y to (0, cos a, sin a).
        let turn = |a: f64| [(0.5 * a).cos(), (0.5 * a).sin(), 0.0, 0.0];
        let flipped = turn(0.004).map(|v| -v);
        let attitude = Attitude::new(vec![(0.0, turn(0.0)), (3.0, flipped)]).unwrap();
        let axis = attitude.azimuth_axis(1.5).unwrap();
        assert!(axis.distance(Vec3::new(0.0, 0.002f64.cos(), 0.002f64.sin())) < 1e-9);
        let axes = attitude.axes(1.5).unwrap();
        assert!(axes[0].cross(axes[1]).distance(axes[2]) < 1e-12);
        // Boresight and azimuth axis are turned in the plane they span.
        let towards = Vec3::new(0.0, (-0.002f64).sin(), 0.002f64.cos());
        let (el, az) = attitude.antenna_angles(1.5, towards * 9e5).unwrap();
        assert!(el.abs() < 1e-9 && az.abs() < 1e-9);
        let (el, az) = attitude.antenna_angles(1.5, axes[0] + axes[2]).unwrap();
        assert!((el - std::f64::consts::FRAC_PI_4).abs() < 1e-9 && az.abs() < 1e-9);
        let (el, az) = attitude.antenna_angles(1.5, axes[2] + axes[1]).unwrap();
        assert!(el.abs() < 1e-9 && (az - std::f64::consts::FRAC_PI_4).abs() < 1e-9);
        assert_eq!(attitude.azimuth_axis(3.1), None);
        assert_eq!(attitude.azimuth_axis(-0.1), None);
        assert_eq!(Attitude::new(vec![(0.0, turn(0.0))]), None);
    }
}
