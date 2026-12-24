//! Orbit state vectors, their interpolation, and the WGS84 ellipsoid.
//!
//! Everything is Earth-centred, Earth-fixed (ECEF): positions *and* velocities
//! refer to the rotating frame, as in the NISAR products, so that points fixed to
//! the ground stay put and the rotation of the Earth needs no further treatment.

use std::fmt;

use rayon::prelude::*;

use crate::geometry::{Trajectory, Vec3};

/// Platform state at one time.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StateVector {
    /// Seconds since an epoch common to the orbit and the pulse times.
    pub time: f64,
    /// ECEF position, m.
    pub position: Vec3,
    /// Rate of change of `position` in the ECEF frame, m/s.
    pub velocity: Vec3,
}

/// Why an orbit could not be built or evaluated.
#[derive(Debug, Clone, PartialEq)]
pub enum OrbitError {
    /// Fewer than two state vectors.
    TooFew(usize),
    /// State vector `0` is not finite.
    NotFinite(usize),
    /// The time of this state vector or pulse does not exceed the previous one.
    NotIncreasing(usize),
    /// The time lies outside the orbit, which is not extrapolated.
    OutOfRange { time: f64, start: f64, end: f64 },
}

impl fmt::Display for OrbitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFew(n) => write!(f, "an orbit needs two state vectors, there are {n}"),
            Self::NotFinite(i) => write!(f, "state vector {i} is not finite"),
            Self::NotIncreasing(i) => {
                write!(f, "time {i} is not later than the one before it")
            }
            Self::OutOfRange { time, start, end } => {
                write!(
                    f,
                    "time {time} s is outside the orbit, {start} s to {end} s"
                )
            }
        }
    }
}

impl std::error::Error for OrbitError {}

/// Number of state vectors an interpolated state depends on.
const NODES: usize = 4;

/// Orbit given by state vectors.
///
/// States between them come from the polynomial that matches the positions and
/// velocities of the four nearest state vectors (Hermite interpolation, degree
/// 7), the method of isce3. With fewer than four, all are used.
#[derive(Debug, Clone, PartialEq)]
pub struct Orbit {
    vectors: Vec<StateVector>,
}

/// Position and velocity over time.
pub trait Ephemeris: Sync {
    /// Interval covered, s.
    fn span(&self) -> (f64, f64);
    fn state(&self, time: f64) -> Result<StateVector, OrbitError>;
}

impl Ephemeris for Orbit {
    fn span(&self) -> (f64, f64) {
        (self.start(), self.end())
    }

    fn state(&self, time: f64) -> Result<StateVector, OrbitError> {
        Self::state(self, time)
    }
}

/// Spacing of the states in a [`DenseOrbit`], s.
const DENSE_STEP: f64 = 1e-3;

/// States every millisecond, for quick lookups: linear interpolation between them is
/// 1e-6 m off, by an acceleration of 8 m/s². This is for finding times and pulses, not
/// for phases.
#[derive(Debug, Clone)]
pub struct DenseOrbit<'a> {
    orbit: &'a Orbit,
    start: f64,
    states: Vec<StateVector>,
}

impl<'a> DenseOrbit<'a> {
    /// Tabulates the part of `orbit` between two times. Outside it, states are still
    /// found, but slowly.
    pub fn new(orbit: &'a Orbit, from: f64, to: f64) -> Result<Self, OrbitError> {
        let (from, to) = (from.max(orbit.start()), to.min(orbit.end()));
        let steps = ((to - from) / DENSE_STEP).max(0.0) as usize;
        Ok(Self {
            orbit,
            start: from,
            states: (0..=steps)
                .into_par_iter()
                .map(|i| orbit.state((from + i as f64 * DENSE_STEP).min(orbit.end())))
                .collect::<Result<_, _>>()?,
        })
    }
}

impl Ephemeris for DenseOrbit<'_> {
    fn span(&self) -> (f64, f64) {
        self.orbit.span()
    }

    fn state(&self, time: f64) -> Result<StateVector, OrbitError> {
        let index = (time - self.start) / DENSE_STEP;
        if index >= 0.0
            && let Some([a, b]) = self.states.get(index as usize..index as usize + 2)
        {
            let share = index - index.floor();
            return Ok(StateVector {
                time,
                position: a.position + (b.position - a.position) * share,
                velocity: a.velocity + (b.velocity - a.velocity) * share,
            });
        }
        self.orbit.state(time)
    }
}

impl Orbit {
    /// The state vectors must be in order of time.
    pub fn new(vectors: Vec<StateVector>) -> Result<Self, OrbitError> {
        if vectors.len() < 2 {
            return Err(OrbitError::TooFew(vectors.len()));
        }
        if let Some(i) = vectors
            .iter()
            .position(|v| !(v.time.is_finite() && v.position.is_finite() && v.velocity.is_finite()))
        {
            return Err(OrbitError::NotFinite(i));
        }
        if let Some(i) = vectors.windows(2).position(|w| w[0].time >= w[1].time) {
            return Err(OrbitError::NotIncreasing(i + 1));
        }
        Ok(Self { vectors })
    }

    pub fn state_vectors(&self) -> &[StateVector] {
        &self.vectors
    }

    /// Time of the first state vector, s.
    pub fn start(&self) -> f64 {
        self.vectors[0].time
    }

    /// Time of the last state vector, s.
    pub fn end(&self) -> f64 {
        self.vectors[self.vectors.len() - 1].time
    }

    /// Interpolated state at `time`.
    pub fn state(&self, time: f64) -> Result<StateVector, OrbitError> {
        let (start, end) = (self.start(), self.end());
        if !(start..=end).contains(&time) {
            return Err(OrbitError::OutOfRange { time, start, end });
        }
        let n = self.vectors.len();
        let nodes = NODES.min(n);
        let after = self.vectors.partition_point(|v| v.time <= time);
        let first = after.saturating_sub(nodes / 2).min(n - nodes);
        let nodes = &self.vectors[first..first + nodes];

        // With the Lagrange polynomials l_i of the nodes, the interpolant is
        // Σ l_i² [(1 - 2 l_i'(t_i) (t - t_i)) p_i + (t - t_i) v_i].
        // Positions are taken relative to one node to limit rounding.
        let origin = nodes[0].position;
        let (mut position, mut velocity) = (Vec3::ZERO, Vec3::ZERO);
        for (i, node) in nodes.iter().enumerate() {
            let others = || {
                let others = nodes.iter().enumerate().filter(move |&(j, _)| j != i);
                others.map(|(_, o)| o.time)
            };
            let l: f64 = others().map(|t| (time - t) / (node.time - t)).product();
            // Slopes of l_i at `time` and at its own node.
            let slope: f64 = others()
                .map(|skip| {
                    others()
                        .filter(|&t| t != skip)
                        .map(|t| (time - t) / (node.time - t))
                        .product::<f64>()
                        / (node.time - skip)
                })
                .sum();
            let own_slope: f64 = others().map(|t| 1.0 / (node.time - t)).sum();
            let dt = time - node.time;
            let p = node.position - origin;
            let (a, b) = (1.0 - 2.0 * own_slope * dt, dt);
            position = position + (p * a + node.velocity * b) * (l * l);
            velocity = velocity
                + (p * a + node.velocity * b) * (2.0 * l * slope)
                + (p * (-2.0 * own_slope) + node.velocity) * (l * l);
        }
        Ok(StateVector {
            time,
            position: origin + position,
            velocity,
        })
    }

    /// Positions at the given pulse times, which must increase.
    ///
    /// The orbit is evaluated at exactly these times. For the back-projector,
    /// which assumes stop-and-go, pass the transmit times plus half the two-way
    /// delay of the scene centre to remove most of the bistatic effect.
    pub fn trajectory(&self, times: &[f64]) -> Result<Trajectory, OrbitError> {
        let positions = times
            .iter()
            .map(|&t| Ok(self.state(t)?.position))
            .collect::<Result<Vec<_>, OrbitError>>()?;
        if let Some(i) = times.windows(2).position(|w| w[0] >= w[1]) {
            return Err(OrbitError::NotIncreasing(i + 1));
        }
        Ok(Trajectory::new(times.to_vec(), positions))
    }
}

/// Oblate ellipsoid of revolution about the z axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipsoid {
    /// Equatorial radius, m.
    pub semi_major: f64,
    pub flattening: f64,
}

/// The ellipsoid of the World Geodetic System 1984.
pub const WGS84: Ellipsoid = Ellipsoid {
    semi_major: 6_378_137.0,
    flattening: 1.0 / 298.257_223_563,
};

/// Geodetic coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Geodetic {
    /// Rad, positive north.
    pub latitude: f64,
    /// Rad, positive east, in `[-π, π]`.
    pub longitude: f64,
    /// Height above the ellipsoid, m. (Not above sea level.)
    pub height: f64,
}

impl Geodetic {
    /// From degrees and metres.
    pub fn from_degrees(latitude: f64, longitude: f64, height: f64) -> Self {
        Self {
            latitude: latitude.to_radians(),
            longitude: longitude.to_radians(),
            height,
        }
    }

    /// Unit vector pointing up, normal to the ellipsoid.
    pub fn up(&self) -> Vec3 {
        let (sin_lat, cos_lat) = self.latitude.sin_cos();
        let (sin_lon, cos_lon) = self.longitude.sin_cos();
        Vec3::new(cos_lat * cos_lon, cos_lat * sin_lon, sin_lat)
    }
}

impl Ellipsoid {
    /// First eccentricity squared.
    pub fn e2(&self) -> f64 {
        self.flattening * (2.0 - self.flattening)
    }

    pub fn to_ecef(&self, g: Geodetic) -> Vec3 {
        let sin_lat = g.latitude.sin();
        let normal = self.semi_major / (1.0 - self.e2() * sin_lat * sin_lat).sqrt();
        let up = g.up();
        Vec3::new(
            (normal + g.height) * up.x,
            (normal + g.height) * up.y,
            (normal * (1.0 - self.e2()) + g.height) * up.z,
        )
    }

    /// Inverse of [`Self::to_ecef`], for points further than some 50 km from the
    /// Earth's centre, inside which geodetic latitude is not unique.
    pub fn to_geodetic(&self, p: Vec3) -> Geodetic {
        let (a, e2) = (self.semi_major, self.e2());
        let b = a * (1.0 - self.flattening);
        let axis_distance = p.x.hypot(p.y);
        // Bowring's formula, iterated on the parametric latitude.
        // Angles are kept as (sine, cosine), which takes no trigonometry.
        let normalised = |y: f64, x: f64| {
            let length = (y * y + x * x).sqrt();
            (y / length, x / length)
        };
        let mut parametric = normalised(p.z * a, axis_distance * b);
        let (mut sin, mut cos) = (0.0, 1.0);
        for _ in 0..5 {
            let (s, c) = parametric;
            (sin, cos) = normalised(
                p.z + e2 / (1.0 - e2) * b * (s * s * s),
                axis_distance - e2 * a * (c * c * c),
            );
            parametric = normalised((1.0 - self.flattening) * sin, cos);
        }
        Geodetic {
            latitude: sin.atan2(cos),
            longitude: p.y.atan2(p.x),
            // Well conditioned at all latitudes, the poles included.
            height: axis_distance * cos + p.z * sin - a * (1.0 - e2 * sin * sin).sqrt(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EARTH_RATE: f64 = 7.292_115e-5;

    /// Inclined circular orbit seen from the rotating Earth.
    fn circular(t: f64) -> StateVector {
        let (radius, rate, inclination) = (7.118e6, 1.0512e-3, 98.4f64.to_radians());
        let (sin_u, cos_u) = (rate * t + 0.7).sin_cos();
        let (sin_i, cos_i) = inclination.sin_cos();
        let inertial = Vec3::new(cos_u, sin_u * cos_i, sin_u * sin_i) * radius;
        let speed = Vec3::new(-sin_u, cos_u * cos_i, cos_u * sin_i) * (radius * rate);
        let (sin, cos) = (EARTH_RATE * t).sin_cos();
        let rotate = |v: Vec3| Vec3::new(cos * v.x + sin * v.y, cos * v.y - sin * v.x, v.z);
        let position = rotate(inertial);
        StateVector {
            time: t,
            position,
            velocity: rotate(speed) - Vec3::new(0.0, 0.0, EARTH_RATE).cross(position),
        }
    }

    /// Largest position (m) and velocity (m/s) errors for a state vector spacing.
    fn errors(spacing: f64) -> (f64, f64) {
        let orbit = Orbit::new((0..=20).map(|i| circular(f64::from(i) * spacing)).collect());
        let orbit = orbit.unwrap();
        (0..=5000)
            .map(|i| {
                let t = orbit.end() * f64::from(i) / 5000.0;
                let (s, truth) = (orbit.state(t).unwrap(), circular(t));
                (
                    s.position.distance(truth.position),
                    s.velocity.distance(truth.velocity),
                )
            })
            .fold((0.0, 0.0), |a, b| (a.0.max(b.0), a.1.max(b.1)))
    }

    #[test]
    fn rotating_circular_orbit_is_interpolated_to_rounding() {
        for spacing in [1.0, 10.0, 60.0] {
            let (position, velocity) = errors(spacing);
            println!("{spacing} s: {position:.1e} m, {velocity:.1e} m/s");
            // Including the end intervals, where the nodes are one-sided.
            assert!(position < if spacing > 10.0 { 1e-4 } else { 2e-8 });
            assert!(velocity < if spacing > 10.0 { 1e-5 } else { 2e-7 });
        }
    }

    #[test]
    fn state_vectors_are_reproduced_and_few_are_enough() {
        let vectors: Vec<_> = (0..3).map(|i| circular(f64::from(i) * 10.0)).collect();
        let orbit = Orbit::new(vectors.clone()).unwrap();
        for v in &vectors {
            let s = orbit.state(v.time).unwrap();
            assert!(s.position.distance(v.position) < 1e-8);
            assert!(s.velocity.distance(v.velocity) < 1e-8);
        }
        let two = Orbit::new(vectors[..2].to_vec()).unwrap();
        let error = two.state(5.0).unwrap().position;
        assert!(error.distance(circular(5.0).position) < 1e-3);
    }

    #[test]
    fn bad_orbits_and_times_are_errors() {
        let (a, b) = (circular(0.0), circular(10.0));
        assert_eq!(Orbit::new(vec![a]), Err(OrbitError::TooFew(1)));
        assert_eq!(Orbit::new(vec![b, a]), Err(OrbitError::NotIncreasing(1)));
        let nan = StateVector {
            position: Vec3::new(f64::NAN, 0.0, 0.0),
            ..b
        };
        assert_eq!(Orbit::new(vec![a, nan]), Err(OrbitError::NotFinite(1)));
        let orbit = Orbit::new(vec![a, b]).unwrap();
        for t in [-1e-6, 10.1, f64::NAN] {
            assert!(matches!(orbit.state(t), Err(OrbitError::OutOfRange { .. })));
        }
        assert_eq!(
            orbit.trajectory(&[1.0, 1.0]),
            Err(OrbitError::NotIncreasing(1))
        );
        assert_eq!(orbit.trajectory(&[1.0, 2.0]).unwrap().len(), 2);
    }

    #[test]
    fn dense_orbits_are_the_same_but_for_rounding() {
        let orbit = Orbit::new((-3..=3).map(|i| circular(10.0 * f64::from(i))).collect()).unwrap();
        let dense = DenseOrbit::new(&orbit, -1.0, 2.0).unwrap();
        assert_eq!(dense.span(), (-30.0, 30.0));
        for i in 0..2000 {
            // Also outside the table.
            let t = -2.0 + 2.5e-3 * f64::from(i) + 1.234e-4;
            let (a, b) = (dense.state(t).unwrap(), orbit.state(t).unwrap());
            assert!(a.position.distance(b.position) < 2e-6);
            assert!(a.velocity.distance(b.velocity) < 1e-6);
        }
        assert!(dense.state(31.0).is_err());
    }

    #[test]
    fn ellipsoid_axes() {
        let b = 6_356_752.314_245;
        let equator = WGS84.to_ecef(Geodetic::from_degrees(0.0, 90.0, 10.0));
        assert!(equator.distance(Vec3::new(0.0, 6_378_147.0, 0.0)) < 1e-6);
        let pole = WGS84.to_ecef(Geodetic::from_degrees(-90.0, 0.0, 10.0));
        assert!(pole.distance(Vec3::new(0.0, 0.0, -b - 10.0)) < 1e-6);
    }

    #[test]
    fn geodetic_round_trip() {
        for lat in (-90..=90).step_by(5) {
            for height in [-10_000.0, 0.0, 8848.0, 747e3] {
                for lon in [-179.0, -30.0, 0.0, 121.0] {
                    let g = Geodetic::from_degrees(f64::from(lat), lon, height);
                    let p = WGS84.to_ecef(g);
                    let back = WGS84.to_geodetic(p);
                    assert!(WGS84.to_ecef(back).distance(p) < 1e-8, "{g:?} {back:?}");
                    assert!((back.height - height).abs() < 1e-8);
                    assert!((back.latitude - g.latitude).abs() < 1e-14);
                }
            }
        }
    }
}
