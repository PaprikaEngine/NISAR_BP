//! Vectors and platform trajectories, all in `f64`.

use std::ops::{Add, Mul, Neg, Sub};

/// Speed of light in vacuum, m/s.
pub const SPEED_OF_LIGHT: f64 = 299_792_458.0;

/// Cartesian 3-vector (metres, unless it is a direction or a velocity).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const ZERO: Self = Self::new(0.0, 0.0, 0.0);

    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    pub fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    pub fn cross(self, o: Self) -> Self {
        Self::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }

    pub fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }

    /// Unit vector in the same direction. The zero vector gives NaN.
    pub fn normalized(self) -> Self {
        self * (1.0 / self.norm())
    }

    pub fn distance(self, o: Self) -> f64 {
        (self - o).norm()
    }

    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }
}

impl Add for Vec3 {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}

impl Sub for Vec3 {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}

impl Mul<f64> for Vec3 {
    type Output = Self;
    fn mul(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s, self.z * s)
    }
}

impl Neg for Vec3 {
    type Output = Self;
    fn neg(self) -> Self {
        self * -1.0
    }
}

/// Antenna phase centre position and time of every pulse.
///
/// This is all the simulator and the back-projector know about the platform, so
/// positions interpolated from real orbit state vectors fit in via [`Self::new`].
#[derive(Debug, Clone, PartialEq)]
pub struct Trajectory {
    times: Vec<f64>,
    positions: Vec<Vec3>,
}

impl Trajectory {
    /// # Panics
    /// If the lengths differ, a value is not finite, or times do not increase.
    pub fn new(times: Vec<f64>, positions: Vec<Vec3>) -> Self {
        assert_eq!(times.len(), positions.len(), "one position per pulse time");
        assert!(times.iter().all(|t| t.is_finite()), "non-finite time");
        assert!(
            positions.iter().all(|p| p.is_finite()),
            "non-finite position"
        );
        assert!(
            times.windows(2).all(|w| w[0] < w[1]),
            "pulse times must increase"
        );
        Self { times, positions }
    }

    /// Constant-velocity flight, at `centre` at time zero (mid-aperture).
    pub fn straight_line(centre: Vec3, velocity: Vec3, prf: f64, n_pulses: usize) -> Self {
        let times = centred_times(prf, n_pulses);
        let positions = times.iter().map(|&t| centre + velocity * t).collect();
        Self::new(times, positions)
    }

    /// Arc of a circular orbit around the origin (the Earth's centre).
    ///
    /// The orbit lies in the x-z plane; at time zero (mid-aperture) the platform
    /// is at `(0, 0, orbit_radius)`, moving towards +x at `speed`.
    pub fn circular_orbit(orbit_radius: f64, speed: f64, prf: f64, n_pulses: usize) -> Self {
        let times = centred_times(prf, n_pulses);
        let positions = times
            .iter()
            .map(|&t| {
                let (sin, cos) = (speed * t / orbit_radius).sin_cos();
                Vec3::new(sin, 0.0, cos) * orbit_radius
            })
            .collect();
        Self::new(times, positions)
    }

    pub fn len(&self) -> usize {
        self.positions.len()
    }

    pub fn is_empty(&self) -> bool {
        self.positions.is_empty()
    }

    /// Pulse times, s.
    pub fn times(&self) -> &[f64] {
        &self.times
    }

    /// Antenna phase centre positions, m.
    pub fn positions(&self) -> &[Vec3] {
        &self.positions
    }

    /// Velocity at pulse `n` by finite differences (central, one-sided at the ends).
    ///
    /// # Panics
    /// If there are fewer than two pulses or `n` is out of bounds.
    pub fn velocity(&self, n: usize) -> Vec3 {
        assert!(self.len() >= 2, "velocity needs at least two pulses");
        let before = n.saturating_sub(1);
        let after = (n + 1).min(self.len() - 1);
        (self.positions[after] - self.positions[before])
            * (1.0 / (self.times[after] - self.times[before]))
    }
}

/// `n` times spaced by `1 / prf`, symmetric about zero.
fn centred_times(prf: f64, n: usize) -> Vec<f64> {
    let middle = (n as f64 - 1.0) / 2.0;
    (0..n).map(|i| (i as f64 - middle) / prf).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cross_product_is_right_handed() {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        assert_eq!(x.cross(y), Vec3::new(0.0, 0.0, 1.0));
    }

    #[test]
    fn straight_line_is_centred_and_uniform() {
        let centre = Vec3::new(1.0, 2.0, 3.0);
        let v = Vec3::new(100.0, 0.0, 0.0);
        let t = Trajectory::straight_line(centre, v, 50.0, 5);
        assert_eq!(t.positions()[2], centre);
        assert!((t.positions()[4].x - 5.0).abs() < 1e-12);
        assert!((t.velocity(0) - v).norm() < 1e-9);
        assert!((t.velocity(2) - v).norm() < 1e-9);
    }

    #[test]
    fn circular_orbit_keeps_radius_and_speed() {
        let (radius, speed, prf) = (7.118e6, 7483.0, 1910.0);
        let t = Trajectory::circular_orbit(radius, speed, prf, 1001);
        assert_eq!(t.positions()[500], Vec3::new(0.0, 0.0, radius));
        for n in [0, 250, 1000] {
            assert!((t.positions()[n].norm() - radius).abs() < 1e-8);
            assert!((t.velocity(n).norm() - speed).abs() < 1e-3);
        }
        assert!(t.velocity(500).x > 0.0);
    }

    #[test]
    #[should_panic(expected = "must increase")]
    fn unordered_times_are_rejected() {
        Trajectory::new(vec![0.0, 0.0], vec![Vec3::ZERO; 2]);
    }
}
