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

/// How echo delays follow from the geometry, in the simulators and in the
/// back-projectors.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Timing {
    /// The platform stands still at its pulse position from transmission to
    /// reception: delay `2 |p(t) - x| / c`.
    #[default]
    StopAndGo,
    /// The platform moves on by some 45 m while the pulse travels. The delay `τ`
    /// solves `c τ = |p(t) - x| + |p(t + τ) - x|`, where `t` is the pulse time.
    ///
    /// The simulators solve this in an inertial frame, see
    /// [`Trajectory::two_way_range`], the back-projectors in the frame of the
    /// trajectory, see [`crate::aperture`].
    LightTime,
}

/// Antenna phase centre position and time of every pulse, and the path between.
///
/// Positions interpolated from real orbit state vectors fit in via
/// [`Self::from_path`] or [`Self::new`].
///
/// Count times from an epoch near the acquisition. An `f64` holds seconds of a day
/// to 1e-11 s, or 1e-7 m of flight, but seconds since 1980 only to 2e-7 s, 2 mm.
#[derive(Debug, Clone, PartialEq)]
pub struct Trajectory {
    times: Vec<f64>,
    positions: Vec<Vec3>,
    motion: Motion,
    frame_rotation: Vec3,
}

/// Position as a function of time.
#[derive(Debug, Clone, PartialEq)]
enum Motion {
    Line {
        centre: Vec3,
        velocity: Vec3,
    },
    /// Circular inertial orbit around the origin, seen from a frame that rotates
    /// at `spin` (rad/s) and coincides with the inertial one at time zero.
    Circle {
        radius: f64,
        /// Unit vectors to the position and along the velocity at time zero.
        start: Vec3,
        heading: Vec3,
        /// Angular rate, rad/s.
        rate: f64,
        spin: Vec3,
    },
    /// Cubic interpolation between these.
    Nodes {
        times: Vec<f64>,
        positions: Vec<Vec3>,
    },
}

/// Spacing of interpolation nodes to aim for, s.
const NODE_SPACING: f64 = 0.01;

impl Motion {
    fn at(&self, t: f64) -> Vec3 {
        match self {
            Self::Line { centre, velocity } => *centre + *velocity * t,
            Self::Circle {
                radius,
                start,
                heading,
                rate,
                spin,
            } => {
                let (sin, cos) = (rate * t).sin_cos();
                rotate((*heading * sin + *start * cos) * *radius, *spin * -t)
            }
            Self::Nodes { times, positions } => {
                let n = times.len();
                let points = n.min(4);
                let after = times.partition_point(|&node| node < t);
                let first = after.saturating_sub(points / 2).min(n - points);
                let times = &times[first..][..points];
                // Relative to one of the nodes, to keep rounding errors small.
                let base = positions[first + points / 2];
                let mut sum = Vec3::ZERO;
                for (i, &position) in positions[first..][..points].iter().enumerate() {
                    let weight: f64 = (0..points)
                        .filter(|&j| j != i)
                        .map(|j| (t - times[j]) / (times[i] - times[j]))
                        .product();
                    sum = sum + (position - base) * weight;
                }
                base + sum
            }
        }
    }
}

/// Rotates `v` by the angle `|r|` around the axis `r` (Rodrigues).
fn rotate(v: Vec3, r: Vec3) -> Vec3 {
    let angle = r.norm();
    if angle == 0.0 {
        return v;
    }
    let axis = r * (1.0 / angle);
    // 1 - cos(angle), without cancellation for small angles.
    let versine = 2.0 * (0.5 * angle).sin().powi(2);
    let across = axis.cross(v);
    v + across * angle.sin() + axis.cross(across) * versine
}

impl Trajectory {
    /// Between and beyond the pulses, [`Self::position_at`] interpolates by cubic
    /// polynomials through every `k`-th pulse, `k` such that these nodes are about
    /// `h` = 10 ms apart. With `p⁗` the fourth time derivative of the position, the
    /// error is at most `0.024 h⁴ |p⁗|`, but `0.12 h⁴ |p⁗|` in the first and last
    /// 15 ms and `0.7 h⁴ |p⁗|` up to 6 ms after the last pulse, where its echo is
    /// received. An orbit has `|p⁗|` near 1e-5 m/s⁴, so this is far below the
    /// rounding error of some 5e-9 m. Motion faster than the nodes can follow is
    /// lost. With fewer than some 60 pulses the nodes are closer together, and
    /// extrapolation amplifies errors of the positions.
    ///
    /// # Panics
    /// If the lengths differ, a value is not finite, or times do not increase.
    pub fn new(times: Vec<f64>, positions: Vec<Vec3>) -> Self {
        assert_eq!(times.len(), positions.len(), "one position per pulse time");
        let n = times.len();
        let stride = if n < 2 {
            1
        } else {
            let interval = (times[n - 1] - times[0]) / (n - 1) as f64;
            ((NODE_SPACING / interval).round() as usize).clamp(1, ((n - 1) / 3).max(1))
        };
        let mut nodes: Vec<usize> = (0..n).step_by(stride).collect();
        if let Some(last) = nodes.last_mut() {
            // The last pulse is a node, but not one squeezed in after another.
            if n - 1 - *last > stride / 2 {
                nodes.push(n - 1);
            } else {
                *last = n - 1;
            }
        }
        let motion = Motion::Nodes {
            times: nodes.iter().map(|&i| times[i]).collect(),
            positions: nodes.iter().map(|&i| positions[i]).collect(),
        };
        Self::checked(times, positions, motion)
    }

    /// Pulses at `times` along `path`, a function giving the position at any time.
    ///
    /// The path is sampled every 10 ms, from 30 ms before the first pulse to 50 ms
    /// after the last, and interpolated from there as described at [`Self::new`],
    /// so receive times are never extrapolated.
    ///
    /// # Panics
    /// If a value is not finite, or times do not increase.
    pub fn from_path(times: Vec<f64>, path: impl Fn(f64) -> Vec3) -> Self {
        let positions = times.iter().map(|&t| path(t)).collect();
        let nodes: Vec<f64> = match (times.first(), times.last()) {
            (Some(first), Some(last)) => {
                let n = ((last - first) / NODE_SPACING).ceil() as i64 + 5;
                (-3..=n).map(|i| first + i as f64 * NODE_SPACING).collect()
            }
            _ => Vec::new(),
        };
        let motion = Motion::Nodes {
            positions: nodes.iter().map(|&t| path(t)).collect(),
            times: nodes,
        };
        Self::checked(times, positions, motion)
    }

    fn checked(times: Vec<f64>, positions: Vec<Vec3>, motion: Motion) -> Self {
        assert!(times.iter().all(|t| t.is_finite()), "non-finite time");
        assert!(
            positions.iter().all(|p| p.is_finite()),
            "non-finite position"
        );
        assert!(
            times.windows(2).all(|w| w[0] < w[1]),
            "pulse times must increase"
        );
        Self {
            times,
            positions,
            motion,
            frame_rotation: Vec3::ZERO,
        }
    }

    fn from_motion(times: Vec<f64>, motion: Motion) -> Self {
        let positions = times.iter().map(|&t| motion.at(t)).collect();
        Self::checked(times, positions, motion)
    }

    /// Declares that the frame of the positions rotates around the origin at
    /// `rotation` (rad/s), as an Earth-fixed frame does. Only the simulators, with
    /// [`Timing::LightTime`], make use of it.
    pub fn with_frame_rotation(self, rotation: Vec3) -> Self {
        Self {
            frame_rotation: rotation,
            ..self
        }
    }

    /// Constant-velocity flight, at `centre` at time zero (mid-aperture).
    pub fn straight_line(centre: Vec3, velocity: Vec3, prf: f64, n_pulses: usize) -> Self {
        Self::from_motion(
            centred_times(prf, n_pulses),
            Motion::Line { centre, velocity },
        )
    }

    /// Arc of a circular orbit around the origin (the Earth's centre).
    ///
    /// The orbit lies in the x-z plane; at time zero (mid-aperture) the platform
    /// is at `(0, 0, orbit_radius)`, moving towards +x at `speed`.
    pub fn circular_orbit(orbit_radius: f64, speed: f64, prf: f64, n_pulses: usize) -> Self {
        let motion = Motion::Circle {
            radius: orbit_radius,
            start: Vec3::new(0.0, 0.0, 1.0),
            heading: Vec3::new(1.0, 0.0, 0.0),
            rate: speed / orbit_radius,
            spin: Vec3::ZERO,
        };
        Self::from_motion(centred_times(prf, n_pulses), motion)
    }

    /// Arc of a circular orbit around the origin, in a frame that rotates around it
    /// at `spin` (rad/s) relative to the inertial frame of the orbit.
    ///
    /// The two frames coincide at time zero (mid-aperture), when the platform is in
    /// the direction `start` and moves, in the inertial frame, along `heading` at
    /// `speed`.
    ///
    /// # Panics
    /// If `start` and `heading` are not orthogonal.
    pub fn rotating_frame_orbit(
        start: Vec3,
        heading: Vec3,
        (orbit_radius, speed): (f64, f64),
        spin: Vec3,
        prf: f64,
        n_pulses: usize,
    ) -> Self {
        let (start, heading) = (start.normalized(), heading.normalized());
        assert!(start.dot(heading).abs() < 1e-12, "not a circular orbit");
        let motion = Motion::Circle {
            radius: orbit_radius,
            start,
            heading,
            rate: speed / orbit_radius,
            spin,
        };
        Self::from_motion(centred_times(prf, n_pulses), motion).with_frame_rotation(spin)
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

    /// Rotation of the frame of the positions, rad/s.
    pub fn frame_rotation(&self) -> Vec3 {
        self.frame_rotation
    }

    /// Position at any time `t`: exact for the analytic trajectories, else
    /// interpolated, see [`Self::new`].
    ///
    /// # Panics
    /// If the trajectory was made from no pulses.
    pub fn position_at(&self, t: f64) -> Vec3 {
        self.motion.at(t)
    }

    /// Half the distance travelled by pulse `n` on its way to `target` and back,
    /// that is `c τ / 2` for an echo delay `τ`. The target rests in the frame of
    /// the trajectory.
    ///
    /// For [`Timing::LightTime`] both legs are solved for in the inertial frame that
    /// coincides with that of the trajectory at transmission, since only there does
    /// light travel in straight lines. If the frame rotates, the target moves before
    /// the pulse reaches it. The iteration ends when `c τ` is known to 1e-9 m or as
    /// well as rounding allows.
    pub fn two_way_range(&self, n: usize, target: Vec3, timing: Timing) -> f64 {
        let transmit = self.positions[n];
        if timing == Timing::StopAndGo {
            return transmit.distance(target);
        }
        let inertial = |p: Vec3, after: f64| rotate(p, self.frame_rotation * after);
        // Converges by the factor speed / c, 2.5e-5, in each step.
        let solve = |start: f64, length: &dyn Fn(f64) -> f64| {
            let mut now = start;
            for _ in 0..20 {
                let next = length(now / SPEED_OF_LIGHT);
                let change = (next - now).abs();
                now = next;
                if change < 1e-9 {
                    break;
                }
            }
            now
        };
        let up = solve(transmit.distance(target), &|after| {
            transmit.distance(inertial(target, after))
        });
        let hit = inertial(target, up / SPEED_OF_LIGHT);
        let there_and_back = solve(2.0 * up, &|after| {
            up + inertial(self.position_at(self.times[n] + after), after).distance(hit)
        });
        0.5 * there_and_back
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

    /// An orbit in the frame of the rotating Earth.
    fn rotating(n: usize) -> Trajectory {
        Trajectory::rotating_frame_orbit(
            Vec3::new(0.7, 0.1, 0.7),
            Vec3::new(-0.7, 0.0, 0.7),
            (7.118e6, 7483.0),
            Vec3::new(0.0, 0.0, 7.292_115e-5),
            1910.0,
            n,
        )
    }

    #[test]
    fn rotating_frame_orbit_moves_as_the_kinematics_say() {
        let t = rotating(5001);
        let start = Vec3::new(0.7, 0.1, 0.7).normalized() * 7.118e6;
        assert!((t.positions()[2500] - start).norm() < 1e-8);
        // Inertial velocity minus ω × r.
        let v = Vec3::new(-0.7, 0.0, 0.7).normalized() * 7483.0;
        let v = v - Vec3::new(0.0, 0.0, 7.292_115e-5).cross(start);
        assert!((t.velocity(2500) - v).norm() < 1e-4);
    }

    #[test]
    fn interpolated_positions_meet_the_stated_error() {
        let exact = rotating(3000);
        let last = exact.times()[2999];
        let sampled = Trajectory::new(exact.times().to_vec(), exact.positions().to_vec());
        let path = Trajectory::from_path(exact.times().to_vec(), |t| exact.position_at(t));
        // Fast motion, for the truncation error: |p⁗| = 625 a.
        let shake = |t: f64| Vec3::new(4.0 * (5.0 * t).cos(), 0.0, 0.0);
        let times = exact.times().to_vec();
        let shaken = Trajectory::new(times.clone(), times.iter().map(|&t| shake(t)).collect());
        let mut worst = [0.0f64; 6];
        for i in 0..40_000 {
            let inside = (last - 0.03) * (f64::from(i) / 20_000.0 - 1.0);
            let beyond = last + 6e-3 * f64::from(i) / 40_000.0;
            for (k, t) in [inside, beyond].into_iter().enumerate() {
                let p = exact.position_at(t);
                worst[k] = worst[k].max(sampled.position_at(t).distance(p));
                worst[2 + k] = worst[2 + k].max(path.position_at(t).distance(p));
                worst[4 + k] = worst[4 + k].max(shaken.position_at(t).distance(shake(t)));
            }
        }
        println!(
            "orbit, from pulses: inside {:.1e} m, beyond {:.1e} m",
            worst[0], worst[1]
        );
        println!(
            "orbit, from path:   inside {:.1e} m, beyond {:.1e} m",
            worst[2], worst[3]
        );
        println!(
            "shaken:             inside {:.1e} m, beyond {:.1e} m",
            worst[4], worst[5]
        );
        assert!(worst[0] < 5e-9 && worst[1] < 3e-8);
        assert!(worst[2] < 5e-9 && worst[3] < 5e-9);
        // The nodes are 19 pulses apart.
        let h4p4 = (19.0f64 / 1910.0).powi(4) * 2500.0;
        assert!(worst[4] < 0.024 * h4p4 && worst[5] < 0.7 * h4p4);
    }

    #[test]
    fn few_pulses_still_give_positions_in_between() {
        for n in 1..12 {
            let v = Vec3::new(100.0, 5.0, 0.0);
            let line = Trajectory::straight_line(Vec3::ZERO, v, 100.0, n);
            let t = Trajectory::new(line.times().to_vec(), line.positions().to_vec());
            let expected = if n == 1 { Vec3::ZERO } else { v * 0.013 };
            assert!((t.position_at(0.013) - expected).norm() < 1e-10, "{n}");
        }
    }

    /// Closed form for a straight line: with `d = x - p`, `c τ - |d| = |d - v τ|`
    /// gives `τ = 2 (c |d| - d·v) / (c² - v²)`.
    #[test]
    fn light_time_solves_the_two_way_equation() {
        let v = Vec3::new(7483.0, 0.0, 0.0);
        let t = Trajectory::straight_line(Vec3::new(0.0, 0.0, 747e3), v, 1910.0, 3);
        for along in [-60e3, 0.0, 60e3] {
            let target = Vec3::new(along, 520e3, 0.0);
            let d = target - t.positions()[1];
            let c = SPEED_OF_LIGHT;
            let tau = 2.0 * (c * d.norm() - d.dot(v)) / (c * c - v.dot(v));
            let range = t.two_way_range(1, target, Timing::LightTime);
            assert!((range - 0.5 * c * tau).abs() < 2e-9, "{along}");
            assert_eq!(t.two_way_range(1, target, Timing::StopAndGo), d.norm());
        }
    }

    #[test]
    #[should_panic(expected = "must increase")]
    fn unordered_times_are_rejected() {
        Trajectory::new(vec![0.0, 0.0], vec![Vec3::ZERO; 2]);
    }
}
