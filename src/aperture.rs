//! Processing geometry shared by the CPU and Vulkan back-projectors: which range
//! belongs to a pixel in each pulse, and which pulses are used for it.
//!
//! [`BackprojectionConfig`] selects the options. Its default is what
//! [`crate::bp_cpu::backproject`] does: stop-and-go, all pulses, a plain sum.
//! Real data need [`Timing::LightTime`] and a [`Beam`].
//!
//! # Timing
//!
//! With [`Timing::LightTime`] the range of pixel `x` in the pulse sent at `t` is the
//! bistatic one,
//!
//! `R(x) = c τ / 2 = (|p(t) - x| + |p(t + τ) - x|) / 2`,
//!
//! with the receive time solved for each pixel and pulse. `p(t + τ)` comes from a
//! parabola through three exact positions over the delays of the swath (error below
//! 1e-12 m on an orbit), and three iterations from `τ = 2 |p(t) - x| / c` leave
//! `v τ (v / c)³`, 1e-12 m.
//!
//! What is left out is the rotation of an Earth-fixed frame while the pulse
//! travels. The target moves 1.4 m in 3 ms, but almost all of this cancels between
//! the way there and back. What remains is `ω p τ / 2` times the angle between the
//! two directions, and `R` is off by at most 0.04 mm. That is a nearly constant phase
//! below 2 mrad; the unit tests measure it against a solution in the inertial frame.
//!
//! Simpler models, for comparison, with `4π / λ` = 53 rad/m (also measured):
//!
//! - Stop-and-go misses `v τ / 2 · sin(squint)`: 0.2 m or 12 rad at the edges of the
//!   aperture. Nearly linear in time, this shifts the image by half the flight
//!   distance, 22 m, and by a different amount at each range.
//! - Stop-and-go from the position `p(t + τ / 2)` misses the bistatic angle, `(v τ)²
//!   / 8R` = 0.28 mm: 15 mrad, nearly constant.
//!   But `τ` depends on the pixel, so that positions per pulse are not enough: with
//!   one `τ` for a swath 200 km deep the edges are shifted by 2.5 m.
//!
//! The bistatic range costs little on the CPU and nothing in the shader, which only
//! ever sees linearised ranges ([`crate::bp_vulkan`]).
//!
//! # Aperture
//!
//! With a [`Beam`] a pulse contributes to a pixel according to the sine of the angle
//! between the line of sight and the plane perpendicular to the velocity,
//! `s = (x - p) · v / (|x - p| |v|)`, positive ahead. This is the Doppler frequency
//! `f_D = 2 v s / λ` in other units. With
//!
//! `q = (s - centre) / width`
//!
//! the pulse is used if `|q| <= 1/2`, with the weight `window(q)`. `p` is the
//! position at transmission. The velocity is that in the frame of the trajectory, as
//! the Doppler shift of a target at rest there demands.
//!
//! A pulse stands for the interval of `q` half way to its neighbours, of length
//! `dq`. Its weight is multiplied by the share of this interval inside the beam,
//! `clamp((1/2 - |q|) / dq + 1/2, 0, 1)`. So the weights add up to the same aperture
//! at every pixel, whatever the position of the pulses relative to its ends, and
//! rounding cannot switch a whole pulse on or off.
//!
//! # Normalisation
//!
//! With [`Normalisation::Weights`] the sum is divided by that of the weights of the
//! pulses used. A unit target then has amplitude 1, however many pulses see it. At
//! the ends of the data, where few pulses contribute, noise is not averaged and the
//! resolution is lower, but the amplitude is the same.

use std::ops::Range;

use crate::{
    data::RangeAxis,
    geometry::{SPEED_OF_LIGHT, Timing, Trajectory, Vec3},
    sim::RangeWindow,
};

/// Options of the back-projectors.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct BackprojectionConfig {
    pub timing: Timing,
    /// Pulses to use for each pixel; all of them if `None`.
    pub beam: Option<Beam>,
    pub normalisation: Normalisation,
}

impl BackprojectionConfig {
    /// What real data need: exact timing, the pulses in `beam`, and normalisation.
    pub fn for_beam(beam: Beam) -> Self {
        Self {
            timing: Timing::LightTime,
            beam: Some(beam),
            normalisation: Normalisation::Weights,
        }
    }
}

/// What the back-projectors can be told of each pixel besides its position. The default
/// changes nothing.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Correction {
    /// Length by which the echoes come later than the geometry says, as they do through
    /// the atmosphere, m, the same in all pulses. Added to the range, both where the echo
    /// is looked up and in the phase.
    pub delay: f64,
    /// Added to [`Beam::centre`] for this pixel. No effect without a beam.
    pub squint: f64,
}

/// Scaling of the image.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Normalisation {
    /// The plain weighted sum over the pulses.
    #[default]
    None,
    /// The sum divided by the sum of the weights of the pulses used.
    Weights,
}

/// Processed azimuth beam; see the module docs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Beam {
    /// Sine of the squint angle of its middle, positive ahead of the platform.
    pub centre: f64,
    /// Full width, as a difference of sines.
    pub width: f64,
    /// Weighting over the width.
    pub window: RangeWindow,
}

impl Beam {
    /// Unweighted beam of full width `beamwidth` around `squint`, both in rad.
    pub fn from_angles(squint: f64, beamwidth: f64) -> Self {
        let (first, last) = (squint - 0.5 * beamwidth, squint + 0.5 * beamwidth);
        Self {
            centre: 0.5 * (first.sin() + last.sin()),
            width: last.sin() - first.sin(),
            window: RangeWindow::Rectangular,
        }
    }

    /// Unweighted beam from the Doppler centroid and the Doppler bandwidth to
    /// process, Hz. The centroid is the absolute one, not reduced by the PRF. `speed`
    /// is that in the frame of the trajectory.
    pub fn from_doppler(centroid: f64, bandwidth: f64, wavelength: f64, speed: f64) -> Self {
        let sine_per_hertz = wavelength / (2.0 * speed);
        Self {
            centre: centroid * sine_per_hertz,
            width: bandwidth * sine_per_hertz,
            window: RangeWindow::Rectangular,
        }
    }

    pub fn with_window(self, window: RangeWindow) -> Self {
        Self { window, ..self }
    }

    /// Weight of every pulse of `trajectory` for a pixel at `x`.
    ///
    /// # Panics
    /// As [`crate::bp_cpu::backproject_with`].
    pub fn weights(&self, trajectory: &Trajectory, x: Vec3) -> Vec<f64> {
        let track = BeamTrack::new(trajectory, *self);
        (0..trajectory.len())
            .map(|n| track.turned_weight(n, x, 0.0))
            .collect()
    }

    /// Weight at `q` (see the module docs) of a pulse with `edge = 1 / dq`.
    fn weight(&self, q: f64, edge: f64) -> f64 {
        let covered = ((0.5 - q.abs()) * edge + 0.5).clamp(0.0, 1.0);
        if covered > 0.0 {
            covered * self.window.weight(q.abs().min(0.5))
        } else {
            0.0
        }
    }
}

/// Range of points near `centre`: `range + gradient · δ` plus terms of second order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LocalRange {
    pub range: f64,
    /// Close to the unit vector from the antenna.
    pub gradient: Vec3,
}

/// Position in the beam of points near a tile centre: `q = offset + gradient · δ`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LocalBeam {
    pub offset: f64,
    pub gradient: Vec3,
    /// `1 / dq`
    pub edge: f64,
}

/// The pulses as the back-projectors see them.
pub(crate) struct Track<'a> {
    transmit: &'a [Vec3],
    /// Empty for stop-and-go.
    receive: Vec<ReceiveArc>,
    beam: Option<BeamTrack<'a>>,
    /// If the path is smooth.
    knots: Option<Knots>,
}

/// Antenna position after a delay `τ`: `middle + s (first + s second)` with
/// `s = (τ - delay) / span`.
struct ReceiveArc {
    middle: Vec3,
    first: Vec3,
    second: Vec3,
    delay: f64,
    span: f64,
}

impl ReceiveArc {
    fn scaled(&self, there_and_back: f64) -> f64 {
        (there_and_back / SPEED_OF_LIGHT - self.delay) / self.span
    }

    fn position(&self, s: f64) -> Vec3 {
        self.middle + (self.first + self.second * s) * s
    }

    /// Solves the light-time equation. Gives the distance to `x` at reception and `s`.
    fn solve(&self, transmit_distance: f64, x: Vec3) -> (f64, f64) {
        let mut distance = transmit_distance;
        let mut s = 0.0;
        for _ in 0..3 {
            s = self.scaled(transmit_distance + distance);
            distance = self.position(s).distance(x);
        }
        (distance, s)
    }
}

impl<'a> Track<'a> {
    /// Stop-and-go, all pulses.
    pub fn stationary(positions: &'a [Vec3]) -> Self {
        Self {
            transmit: positions,
            receive: Vec::new(),
            beam: None,
            knots: Knots::new(&[&|n| positions[n]], positions.len(), &|n| n as f64),
        }
    }

    /// `axis` tells the delays to expect.
    pub fn new(
        trajectory: &'a Trajectory,
        axis: &RangeAxis,
        config: &BackprojectionConfig,
    ) -> Self {
        let receive = match config.timing {
            Timing::StopAndGo => Vec::new(),
            Timing::LightTime => {
                let to_delay = |range: f64| 2.0 * range / SPEED_OF_LIGHT;
                let (near, far) = (to_delay(axis.start), to_delay(axis.range(axis.len - 1)));
                let delay = 0.5 * (near + far);
                // Not too short, for the differences not to be all rounding.
                let span = (0.5 * (far - near)).max(1e-4);
                let arc = |&t: &f64| {
                    let [before, middle, after] =
                        [-span, 0.0, span].map(|offset| trajectory.position_at(t + delay + offset));
                    ReceiveArc {
                        middle,
                        first: (after - before) * 0.5,
                        second: ((after - middle) + (before - middle)) * 0.5,
                        delay,
                        span,
                    }
                };
                trajectory.times().iter().map(arc).collect()
            }
        };
        let transmit = trajectory.positions();
        let times = trajectory.times();
        let knots = {
            let sent = |n: usize| transmit[n];
            let middle = |n: usize| receive.get(n).map_or(Vec3::ZERO, |arc| arc.middle);
            let first = |n: usize| receive.get(n).map_or(Vec3::ZERO, |arc| arc.first);
            let second = |n: usize| receive.get(n).map_or(Vec3::ZERO, |arc| arc.second);
            Knots::new(&[&sent, &middle, &first, &second], times.len(), &|n| {
                times[n]
            })
        };
        Self {
            transmit,
            receive,
            beam: config.beam.map(|beam| BeamTrack::new(trajectory, beam)),
            knots,
        }
    }

    /// Range of `x` in pulse `n`.
    pub fn range(&self, n: usize, x: Vec3) -> f64 {
        let transmit = self.transmit[n].distance(x);
        match self.receive.get(n) {
            None => transmit,
            Some(arc) => 0.5 * (transmit + arc.solve(transmit, x).0),
        }
    }

    /// Range around `centre` in pulse `n`.
    pub fn local_range(&self, n: usize, centre: Vec3) -> LocalRange {
        let line_of_sight = centre - self.transmit[n];
        let transmit = line_of_sight.norm();
        let u = line_of_sight * (1.0 / transmit);
        let Some(arc) = self.receive.get(n) else {
            return LocalRange {
                range: transmit,
                gradient: u,
            };
        };
        let (receive, s) = arc.solve(transmit, centre);
        let w = (centre - arc.position(s)) * (1.0 / receive);
        // From c dτ = u · δ + w · (δ - v dτ).
        let speed_ratio = w.dot(arc.first + arc.second * (2.0 * s)) / (arc.span * SPEED_OF_LIGHT);
        LocalRange {
            range: 0.5 * (transmit + receive),
            gradient: (u + w) * (0.5 / (1.0 + speed_ratio)),
        }
    }

    /// Weight of pulse `n` at `x`, with [`Correction::squint`].
    pub fn turned_weight(&self, n: usize, x: Vec3, squint: f64) -> f64 {
        self.beam
            .as_ref()
            .map_or(1.0, |beam| beam.turned_weight(n, x, squint))
    }

    /// The beam around `centre` in pulse `n`.
    ///
    /// # Panics
    /// If there is no beam.
    pub fn local_beam(&self, n: usize, centre: Vec3) -> LocalBeam {
        self.beam.as_ref().expect("no beam").local(n, centre)
    }

    /// Pulses outside of which no point within `radius` of `centre` has any weight, if
    /// [`Correction::squint`] is at most `squint` there.
    pub fn turned_pulses(&self, centre: Vec3, radius: f64, squint: f64) -> Range<usize> {
        match &self.beam {
            None => 0..self.transmit.len(),
            Some(beam) => beam.turned_pulses(centre, radius, squint),
        }
    }

    /// Some of the pulses `used` that have all points within `radius` of `centre`
    /// inside the beam with their whole interval: nearly all of these, in practice.
    /// `squint` is as in [`Self::turned_pulses`].
    pub fn turned_inner_pulses(
        &self,
        centre: Vec3,
        radius: f64,
        squint: f64,
        used: &Range<usize>,
    ) -> Range<usize> {
        match &self.beam {
            None => used.clone(),
            Some(beam) => beam.turned_inner_pulses(centre, radius, squint, used),
        }
    }

    #[cfg(test)]
    fn weight(&self, n: usize, x: Vec3) -> f64 {
        self.turned_weight(n, x, 0.0)
    }

    #[cfg(test)]
    fn pulses(&self, centre: Vec3, radius: f64) -> Range<usize> {
        self.turned_pulses(centre, radius, 0.0)
    }

    /// Whether pulses inside the beam have different weights.
    pub fn is_tapered(&self) -> bool {
        let window = self.beam.as_ref().map(|beam| beam.beam.window);
        matches!(window, Some(RangeWindow::RaisedCosine { .. }))
    }

    /// Calls `each` with the number and [`Self::local_range`] of the given pulses.
    ///
    /// On a smooth path these are interpolated between every [`KNOT_PULSES`]th pulse,
    /// which leaves an error below 1e-6 m and evaluates the geometry for few of them.
    pub fn local_ranges(
        &self,
        pulses: Range<usize>,
        centre: Vec3,
        mut each: impl FnMut(usize, LocalRange),
    ) {
        if let Some(knots) = &self.knots
            && pulses.len() > 4
        {
            let first = knots.first(pulses.start);
            let last = knots.first(pulses.end - 1) + 3;
            let local: Vec<LocalRange> = (first..=last)
                .map(|k| self.local_range(knots.pulse(k), centre))
                .collect();
            let nearest = local.iter().map(|l| l.range).fold(f64::MAX, f64::min);
            // Error of a cubic for sqrt(x² + d²), whose fourth derivative is below 4 / R³.
            if 0.1 * knots.spacing.powi(4) < 1e-7 * nearest.powi(3) {
                for n in pulses {
                    let nodes = &local[knots.first(n) - first..][..4];
                    let mut range = 0.0;
                    let mut gradient = Vec3::ZERO;
                    for (node, &w) in nodes.iter().zip(&knots.weights[n]) {
                        range += node.range * w;
                        gradient = gradient + node.gradient * w;
                    }
                    each(n, LocalRange { range, gradient });
                }
                return;
            }
        }
        for n in pulses {
            each(n, self.local_range(n, centre));
        }
    }
}

/// Pulses from one knot to the next: about 130 m of flight for NISAR.
const KNOT_PULSES: usize = 32;
/// Deviation of the path from the cubics between the knots that is accepted, m. Times
/// of day in `f64` alone make for 1e-7 m.
const KNOT_TOLERANCE: f64 = 1e-6;

/// Cubic interpolation over the pulses, from every [`KNOT_PULSES`]th and the last.
struct Knots {
    n_pulses: usize,
    count: usize,
    /// Lagrange weights of the four knots from [`Self::first`] on, for each pulse.
    weights: Vec<[f64; 4]>,
    /// Longest distance between neighbouring knots, m.
    spacing: f64,
}

impl Knots {
    /// Pulse of knot `k`.
    fn pulse(&self, k: usize) -> usize {
        (k * KNOT_PULSES).min(self.n_pulses - 1)
    }

    /// First knot to use for pulse `n`.
    fn first(&self, n: usize) -> usize {
        (n / KNOT_PULSES).saturating_sub(1).min(self.count - 4)
    }

    /// `None` if the paths (each with a point per pulse) are not smooth functions of
    /// `time` to [`KNOT_TOLERANCE`], or too short.
    fn new(
        paths: &[&(dyn Fn(usize) -> Vec3 + Sync)],
        n: usize,
        time: &dyn Fn(usize) -> f64,
    ) -> Option<Self> {
        let count = n.saturating_sub(1).div_ceil(KNOT_PULSES) + 1;
        if count < 4 {
            return None;
        }
        let mut knots = Self {
            n_pulses: n,
            count,
            weights: Vec::with_capacity(n),
            spacing: 0.0,
        };
        for i in 0..n {
            let first = knots.first(i);
            let nodes: [f64; 4] = std::array::from_fn(|k| time(knots.pulse(first + k)));
            knots.weights.push(std::array::from_fn(|k| {
                let others = (0..4).filter(|&j| j != k).map(|j| nodes[j]);
                others.map(|t| (time(i) - t) / (nodes[k] - t)).product()
            }));
        }
        let smooth = |path: &(dyn Fn(usize) -> Vec3 + Sync)| {
            (0..n).all(|i| {
                let first = knots.first(i);
                let origin = path(knots.pulse(first));
                let mut sum = Vec3::ZERO;
                for (k, &w) in knots.weights[i].iter().enumerate() {
                    sum = sum + (path(knots.pulse(first + k)) - origin) * w;
                }
                // Also false for NaN.
                (path(i) - origin).distance(sum) < KNOT_TOLERANCE
            })
        };
        if !paths.iter().all(|path| smooth(*path)) {
            return None;
        }
        let steps =
            (1..count).map(|k| paths[0](knots.pulse(k)).distance(paths[0](knots.pulse(k - 1))));
        knots.spacing = steps.fold(0.0, f64::max);
        Some(knots)
    }
}

/// Velocity directions and their change, for one beam.
struct BeamTrack<'a> {
    beam: Beam,
    positions: &'a [Vec3],
    pulses: Vec<BeamPulse>,
    /// Longest step between neighbouring pulses, and largest change of direction.
    longest_step: f64,
    largest_turn: f64,
}

struct BeamPulse {
    /// Unit vector along the velocity.
    heading: Vec3,
    /// Change of position and heading over the interval the pulse stands for.
    step: Vec3,
    turn: Vec3,
}

impl<'a> BeamTrack<'a> {
    fn new(trajectory: &'a Trajectory, beam: Beam) -> Self {
        assert!(
            beam.centre.abs() < 1.0 && beam.width > 0.0 && beam.width.is_finite(),
            "the beam must have a direction and a positive width"
        );
        let n = trajectory.len();
        let headings: Vec<Vec3> = (0..n)
            .map(|i| trajectory.velocity(i).normalized())
            .collect();
        assert!(
            headings.iter().all(|h| h.is_finite()),
            "the platform must move"
        );
        let positions = trajectory.positions();
        // Mean over the intervals on both sides of a pulse.
        let change = |of: &[Vec3], i: usize| {
            let (before, after) = (i.saturating_sub(1), (i + 1).min(n - 1));
            (of[after] - of[before]) * (1.0 / (after - before) as f64)
        };
        let largest = |of: &[Vec3]| {
            of.windows(2)
                .map(|w| w[0].distance(w[1]))
                .fold(0.0, f64::max)
        };
        Self {
            beam,
            positions,
            pulses: (0..n)
                .map(|i| BeamPulse {
                    heading: headings[i],
                    step: change(positions, i),
                    turn: change(&headings, i),
                })
                .collect(),
            longest_step: largest(positions),
            largest_turn: largest(&headings),
        }
    }

    fn local(&self, n: usize, x: Vec3) -> LocalBeam {
        let pulse = &self.pulses[n];
        let line_of_sight = x - self.positions[n];
        let inverse_range = 1.0 / line_of_sight.norm();
        let u = line_of_sight * inverse_range;
        let s = u.dot(pulse.heading);
        // Derivative of s with respect to x; that to the position is the opposite.
        let gradient = (pulse.heading - u * s) * inverse_range;
        let change = u.dot(pulse.turn) - gradient.dot(pulse.step);
        let per_width = 1.0 / self.beam.width;
        LocalBeam {
            offset: (s - self.beam.centre) * per_width,
            gradient: gradient * per_width,
            // The lower limit is for a platform that stands still.
            edge: 1.0 / (change.abs() * per_width).max(1e-9),
        }
    }

    #[cfg(test)]
    fn weight(&self, n: usize, x: Vec3) -> f64 {
        self.turned_weight(n, x, 0.0)
    }

    #[cfg(test)]
    fn pulses(&self, centre: Vec3, radius: f64) -> Range<usize> {
        self.turned_pulses(centre, radius, 0.0)
    }

    #[cfg(test)]
    fn inner_pulses(&self, centre: Vec3, radius: f64, used: &Range<usize>) -> Range<usize> {
        self.turned_inner_pulses(centre, radius, 0.0, used)
    }

    fn turned_weight(&self, n: usize, x: Vec3, squint: f64) -> f64 {
        let local = self.local(n, x);
        let q = local.offset - squint / self.beam.width;
        self.beam.weight(q, local.edge)
    }

    fn turned_pulses(&self, centre: Vec3, radius: f64, squint: f64) -> Range<usize> {
        let n = self.positions.len();
        // Number of pulses from pulse `i` on, in either direction, that can be passed
        // over because all points within the radius are outside the beam; 0 if some
        // may be inside. The change of a direction to a point at range R by a step d
        // is at most d / R. Over the next R / 2d pulses the range stays above R / 2.
        let skip = |i: usize| -> usize {
            let range = self.positions[i].distance(centre);
            if radius > 0.25 * range {
                return 0;
            }
            let u = (centre - self.positions[i]) * (1.0 / range);
            let s = u.dot(self.pulses[i].heading);
            let rate = self.longest_step / (0.5 * range) + self.largest_turn;
            // Half the interval of a pulse belongs to the beam, and the width of the
            // tile. The last term is for rounding, on the device too.
            let reach = 0.5 * self.beam.width
                + squint
                + 0.5 * rate
                + radius / (range - radius)
                + 1e-5 * self.beam.width;
            let gap = (s - self.beam.centre).abs() - reach;
            if gap <= 0.0 {
                return 0;
            }
            let near = 0.5 * range / self.longest_step;
            ((gap / rate).min(near) as usize).max(1)
        };
        let mut first = 0;
        while first < n {
            match skip(first) {
                0 => break,
                k => first = first.saturating_add(k),
            }
        }
        if first >= n {
            return 0..0;
        }
        let mut last = n - 1;
        while last > first {
            match skip(last) {
                0 => break,
                k => last = last.saturating_sub(k).max(first),
            }
        }
        first..last + 1
    }

    fn turned_inner_pulses(
        &self,
        centre: Vec3,
        radius: f64,
        squint: f64,
        used: &Range<usize>,
    ) -> Range<usize> {
        // Number of pulses from pulse `i` on that certainly are inside, by the bounds of
        // `turned_pulses`; 0 if this one may not be.
        let inside = |i: usize| -> usize {
            let range = self.positions[i].distance(centre);
            if radius > 0.25 * range {
                return 0;
            }
            let u = (centre - self.positions[i]) * (1.0 / range);
            let s = u.dot(self.pulses[i].heading);
            let rate = self.longest_step / (0.5 * range) + self.largest_turn;
            let reach = 0.5 * self.beam.width
                - squint
                - 0.5 * rate
                - radius / (range - radius)
                - 1e-5 * self.beam.width;
            let left = reach - (s - self.beam.centre).abs();
            if left <= 0.0 {
                return 0;
            }
            let near = 0.5 * range / self.longest_step;
            ((left / rate).min(near) as usize).max(1)
        };
        let Some(first) = used.clone().find(|&i| inside(i) > 0) else {
            return used.start..used.start;
        };
        let mut end = first;
        while end < used.end {
            match inside(end) {
                0 => break,
                k => end = end.saturating_add(k).min(used.end),
            }
        }
        first..end
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{params::RadarParams, scene::Scene};

    const HAMMING: RangeWindow = RangeWindow::RaisedCosine { alpha: 0.54 };

    fn scene(n_pulses: usize) -> Scene {
        Scene::earth_fixed_orbit(&RadarParams::default(), 98.4, 45.0, Some(n_pulses))
    }

    #[test]
    fn beams_from_angles_and_doppler_agree() {
        let (squint, width) = (0.02, 0.015);
        let a = Beam::from_angles(squint, width);
        assert!((a.centre - 0.02).abs() < 3e-6 && (a.width - 0.015).abs() < 4e-6);
        let (wavelength, speed) = (0.2384, 7500.0);
        let doppler = |sine: f64| 2.0 * speed * sine / wavelength;
        let b = Beam::from_doppler(doppler(a.centre), doppler(a.width), wavelength, speed);
        assert!((a.centre - b.centre).abs() < 1e-15 && (a.width - b.width).abs() < 1e-15);
    }

    /// The hull found by leaping has to contain all pulses with any weight at any
    /// point, and should not be much longer.
    #[test]
    fn pulse_ranges_contain_the_beam_and_little_else() {
        let scene = scene(30_000);
        for (squint, width) in [(0.0, 0.0199), (0.03, 0.005), (-0.04, 0.01)] {
            let beam = Beam::from_angles(squint, width);
            let track = BeamTrack::new(&scene.trajectory, beam);
            for along in [-60e3, -31e3, 0.0, 12e3, 47e3] {
                for radius in [0.0, 116.0, 600.0] {
                    let centre = scene.ground.point(along, 5e3);
                    let found = track.pulses(centre, radius);
                    let frame = scene.ground.frame;
                    let used = [-1.0, 0.0, 1.0].map(|side| {
                        let x = centre + frame.along * (side * radius);
                        let used = |n: &usize| track.weight(*n, x) > 0.0;
                        let all = 0..scene.trajectory.len();
                        (all.clone().find(used), all.rev().find(used))
                    });
                    let first = used.iter().filter_map(|u| u.0).min();
                    let last = used.iter().filter_map(|u| u.1).max();
                    let (Some(first), Some(last)) = (first, last) else {
                        assert!(found.len() < 20, "{found:?}");
                        continue;
                    };
                    assert!(found.contains(&first) && found.contains(&last));
                    assert!(found.len() <= last + 1 - first + 10, "{found:?}");
                    // All of the inner ones have weight 1 everywhere, and they are most
                    // of those that do.
                    let inner = track.inner_pulses(centre, radius, &found);
                    let full = |n: &usize| {
                        [-1.0, 0.0, 1.0].iter().all(|side| {
                            track.weight(*n, centre + frame.along * (side * radius)) == 1.0
                        })
                    };
                    let expected = found.clone().filter(full).count();
                    assert!(inner.clone().all(|n| full(&n)));
                    assert!(inner.len() + 10 >= expected, "{inner:?}, {expected}");
                }
            }
        }
    }

    /// Everything the shader computes from the tile centre, in `f64`, against the
    /// exact geometry at the edge of the largest tiles.
    #[test]
    fn local_geometry_is_accurate_across_a_tile() {
        let scene = scene(40_000);
        let axis = RangeAxis {
            start: 850e3,
            spacing: 6.0,
            len: 20_000,
        };
        let wavelength = RadarParams::default().wavelength();
        for squint in [0.0, 0.05] {
            let beam = Beam::from_angles(squint, 0.0199).with_window(HAMMING);
            let track = Track::new(
                &scene.trajectory,
                &axis,
                &BackprojectionConfig::for_beam(beam),
            );
            let radius = 116.0;
            let mut pulses = 0;
            let (mut phase, mut weight, mut q) = (0.0f64, 0.0f64, 0.0f64);
            let f = scene.ground.frame;
            for cross in [-30e3, 0.0, 30e3] {
                let centre = scene.ground.point(0.0, cross);
                for n in track.pulses(centre, radius).step_by(7) {
                    pulses += 1;
                    let range = track.local_range(n, centre);
                    let local = track.local_beam(n, centre);
                    let exact = track.beam.as_ref().unwrap();
                    for direction in [
                        f.along,
                        f.cross,
                        f.up,
                        (f.along + f.cross).normalized(),
                        (f.along - f.cross + f.up).normalized(),
                    ] {
                        let delta = direction * radius;
                        let x = centre + delta;
                        // As in the shader.
                        let inverse = 1.0 / range.range;
                        let twice = 2.0 * range.gradient.dot(delta) + radius * radius * inverse;
                        let dr = twice / (1.0 + (1.0 + twice * inverse).sqrt());
                        let error = range.range + dr - track.range(n, x);
                        phase = phase.max((4.0 * std::f64::consts::PI / wavelength * error).abs());
                        let near = local.offset + local.gradient.dot(delta);
                        q = q.max((near - exact.local(n, x).offset).abs());
                        let near = beam.weight(near, local.edge);
                        weight = weight.max((near - track.weight(n, x)).abs());
                    }
                }
            }
            println!("squint {squint}: phase {phase:.1e} rad, q {q:.1e}, weight {weight:.1e}");
            assert!(pulses > 1500);
            assert!(phase < 5e-5 && q < 2e-6 && weight < 0.02);
        }
    }

    /// Interpolation between knots against every pulse on its own, also with uneven
    /// intervals, and not at all on a rough path.
    #[test]
    fn ranges_between_knots_are_exact_on_smooth_paths_only() {
        let scene = scene(3000);
        let axis = RangeAxis {
            start: 850e3,
            spacing: 6.0,
            len: 20_000,
        };
        let config = BackprojectionConfig {
            timing: Timing::LightTime,
            ..BackprojectionConfig::default()
        };
        let mut time = 0.0;
        let times: Vec<f64> = (0..3000)
            .map(|i| {
                time += 5e-4 * (1.0 + 0.12 * f64::from(i).sin());
                73_000.0 + time
            })
            .collect();
        let even = &scene.trajectory;
        let uneven = Trajectory::from_path(times, |t| even.position_at(t - 73_000.75));
        let centre = scene.ground.point(100.0, 3e4);
        for trajectory in [even, &uneven] {
            let track = Track::new(trajectory, &axis, &config);
            assert!(track.knots.is_some());
            for pulses in [0..3000, 17..40, 1000..1003, 2990..3000, 5..5] {
                let mut next = pulses.start;
                let (mut worst, mut turn) = (0.0f64, 0.0f64);
                track.local_ranges(pulses.clone(), centre, |n, local| {
                    assert_eq!(n, next);
                    next += 1;
                    let exact = track.local_range(n, centre);
                    worst = worst.max((local.range - exact.range).abs());
                    turn = turn.max((local.gradient - exact.gradient).norm());
                });
                assert_eq!(next, pulses.end);
                println!("{pulses:?}: range {worst:.1e} m, direction {turn:.1e}");
                assert!(worst < 1e-6 && turn < 1e-10);
            }
        }
        let mut shaken = even.positions().to_vec();
        shaken[1234] = shaken[1234] + Vec3::new(0.0, 1e-4, 0.0);
        let track = Track::stationary(&shaken);
        assert!(track.knots.is_none());
        track.local_ranges(1230..1240, centre, |n, local| {
            assert_eq!(local, track.local_range(n, centre));
        });
        assert!(Track::stationary(&shaken[..1200]).knots.is_some());
    }

    /// Phase errors of several models of the round trip, against the light-time
    /// solution in the inertial frame, over the aperture and a 220 km wide swath.
    #[test]
    fn residual_phase_of_timing_models() {
        let params = RadarParams::default();
        let per_metre = 4.0 * std::f64::consts::PI / params.wavelength();
        let crosses = [-100e3, -50e3, 0.0, 50e3, 110e3];
        for latitude in [-70.0, -45.0, 0.0, 20.0, 45.0, 70.0] {
            let scene = Scene::earth_fixed_orbit(&params, 98.4, latitude, None);
            let t = &scene.trajectory;
            let points = crosses.map(|c| scene.ground.point(0.0, c));
            let axis = RangeAxis::covering(t.positions(), &points, params.range_spacing(), 40);
            let config = BackprojectionConfig {
                timing: Timing::LightTime,
                ..BackprojectionConfig::default()
            };
            let track = Track::new(t, &axis, &config);
            let middle = scene.ground.frame.origin;
            let half_delay = t.positions()[t.len() / 2].distance(middle) / SPEED_OF_LIGHT;
            // Models: stop-and-go, from half way for each pixel, from half way for the
            // middle of the swath, bistatic.
            let model = |k: usize, n: usize, x: Vec3| match k {
                0 => t.positions()[n].distance(x),
                1 => {
                    let half = t.positions()[n].distance(x) / SPEED_OF_LIGHT;
                    t.position_at(t.times()[n] + half).distance(x)
                }
                2 => t.position_at(t.times()[n] + half_delay).distance(x),
                _ => track.range(n, x),
            };
            for (k, name) in ["stop-and-go", "half way", "half way, one delay", "bistatic"]
                .into_iter()
                .enumerate()
            {
                let (mut largest, mut variation) = (0.0f64, 0.0f64);
                for x in points {
                    let errors: Vec<f64> = (0..t.len())
                        .step_by(50)
                        .map(|n| {
                            per_metre * (model(k, n, x) - t.two_way_range(n, x, Timing::LightTime))
                        })
                        .collect();
                    let (min, max) = errors
                        .iter()
                        .fold((f64::MAX, f64::MIN), |(a, b), &e| (a.min(e), b.max(e)));
                    largest = largest.max(max.max(-min));
                    variation = variation.max(max - min);
                }
                println!(
                    "latitude {latitude}, {name}: largest {largest:.1e} rad, over one aperture \
                     {variation:.1e} rad"
                );
                match k {
                    0 => assert!(variation > 20.0),
                    1 => assert!(largest < 0.03 && variation < 1e-3),
                    2 => assert!(variation > 1.0),
                    _ => assert!(largest < 2e-3 && variation < 2e-4),
                }
            }
        }
    }

    #[test]
    fn weights_add_up_to_the_same_aperture_everywhere() {
        let scene = scene(8000);
        let beam = Beam::from_angles(0.0, 0.01);
        let sums: Vec<f64> = (0..50)
            .map(|i| {
                let x = scene.ground.point(f64::from(i) * 0.37, 0.0);
                beam.weights(&scene.trajectory, x).iter().sum()
            })
            .collect();
        let (min, max) = sums
            .iter()
            .fold((f64::MAX, 0.0f64), |(a, b), &s| (a.min(s), b.max(s)));
        println!("{min:.4} to {max:.4} pulses");
        assert!(max - min < 0.01 && min > 1000.0);
    }
}
