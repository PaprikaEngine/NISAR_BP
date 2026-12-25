//! Time series of displacement from many interferograms of one stack of images: the small
//! baseline approach (Berardino et al., IEEE Trans. Geosci. Remote Sens. 40, 2002).
//!
//! Only pairs that are close in time and in position are used ([`network`]), as these stay
//! coherent. Each is unwrapped by itself. For each pixel, least squares then give the phase
//! at each date relative to the first; more pairs than dates average noise from decorrelation,
//! and uncover errors of the unwrapping, since these do not add up around a loop of pairs
//! ([`closure`]). A straight line in time and the error of the terrain model, whose share is
//! proportional to the baseline, are fitted to the time series.
//!
//! # Signs
//!
//! The pair `(a, b)` is `s_a s_b*` with `a` the earlier image; see [`crate::insar`]. In the
//! results **displacement and velocity are positive towards the radar**: for a radar that looks
//! down, up is positive and subsidence negative.
//!
//! # What this cannot do
//!
//! - All values are relative to the reference area and to the first date.
//! - The atmosphere is not modelled. It is independent from date to date, so that it averages
//!   out of the velocity slowly, but it is in full in each date of the time series.
//! - Pixels at which the pairs left do not connect all dates get no result. (Berardino et al.
//!   bridge such gaps by the solution of least velocity, through a singular value decomposition;
//!   that is an assumption about the motion in the gap, and is not made here.)

use std::f64::consts::{PI, TAU};

use num_complex::Complex64;
use rayon::prelude::*;

use crate::unwrap::wrap;

/// Days of a Julian year, for velocities.
pub const YEAR: f64 = 365.25;

/// All pairs of dates, the earlier one first, at most `most_days` and `most_metres` apart.
/// `days` have to increase.
///
/// # Panics
/// If the numbers of days and baselines differ.
pub fn network(
    days: &[f64],
    baselines: &[f64],
    most_days: f64,
    most_metres: f64,
) -> Vec<(usize, usize)> {
    assert_eq!(days.len(), baselines.len());
    let n = days.len();
    let all = (0..n).flat_map(|a| (a + 1..n).map(move |b| (a, b)));
    // Passes repeat to some seconds, limits are given in days.
    all.filter(|&(a, b)| days[b] - days[a] <= most_days + 0.01)
        .filter(|&(a, b)| (baselines[b] - baselines[a]).abs() <= most_metres)
        .collect()
}

/// For each of `n` dates, the first date it is connected to by `pairs`.
pub fn groups(n: usize, pairs: impl IntoIterator<Item = (usize, usize)>) -> Vec<usize> {
    let mut group: Vec<usize> = (0..n).collect();
    for (a, b) in pairs {
        let (a, b) = (group[a].min(group[b]), group[a].max(group[b]));
        if a != b {
            group.iter_mut().filter(|g| **g == b).for_each(|g| *g = a);
        }
    }
    group
}

/// Three pairs `(a, b)`, `(b, c)` and `(a, c)`, by their numbers.
pub type Triplet = [usize; 3];

pub fn triplets(pairs: &[(usize, usize)]) -> Vec<Triplet> {
    let number = |pair| pairs.iter().position(|&p| p == pair);
    let mut found = Vec::new();
    for (i, &(a, b)) in pairs.iter().enumerate() {
        for (j, &(from, c)) in pairs.iter().enumerate() {
            if from == b
                && let Some(k) = number((a, c))
            {
                found.push([i, j, k]);
            }
        }
    }
    found
}

/// How well three interferograms add up.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Closure {
    /// Pixels unwrapped in all three.
    pub pixels: usize,
    /// Mean and standard deviation of the rest within ±π, rad. It is not zero, as averaged
    /// phases need not add up.
    pub mean: f64,
    pub deviation: f64,
    /// Pixels at which whole cycles are left: one of the three is unwrapped wrongly.
    pub wrong: usize,
}

/// Of unwrapped phases that refer to the same area.
pub fn closure([ab, bc, ac]: [&[f32]; 3]) -> Closure {
    let mut result = Closure::default();
    let (mut sum, mut squares) = (0.0, 0.0);
    for ((&x, &y), &z) in ab.iter().zip(bc).zip(ac) {
        let total = f64::from(x) + f64::from(y) - f64::from(z);
        if !total.is_finite() {
            continue;
        }
        let rest = wrap(total);
        result.pixels += 1;
        result.wrong += usize::from((total - rest).abs() > PI);
        sum += rest;
        squares += rest * rest;
    }
    if result.pixels > 0 {
        let n = result.pixels as f64;
        result.mean = sum / n;
        result.deviation = (squares / n - result.mean.powi(2)).max(0.0).sqrt();
    }
    result
}

/// Interferograms to invert. All images have the same pixels.
pub struct Stack<'a> {
    /// Of each date, since the first, which is 0.
    pub days: &'a [f64],
    pub pairs: &'a [(usize, usize)],
    /// Unwrapped phase of each pair relative to the reference area, rad; NaN without.
    pub phase: &'a [Vec<f32>],
    pub coherence: &'a [Vec<f32>],
    /// For each date, phase of its image minus that of the first for one metre of error of
    /// the terrain model, rad ([`crate::insar::Sensitivity::per_metre`]); zeros for the first.
    pub per_metre: &'a [Vec<f32>],
    pub wavelength: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Options {
    /// Estimate the error of the terrain model.
    pub heights: bool,
    /// Correct pairs that are off by whole cycles from what the others at the same pixel say.
    pub repair: bool,
}

/// Results for each pixel; NaN where there are none.
#[derive(Debug, Clone, PartialEq)]
pub struct Solution {
    /// Towards the radar, mm per year.
    pub velocity: Vec<f32>,
    /// Its standard error by the scatter about the straight line, mm per year.
    pub velocity_error: Vec<f32>,
    /// Ground minus terrain model, m, relative to the reference area. NaN if not estimated.
    pub height: Vec<f32>,
    /// `|Σ exp(i r)| / M` for the residuals `r` of the M pairs: 1 if they are consistent. It
    /// says nothing if there are no more pairs than needed.
    pub temporal_coherence: Vec<f32>,
    /// For each date, displacement towards the radar since the first, mm.
    pub displacement: Vec<Vec<f32>>,
    /// Pixels with a result, those whose pairs do not connect all dates, and phases (one pixel
    /// of one pair) corrected by whole cycles.
    pub solved: usize,
    pub unconnected: usize,
    pub repaired: usize,
}

/// Solves `a x = b` for a symmetric positive definite `a` of `n` rows, in place. False if it is
/// singular.
fn solve(a: &mut [f64], b: &mut [f64]) -> bool {
    let n = b.len();
    for j in 0..n {
        let before: f64 = (0..j).map(|k| a[j * n + k].powi(2)).sum();
        let pivot = a[j * n + j] - before;
        if pivot.is_nan() || pivot <= 1e-10 * a[j * n + j] {
            return false;
        }
        let root = pivot.sqrt();
        for i in j + 1..n {
            let sum: f64 = (0..j).map(|k| a[i * n + k] * a[j * n + k]).sum();
            a[i * n + j] = (a[i * n + j] - sum) / root;
        }
        a[j * n + j] = root;
    }
    for i in 0..n {
        let sum: f64 = (0..i).map(|k| a[i * n + k] * b[k]).sum();
        b[i] = (b[i] - sum) / a[i * n + i];
    }
    for i in (0..n).rev() {
        let sum: f64 = (i + 1..n).map(|k| a[k * n + i] * b[k]).sum();
        b[i] = (b[i] - sum) / a[i * n + i];
    }
    true
}

/// A phase difference `ψ_a - ψ_b` with its weight, at one pixel.
#[derive(Clone, Copy)]
struct Observation {
    pair: (usize, usize),
    phase: f64,
    weight: f64,
}

impl Observation {
    fn residual(&self, series: &[f64]) -> f64 {
        self.phase - (series[self.pair.0] - series[self.pair.1])
    }
}

/// Phase at each date relative to the first, by weighted least squares.
fn series(
    n: usize,
    observations: &[Observation],
    extra: impl Fn(usize) -> f64,
) -> Option<Vec<f64>> {
    let m = n - 1;
    let (mut a, mut b) = (vec![0.0; m * m], vec![0.0; m]);
    for (k, o) in observations.iter().enumerate() {
        let w = o.weight * extra(k);
        // The first date is fixed at 0.
        for (date, sign) in [(o.pair.0, 1.0), (o.pair.1, -1.0)] {
            if date > 0 {
                a[(date - 1) * m + date - 1] += w;
                b[date - 1] += sign * w * o.phase;
            }
        }
        if o.pair.0 > 0 && o.pair.1 > 0 {
            let (i, j) = (o.pair.0 - 1, o.pair.1 - 1);
            a[i * m + j] -= w;
            a[j * m + i] -= w;
        }
    }
    solve(&mut a, &mut b).then(|| [vec![0.0], b].concat())
}

/// Corrects observations that are off by whole cycles. Sums of magnitudes instead of squares are
/// made small, so that a minority of wrong ones stands out. Returns how many there were.
fn repair(n: usize, observations: &mut [Observation], first: &[f64]) -> usize {
    let mut theta = first.to_vec();
    for _ in 0..15 {
        let size: Vec<f64> = observations
            .iter()
            .map(|o| 1.0 / (o.residual(&theta).abs() + 0.05))
            .collect();
        match series(n, observations, |k| size[k]) {
            Some(next) => theta = next,
            None => return 0,
        }
    }
    let mut count = 0;
    for o in observations {
        let cycles = (o.residual(&theta) / TAU).round();
        if cycles != 0.0 {
            o.phase -= TAU * cycles;
            count += 1;
        }
    }
    count
}

/// Least squares for `values = c₀ + c₁ days + c₂ per_metre`, the last only with `heights`.
/// Returns the coefficients and the variances of c₁ and c₂ for unit variance of the values.
fn line(
    days: &[f64],
    per_metre: &[f64],
    values: &[f64],
    heights: bool,
) -> Option<([f64; 3], [f64; 2])> {
    let terms = if heights { 3 } else { 2 };
    // Scaled, for numbers of the order of 1.
    let scale = |v: &[f64]| v.iter().fold(0.0f64, |a, b| a.max(b.abs())).max(1e-12);
    let (day, metre) = (scale(days), scale(per_metre));
    let row = |k: usize| [1.0, days[k] / day, per_metre[k] / metre];
    let mut normal = vec![0.0; terms * terms];
    let mut right = vec![0.0; terms];
    for (k, v) in values.iter().enumerate() {
        let r = row(k);
        for i in 0..terms {
            right[i] += r[i] * v;
            for j in 0..terms {
                normal[i * terms + j] += r[i] * r[j];
            }
        }
    }
    let mut variances = [0.0; 2];
    for (i, variance) in variances.iter_mut().enumerate().take(terms - 1) {
        let mut unit = vec![0.0; terms];
        unit[i + 1] = 1.0;
        solve(&mut normal.clone(), &mut unit).then_some(())?;
        *variance = unit[i + 1];
    }
    solve(&mut normal, &mut right).then_some(())?;
    let height = if heights { right[2] / metre } else { 0.0 };
    Some((
        [right[0], right[1] / day, height],
        [variances[0] / day.powi(2), variances[1] / metre.powi(2)],
    ))
}

/// Standard errors of the velocity, mm per year, and of the height, m, for a phase noise of
/// 1 rad at each date. `None` if dates and baselines do not determine them: too few dates, no
/// baselines, or baselines that grow in step with time.
pub fn precision(
    days: &[f64],
    per_metre: &[f64],
    wavelength: f64,
    heights: bool,
) -> Option<(f64, f64)> {
    let (_, variances) = line(days, per_metre, &vec![0.0; days.len()], heights)?;
    let speed = variances[0].sqrt() * millimetres(wavelength) * YEAR;
    Some((speed, variances[1].sqrt()))
}

/// Displacement towards the radar for one radian of the phase of an image.
fn millimetres(wavelength: f64) -> f64 {
    1e3 * wavelength / (4.0 * PI)
}

/// Solves for each pixel.
///
/// # Panics
/// If there are fewer than two dates, or the sizes do not fit together.
pub fn invert(stack: &Stack, options: Options) -> Solution {
    let (dates, pairs) = (stack.days.len(), stack.pairs);
    assert!(dates >= 2 && stack.per_metre.len() == dates);
    assert!(stack.phase.len() == pairs.len() && stack.coherence.len() == pairs.len());
    let pixels = stack.per_metre[0].len();
    let all = [stack.phase, stack.coherence, stack.per_metre];
    assert!(all.iter().flat_map(|s| s.iter()).all(|v| v.len() == pixels));
    let scale = millimetres(stack.wavelength);
    struct Pixel {
        velocity: f64,
        error: f64,
        height: f64,
        coherence: f64,
        displacement: Vec<f64>,
        repaired: usize,
    }
    /// Why a pixel has no result.
    enum Failure {
        Unconnected,
        Nothing,
    }
    let solve_pixel = |i: usize| -> Result<Pixel, Failure> {
        let mut observations: Vec<Observation> = (pairs.iter().enumerate())
            .filter(|(k, _)| stack.phase[*k][i].is_finite())
            .map(|(k, &pair)| {
                let c = f64::from(stack.coherence[k][i]).clamp(0.05, 0.98).powi(2);
                Observation {
                    pair,
                    phase: stack.phase[k][i].into(),
                    weight: c / (1.0 - c),
                }
            })
            .collect();
        if observations.is_empty() {
            return Err(Failure::Nothing);
        }
        let connected = groups(dates, observations.iter().map(|o| o.pair));
        if connected.iter().any(|&g| g != 0) {
            return Err(Failure::Unconnected);
        }
        let mut theta = series(dates, &observations, |_| 1.0).ok_or(Failure::Unconnected)?;
        let mut repaired = 0;
        let far = |theta: &[f64]| observations.iter().any(|o| o.residual(theta).abs() > 1.0);
        if options.repair && far(&theta) {
            repaired = repair(dates, &mut observations, &theta);
            if repaired > 0 {
                theta = series(dates, &observations, |_| 1.0).ok_or(Failure::Unconnected)?;
            }
        }
        let turns = observations
            .iter()
            .map(|o| Complex64::cis(o.residual(&theta)));
        let coherence = turns.sum::<Complex64>().norm() / observations.len() as f64;
        let k: Vec<f64> = stack.per_metre.iter().map(|v| v[i].into()).collect();
        let fitted = line(stack.days, &k, &theta, options.heights);
        let ([constant, rate, height], variances) =
            fitted.unwrap_or(([f64::NAN; 3], [f64::NAN; 2]));
        let squares: f64 = (theta.iter().enumerate())
            .map(|(d, t)| (t - constant - rate * stack.days[d] - height * k[d]).powi(2))
            .sum();
        let free = dates as f64 - if options.heights { 3.0 } else { 2.0 };
        let known = if height.is_finite() { height } else { 0.0 };
        Ok(Pixel {
            velocity: scale * rate * YEAR,
            error: scale * (squares / free * variances[0]).sqrt() * YEAR,
            height: if options.heights { height } else { f64::NAN },
            coherence,
            displacement: (theta.iter().zip(&k))
                .map(|(t, k)| scale * (t - k * known))
                .collect(),
            repaired,
        })
    };
    let results: Vec<Result<Pixel, Failure>> =
        (0..pixels).into_par_iter().map(solve_pixel).collect();
    let map = |f: &dyn Fn(&Pixel) -> f64| -> Vec<f32> {
        let values = results
            .iter()
            .map(|r| r.as_ref().map_or(f64::NAN, f) as f32);
        values.collect()
    };
    let solved = results.iter().flatten().count();
    Solution {
        velocity: map(&|p| p.velocity),
        velocity_error: map(&|p| {
            if p.error.is_finite() {
                p.error
            } else {
                f64::NAN
            }
        }),
        height: map(&|p| p.height),
        temporal_coherence: map(&|p| p.coherence),
        displacement: (0..dates).map(|d| map(&|p| p.displacement[d])).collect(),
        solved,
        unconnected: (results.iter())
            .filter(|r| matches!(r, Err(Failure::Unconnected)))
            .count(),
        repaired: results.iter().flatten().map(|p| p.repaired).sum(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const DAYS: [f64; 7] = [0.0, 12.0, 24.0, 36.0, 60.0, 72.0, 84.0];
    const BASELINES: [f64; 7] = [0.0, 180.0, -120.0, 60.0, -200.0, 240.0, 20.0];

    #[test]
    fn network_respects_both_limits() {
        let pairs = network(&DAYS, &BASELINES, 24.0, 290.0);
        assert!(pairs.contains(&(0, 1)) && pairs.contains(&(3, 4)));
        // 300 m, and 36 days.
        assert!(!pairs.contains(&(1, 2)) && !pairs.contains(&(0, 3)));
        assert!(pairs.iter().all(|(a, b)| a < b));
        let groups_of = |pairs: &[(usize, usize)]| groups(7, pairs.iter().copied());
        assert!(
            groups_of(&network(&DAYS, &BASELINES, 24.0, 1e9))
                .iter()
                .all(|&g| g == 0)
        );
        assert_eq!(
            groups_of(&[(0, 1), (2, 3), (1, 2), (5, 6)]),
            [0, 0, 0, 0, 4, 5, 5]
        );
    }

    /// Phases of all pairs of one pixel that moves at `speed` mm per year, with a step, on
    /// ground `height` above the model.
    fn stack(
        pairs: &[(usize, usize)],
        speed: f64,
        height: f64,
        disturb: impl Fn(usize) -> f64,
    ) -> (Vec<Vec<f32>>, Vec<Vec<f32>>, Vec<f64>) {
        let wavelength = 0.24;
        let truth: Vec<f64> = DAYS.iter().map(|d| speed * d / YEAR).collect();
        let k: Vec<f64> = BASELINES.iter().map(|b| b * 1.1e-4).collect();
        let psi = |d: usize| truth[d] / millimetres(wavelength) + k[d] * height;
        let phase = (pairs.iter().enumerate())
            .map(|(i, &(a, b))| vec![(psi(a) - psi(b) + disturb(i)) as f32])
            .collect();
        (phase, k.iter().map(|&k| vec![k as f32]).collect(), truth)
    }

    #[test]
    fn time_series_velocity_and_height_come_back() {
        let pairs = network(&DAYS, &BASELINES, 36.0, 1e9);
        let coherence = vec![vec![0.8f32]; pairs.len()];
        let solve = |phase: &[Vec<f32>], k: &[Vec<f32>], repair| {
            let stack = Stack {
                days: &DAYS,
                pairs: &pairs,
                phase,
                coherence: &coherence,
                per_metre: k,
                wavelength: 0.24,
            };
            invert(
                &stack,
                Options {
                    heights: true,
                    repair,
                },
            )
        };
        let (phase, k, truth) = stack(&pairs, -37.0, 14.0, |_| 0.0);
        let s = solve(&phase, &k, true);
        assert!((s.velocity[0] + 37.0).abs() < 1e-2, "{:?}", s.velocity);
        assert!((s.height[0] - 14.0).abs() < 1e-2, "{:?}", s.height);
        assert!((s.temporal_coherence[0] - 1.0).abs() < 1e-6);
        assert_eq!((s.solved, s.repaired), (1, 0));
        for (d, t) in s.displacement.iter().zip(&truth) {
            assert!((f64::from(d[0]) - t).abs() < 1e-2);
        }

        // Whole cycles in two pairs are found, by the closure and by the inversion.
        let (phase, k, _) = stack(&pairs, -37.0, 14.0, |i| match i {
            2 => TAU,
            7 => -TAU,
            _ => 0.0,
        });
        let all = triplets(&pairs);
        assert!(all.len() > 5);
        let wrong = |t: &Triplet| closure(t.map(|i| &phase[i][..])).wrong;
        let hit = |t: &Triplet| t.contains(&2) != t.contains(&7);
        assert!(all.iter().all(|t| wrong(t) == usize::from(hit(t))));
        let bad = solve(&phase, &k, false);
        let good = solve(&phase, &k, true);
        println!("{} without repair, {}", bad.velocity[0], good.velocity[0]);
        assert_eq!(good.repaired, 2);
        assert!((good.velocity[0] + 37.0).abs() < 1e-2);
        assert!(bad.temporal_coherence[0] < 0.95 && (bad.velocity[0] + 37.0).abs() > 1.0);

        // Without the pairs of one date there is no result, and nothing invented.
        let mut phase = phase;
        for (v, pair) in phase.iter_mut().zip(&pairs) {
            if pair.0 == 6 || pair.1 == 6 {
                v[0] = f32::NAN;
            }
        }
        let s = solve(&phase, &k, true);
        assert_eq!((s.solved, s.unconnected), (0, 1));
        assert!(s.velocity[0].is_nan());
    }

    #[test]
    fn what_cannot_be_told_apart_is_reported() {
        let k: Vec<f64> = BASELINES.iter().map(|b| b * 1.1e-4).collect();
        let (speed, height) = precision(&DAYS, &k, 0.24, true).unwrap();
        println!("{speed:.1} mm/yr and {height:.1} m per rad");
        assert!(speed > 50.0 && height > 10.0);
        // Baselines that grow with time look like motion.
        let k: Vec<f64> = DAYS.iter().map(|d| d * 1e-4).collect();
        assert_eq!(precision(&DAYS, &k, 0.24, true), None);
        assert!(precision(&DAYS, &k, 0.24, false).is_some());
        assert_eq!(precision(&DAYS, &[0.0; 7], 0.24, true), None);
    }
}
