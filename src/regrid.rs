//! Pulses at regular intervals and without gaps, estimated from those recorded.
//!
//! NISAR varies the interval between pulses, and cannot receive while it transmits, so each
//! pulse lacks some stretches of range, elsewhere in each. This estimates what a radar with
//! constant intervals and no gaps would have recorded. It is the method that NISAR's RSLC
//! products are made with (`azimuthPresumming: BLU` in their metadata; `resample` in isce3's
//! `focus.py` and `getPresumWeights` in `isce3/focus/Presum.icc`), after Villano et al.,
//! "Staggered SAR" (2013). `docs/gaps.md` has the reasons for it, and what it does.
//!
//! # Estimate
//!
//! Along the track, the raw echoes at one delay are a stationary random process, whose spectrum
//! around the Doppler centroid is the two-way power pattern of the antenna. For a uniformly
//! illuminated antenna of length `L` that is `sinc⁴`, and the autocorrelation is a piecewise
//! cubic function that vanishes beyond the time `L / v` in which the radar flies its own length
//! ([`Autocorrelation`]). The best linear estimate of the echo at `t` from
//! those at `t_j`, without noise, is
//!
//! `ŝ(t) = Σ_j w_j s(t_j) exp(-j 2π f_D (t_j - t))`,  `Σ_j R(t_i - t_j) w_j = R(t - t_i)`,
//!
//! with the centroid `f_D` at `t` and the range of the sample. The sum goes over the pulses
//! within `L / v` that recorded the sample: up to seven of NISAR's. Where a pulse was sent at
//! `t`, it is returned as it is. In a gap the estimate is too small on average, by what cannot
//! be known.
//!
//! This is done for each sample of the *raw* data, where a gap has sharp ends. After range
//! compression every gap would be as wide as the pulse is long, and partial. In 1.6 ms an echo
//! moves by at most 0.3 m in range, a small part of a sample.
//!
//! # Why this is right for back-projection, too
//!
//! A pixel is a linear function of the pulses, `Σ_k h(t_k) s(t_k)`. The best linear estimate of
//! a linear function is that function of the best estimates, so filling the pulses first is as
//! good as finding optimal weights for each pixel. Those would be `Σ_k h(t_k) w_kj` for
//! recorded pulse `j`: they depend on the pixel, the pulse, and which part of the chirp was
//! lost.

use std::{f64::consts::TAU, ops::Range};

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;

/// Length of the antenna of NISAR's L-band radar, m: `nominal_antenna_size` in isce3's
/// `share/nisar/defaults/focus.yaml`, and in the run configuration of RSLC products.
pub const NISAR_ANTENNA_LENGTH: f64 = 12.0;

/// Autocorrelation along the track of the echoes of an antenna with the two-way power pattern
/// `sinc⁴`, relative to the Doppler centroid: isce3's `AzimuthKernel`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Autocorrelation {
    /// Beyond this time it is zero, s.
    pub reach: f64,
}

impl Autocorrelation {
    /// For an antenna `length` m long that moves with `speed` m/s.
    pub fn new(length: f64, speed: f64) -> Self {
        Self {
            reach: length / speed,
        }
    }

    /// At the time difference `t`, s; 1 at 0.
    pub fn value(&self, t: f64) -> f64 {
        let x = (2.0 * t / self.reach).abs();
        if x > 2.0 {
            0.0
        } else if x < 1.0 {
            x * x * (0.75 * x - 1.5) + 1.0
        } else {
            x * (x * (-0.25 * x + 1.5) - 3.0) + 2.0
        }
    }

    /// Weights of samples at `times` in the best estimate of that at `t`.
    pub fn weights(&self, times: &[f64], t: f64) -> Vec<f64> {
        let n = times.len();
        // Cholesky decomposition of the matrix of the correlations, `l` its lower half.
        let mut l = vec![0.0; n * n];
        let mut w: Vec<f64> = times.iter().map(|&s| self.value(t - s)).collect();
        for i in 0..n {
            for j in 0..=i {
                let known: f64 = (0..j).map(|k| l[i * n + k] * l[j * n + k]).sum();
                let rest = self.value(times[i] - times[j]) - known;
                l[i * n + j] = if i > j {
                    rest * l[j * n + j]
                } else if rest > 1e-9 {
                    // The reciprocal, which is what is needed.
                    1.0 / rest.sqrt()
                } else {
                    // The same as others, so it tells nothing new.
                    0.0
                };
            }
            let known: f64 = (0..i).map(|k| l[i * n + k] * w[k]).sum();
            w[i] = (w[i] - known) * l[i * n + i];
        }
        for i in (0..n).rev() {
            let known: f64 = (i + 1..n).map(|k| l[k * n + i] * w[k]).sum();
            w[i] = (w[i] - known) * l[i * n + i];
        }
        w
    }
}

/// Pulses, sorted by their `times`, within `reach` of `t`.
pub fn neighbours(times: &[f64], t: f64, reach: f64) -> Range<usize> {
    let first = times.partition_point(|&s| s < t - reach);
    first..times.partition_point(|&s| s <= t + reach).max(first)
}

/// Samples over which the phase of the Doppler centroid is taken to be linear in range.
const PIECE: usize = 64;

/// One recorded pulse, to estimate others from.
#[derive(Debug, Clone, Copy)]
pub struct Recorded<'a> {
    pub time: f64,
    pub samples: &'a [Complex32],
    /// As [`crate::rangecomp::RawData::invalid`]: sorted and disjoint.
    pub invalid: &'a [Range<usize>],
}

/// Estimates the raw echoes `out` of a pulse sent at `t` from the pulses `from`, which are to
/// be the [`neighbours`] of `t` in order of time. `doppler` is the centroid at each sample, Hz.
///
/// Returns the samples of which no pulse knows anything, sorted and disjoint. They are zero.
///
/// # Panics
/// If the pulses have other lengths than `out`, or there are more than 64.
pub fn estimate(
    correlation: Autocorrelation,
    t: f64,
    from: &[Recorded],
    doppler: &(dyn Fn(usize) -> f64 + Sync),
    out: &mut [Complex32],
) -> Vec<Range<usize>> {
    let len = out.len();
    assert!(from.iter().all(|p| p.samples.len() == len) && from.len() <= 64);
    // Between these, the same pulses are valid.
    let ends = (from.iter()).flat_map(|p| p.invalid.iter().flat_map(|r| [r.start, r.end]));
    let mut ends: Vec<usize> = ends.chain([0, len]).filter(|&e| e <= len).collect();
    ends.sort_unstable();
    ends.dedup();

    let mut known: Vec<(u64, Vec<f64>)> = Vec::new();
    let mut unknown: Vec<Range<usize>> = Vec::new();
    let mut sums = [Complex64::ZERO; PIECE];
    for ends in ends.windows(2) {
        let part = ends[0]..ends[1];
        let mut mask = 0u64;
        for (j, pulse) in from.iter().enumerate() {
            let valid = !pulse.invalid.iter().any(|r| r.contains(&part.start));
            mask |= u64::from(valid) << j;
        }
        if !known.iter().any(|k| k.0 == mask) {
            let valid = (0..from.len()).filter(|j| mask >> j & 1 == 1);
            let times: Vec<f64> = valid.map(|j| from[j].time).collect();
            known.push((mask, correlation.weights(&times, t)));
        }
        let weights = &known.iter().find(|k| k.0 == mask).expect("just added").1;
        if weights.iter().all(|&w| w == 0.0) {
            out[part.clone()].fill(Complex32::ZERO);
            match unknown.last_mut() {
                Some(last) if last.end == part.start => last.end = part.end,
                _ => unknown.push(part),
            }
            continue;
        }
        for start in part.clone().step_by(PIECE) {
            let piece = start..(start + PIECE).min(part.end);
            let sums = &mut sums[..piece.len()];
            sums.fill(Complex64::ZERO);
            let centroid = doppler(start);
            let slope = (doppler(start + PIECE) - centroid) / PIECE as f64;
            let valid = (0..from.len()).filter(|j| mask >> j & 1 == 1);
            for (j, &weight) in valid.zip(weights) {
                let angle = -TAU * (from[j].time - t);
                let mut phasor = Complex64::from_polar(weight, angle * centroid);
                let step = Complex64::cis(angle * slope);
                for (sum, v) in sums.iter_mut().zip(&from[j].samples[piece.clone()]) {
                    *sum += phasor * Complex64::new(v.re.into(), v.im.into());
                    phasor *= step;
                }
            }
            for (o, sum) in out[piece].iter_mut().zip(sums) {
                *o = Complex32::new(sum.re as f32, sum.im as f32);
            }
        }
    }
    unknown
}

/// [`estimate`] for all of the `times`, each with its autocorrelation. `recorded(n)` gives
/// pulse `n` of those sent at `sent`, in ascending order, and `doppler(t, i)` the centroid at a
/// time and sample, Hz. The result holds `len` samples for each pulse, and tells which are
/// unknown.
pub fn resample<'a>(
    times: &[(f64, Autocorrelation)],
    len: usize,
    sent: &[f64],
    recorded: &(dyn Fn(usize) -> Recorded<'a> + Sync),
    doppler: &(dyn Fn(f64, usize) -> f64 + Sync),
) -> (Vec<Complex32>, Vec<Vec<Range<usize>>>) {
    let mut out = vec![Complex32::ZERO; times.len() * len];
    let unknown = out
        .par_chunks_mut(len.max(1))
        .zip(times)
        .map(|(row, &(t, correlation))| {
            let from = neighbours(sent, t, correlation.reach);
            let from: Vec<Recorded> = from.map(recorded).collect();
            estimate(correlation, t, &from, &|i| doppler(t, i), row)
        })
        .collect();
    (out, unknown)
}

#[cfg(test)]
#[allow(clippy::single_range_in_vec_init)] // Lists of gaps are meant.
mod tests {
    use super::*;

    const NISAR: Autocorrelation = Autocorrelation {
        reach: 12.0 / 7570.0,
    };

    fn times() -> Vec<f64> {
        let dither = |n: usize| 1.0 + 0.4 * ((n * 7919) as f64 * 0.618_034).fract() - 0.2;
        let mut t = 0.0;
        let step = |n| {
            t += dither(n) / 1910.0;
            t
        };
        (0..40).map(step).collect()
    }

    #[test]
    fn autocorrelation_is_the_transform_of_the_pattern() {
        // Of the angle of the antenna's first null in two units: f reach / 2.
        let sinc = |x: f64| {
            if x == 0.0 {
                1.0
            } else {
                (0.5 * TAU * x).sin() / (0.5 * TAU * x)
            }
        };
        let density = |x: f64| sinc(x).powi(4);
        const STEP: f64 = 1e-3;
        let integral = |lag: f64| -> f64 {
            let term = |i: i32| {
                let x = f64::from(i) * STEP;
                density(x) * (TAU * 2.0 * x * lag).cos()
            };
            (-20000..=20000).map(term).sum::<f64>() * STEP
        };
        for share in [0.0, 0.1, 0.4, 0.5, 0.7, 0.95, 1.0, 1.2] {
            let expected = integral(share) / integral(0.0);
            let value = NISAR.value(share * NISAR.reach);
            assert!(
                (value - expected).abs() < 1e-6,
                "{share}: {value} {expected}"
            );
        }
    }

    /// The weights make the error uncorrelated with everything known, which is what
    /// makes them the best.
    #[test]
    fn weights_are_the_best() {
        let all = times();
        for (gap, t) in [(None, 0.01), (Some(18), all[18]), (Some(20), 0.0106)] {
            let near = neighbours(&all, t, NISAR.reach).filter(|&n| Some(n) != gap);
            let used: Vec<f64> = near.map(|n| all[n]).collect();
            assert!((4..=8).contains(&used.len()), "{}", used.len());
            let w = NISAR.weights(&used, t);
            for &a in &used {
                let estimated: f64 = used
                    .iter()
                    .zip(&w)
                    .map(|(b, w)| w * NISAR.value(a - b))
                    .sum();
                assert!((estimated - NISAR.value(a - t)).abs() < 1e-12);
            }
        }
        // What was recorded stays as it is; the same pulse twice does no harm.
        let w = NISAR.weights(&all[3..8], all[5]);
        let expected = [0.0, 0.0, 1.0, 0.0, 0.0];
        assert!(w.iter().zip(expected).all(|(a, b)| (a - b).abs() < 1e-9));
        let w = NISAR.weights(&[0.0, 0.0], 0.0);
        assert!((w[0] + w[1] - 1.0).abs() < 1e-12);
        assert_eq!(NISAR.weights(&[], 0.0), []);
    }

    /// A tone at the Doppler centroid, which changes with range, is restored, gaps
    /// included; what no pulse saw is reported.
    #[test]
    fn a_tone_is_restored() {
        const LEN: usize = 300;
        let sent = times();
        let centroid = |i: usize| 900.0 + 0.3 * i as f64;
        let row = |t: f64| -> Vec<Complex32> {
            let value = |i| Complex64::cis(TAU * centroid(i) * t + 0.01 * i as f64);
            (0..LEN)
                .map(value)
                .map(|v| Complex32::new(v.re as f32, v.im as f32))
                .collect()
        };
        let mut rows: Vec<Vec<Complex32>> = sent.iter().map(|&t| row(t)).collect();
        // Moves by 30 samples per pulse, so no two neighbours lack the same.
        let gaps: Vec<Vec<Range<usize>>> = (0..rows.len())
            .map(|n| vec![(n * 30) % 200..(n * 30) % 200 + 30, 290..LEN])
            .collect();
        for (row, gaps) in rows.iter_mut().zip(&gaps) {
            for gap in gaps {
                row[gap.clone()].fill(Complex32::new(9.0, -9.0));
            }
        }
        let recorded = |n: usize| Recorded {
            time: sent[n],
            samples: &rows[n],
            invalid: &gaps[n],
        };
        let out: Vec<(f64, Autocorrelation)> =
            (10..30).map(|k| (k as f64 / 1910.0, NISAR)).collect();
        let (data, unknown) = resample(&out, LEN, &sent, &recorded, &|_, i| centroid(i));
        for ((k, (t, _)), unknown) in out.iter().enumerate().zip(&unknown) {
            assert_eq!(unknown[..], [290..LEN]);
            for (i, (a, b)) in data[k * LEN..][..LEN].iter().zip(row(*t)).enumerate() {
                if i >= 290 {
                    assert_eq!(*a, Complex32::ZERO);
                    continue;
                }
                // Smaller in gaps, where not all can be known.
                let ratio = a / b;
                assert!(ratio.im.abs() < 1e-3, "{i}: {ratio}");
                assert!((0.8..1.05).contains(&ratio.re), "{i}: {ratio}");
            }
        }
        // Too far from everything.
        let (data, unknown) = resample(&[(1.0, NISAR)], LEN, &sent, &recorded, &|_, _| 0.0);
        assert_eq!(unknown, [[0..LEN]]);
        assert!(data.iter().all(|v| *v == Complex32::ZERO));
    }
}
