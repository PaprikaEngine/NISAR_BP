//! Point-target simulator producing raw (uncompressed) chirp echoes, the input
//! of [`crate::rangecomp`].
//!
//! For each pulse, a target of amplitude `a` at range `R` contributes
//! `a · weight · p(t - 2R/c) · exp(-j 4π R / λ)` at fast time `t`, where `p` is
//! the baseband [`Chirp`]. The chirp is evaluated analytically at the exact
//! delay; nothing is rounded to a sample. There is no range-dependent
//! attenuation and no noise, and the samples are not band-limited before
//! sampling, so what little of the chirp's spectrum lies beyond the sampling
//! rate aliases.
//!
//! # Timing
//!
//! As in [`crate::sim`], [`simulate_raw`] is stop-and-go and [`simulate_raw_with`]
//! can solve for the true delay of each pulse. In both the delay is that of the
//! centre of the pulse for all of it: there is no Doppler shift `f_D` within the
//! pulse. In reality that shifts the compressed echo by `f_D / K` for a chirp rate
//! `K`: by 0.12 m in range at the edges of the aperture (f_D = ±0.6 kHz) for 20 MHz
//! and 25 µs. The phase at the true delay is not affected.

use std::f64::consts::PI;

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;

use crate::{
    geometry::{SPEED_OF_LIGHT, Timing, Trajectory},
    rangecomp::{Chirp, RawData, ReceiveWindow},
    sim::{AzimuthPattern, PointTarget, RangeWindow, SimConfig},
};

/// Signal model of the raw simulator. The sampling is in [`ReceiveWindow`].
#[derive(Debug, Clone, PartialEq)]
pub struct RawSimConfig {
    /// Carrier wavelength, m.
    pub wavelength: f64,
    pub chirp: Chirp,
    pub pattern: AzimuthPattern,
}

/// Simulates the raw echoes of `targets` as recorded in `window`, stop-and-go.
///
/// Echoes, or parts of them, outside the window are lost.
pub fn simulate_raw(
    trajectory: &Trajectory,
    targets: &[PointTarget],
    window: ReceiveWindow,
    config: &RawSimConfig,
) -> RawData {
    simulate_raw_with(trajectory, targets, window, config, Timing::StopAndGo)
}

/// [`simulate_raw`] with a choice of [`Timing`]. The range `R` of an echo is half
/// the distance the pulse travels, `c τ / 2`.
pub fn simulate_raw_with(
    trajectory: &Trajectory,
    targets: &[PointTarget],
    window: ReceiveWindow,
    config: &RawSimConfig,
    timing: Timing,
) -> RawData {
    // Only the antenna pattern of the range-compressed simulator is needed.
    let antenna = SimConfig {
        wavelength: config.wavelength,
        bandwidth: config.chirp.bandwidth,
        window: RangeWindow::Rectangular,
        pattern: config.pattern,
    };
    let mut samples = vec![Complex32::ZERO; trajectory.len() * window.len];
    samples
        .par_chunks_mut(window.len)
        .enumerate()
        .for_each(|(n, pulse)| {
            let mut sum = vec![Complex64::ZERO; window.len];
            for target in targets {
                let range = trajectory.two_way_range(n, target.position, timing);
                let weight = antenna.pattern_weight(trajectory, n, target.position);
                let phase = -4.0 * PI * range / config.wavelength;
                let echo = target.amplitude * weight * Complex64::cis(phase);
                let delay = 2.0 * range / SPEED_OF_LIGHT;
                // Samples that can lie within the pulse, one spare at each end.
                let index = |t: f64| (t - window.start) * window.sample_rate;
                let half = 0.5 * config.chirp.duration;
                let first = (index(delay - half).floor().max(0.0) as usize).min(window.len);
                let end = (index(delay + half).ceil() + 1.0).max(0.0) as usize;
                for (i, s) in sum.iter_mut().enumerate().take(end).skip(first) {
                    *s += echo * config.chirp.value(window.time(i) - delay);
                }
            }
            for (out, s) in pulse.iter_mut().zip(sum) {
                *out = Complex32::new(s.re as f32, s.im as f32);
            }
        });
    RawData::new(samples, window, config.wavelength)
}
