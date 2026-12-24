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
//! # Stop-and-go approximation
//!
//! As in [`crate::sim`], the platform stands still at its pulse position from
//! transmission to reception. In particular the range, and so the delay and the
//! phase, is constant over the pulse, and there is no Doppler shift within it.

use std::f64::consts::PI;

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;

use crate::{
    geometry::{SPEED_OF_LIGHT, Trajectory},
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

/// Simulates the raw echoes of `targets` as recorded in `window`.
///
/// Echoes, or parts of them, outside the window are lost.
pub fn simulate_raw(
    trajectory: &Trajectory,
    targets: &[PointTarget],
    window: ReceiveWindow,
    config: &RawSimConfig,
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
                let range = trajectory.positions()[n].distance(target.position);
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
