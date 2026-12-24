//! Point-target simulator producing range-compressed, basebanded pulses.
//!
//! # Timing
//!
//! [`simulate`] computes each echo as if the platform stood still at its pulse
//! position from transmission to reception ("stop-and-go"). In reality it moves
//! some 45 m during the ~6 ms round trip. [`simulate_with`] can take that into
//! account, exactly; see [`Trajectory::two_way_range`]. The back-projector has to
//! be told to do so as well, see [`crate::aperture`].

use std::f64::consts::PI;

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;

use crate::{
    data::{RangeAxis, RangeCompressedData},
    geometry::{SPEED_OF_LIGHT, Timing, Trajectory, Vec3},
    math::sinc,
    params::RadarParams,
};

/// Ideal point scatterer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PointTarget {
    pub position: Vec3,
    /// Complex amplitude, i.e. including the target's own phase.
    pub amplitude: Complex64,
}

impl PointTarget {
    /// Target of amplitude 1 and phase 0.
    pub fn unit(position: Vec3) -> Self {
        Self {
            position,
            amplitude: Complex64::ONE,
        }
    }
}

/// Weighting of the range spectrum over the bandwidth, or of the azimuth aperture
/// over the processed beam ([`crate::aperture::Beam`]).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum RangeWindow {
    /// Flat spectrum: a pure sinc response.
    #[default]
    Rectangular,
    /// `alpha + (1 - alpha) cos(2π f / B)`: 0.54 for Hamming, 0.5 for Hann.
    RaisedCosine { alpha: f64 },
}

impl RangeWindow {
    /// Weight at `x` bandwidths from the middle of the spectrum, `|x| <= 1/2`.
    pub fn weight(self, x: f64) -> f64 {
        match self {
            Self::Rectangular => 1.0,
            Self::RaisedCosine { alpha } => alpha + (1.0 - alpha) * (2.0 * PI * x).cos(),
        }
    }

    /// Range response at `x` resolution cells (`c / 2B`) from the peak, which is 1.
    pub fn response(self, x: f64) -> f64 {
        match self {
            Self::Rectangular => sinc(x),
            Self::RaisedCosine { alpha } => {
                sinc(x) + (1.0 - alpha) / (2.0 * alpha) * (sinc(x - 1.0) + sinc(x + 1.0))
            }
        }
    }
}

/// Two-way azimuth antenna pattern, as an amplitude weight.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum AzimuthPattern {
    /// Every pulse sees every target equally.
    #[default]
    Isotropic,
    /// Uniformly illuminated aperture used for both transmission and reception,
    /// pointing broadside: `sinc²(length · sin(squint) / λ)`.
    UniformAperture { length: f64 },
}

/// Signal model of the simulator.
#[derive(Debug, Clone, PartialEq)]
pub struct SimConfig {
    /// Carrier wavelength, m.
    pub wavelength: f64,
    /// Range bandwidth, Hz.
    pub bandwidth: f64,
    pub window: RangeWindow,
    pub pattern: AzimuthPattern,
}

impl SimConfig {
    /// Unweighted range response and no antenna pattern.
    pub fn new(params: &RadarParams) -> Self {
        Self {
            wavelength: params.wavelength(),
            bandwidth: params.range_bandwidth,
            window: RangeWindow::default(),
            pattern: AzimuthPattern::default(),
        }
    }

    /// Antenna weight for `target` at pulse `n`.
    pub fn pattern_weight(&self, trajectory: &Trajectory, n: usize, target: Vec3) -> f64 {
        match self.pattern {
            AzimuthPattern::Isotropic => 1.0,
            AzimuthPattern::UniformAperture { length } => {
                let line_of_sight = (target - trajectory.positions()[n]).normalized();
                let sin_squint = line_of_sight.dot(trajectory.velocity(n).normalized());
                sinc(length * sin_squint / self.wavelength).powi(2)
            }
        }
    }
}

/// Simulates the range-compressed echoes of `targets`, stop-and-go.
///
/// A target of amplitude `a` at range `R` contributes
/// `a · weight · response(r - R) · exp(-j 4π R / λ)` at range `r`. There is no
/// range-dependent attenuation and no noise.
pub fn simulate(
    trajectory: &Trajectory,
    targets: &[PointTarget],
    range_axis: RangeAxis,
    config: &SimConfig,
) -> RangeCompressedData {
    simulate_with(trajectory, targets, range_axis, config, Timing::StopAndGo)
}

/// [`simulate`] with a choice of [`Timing`]. The range `R` of an echo is half the
/// distance the pulse travels, `c τ / 2`.
pub fn simulate_with(
    trajectory: &Trajectory,
    targets: &[PointTarget],
    range_axis: RangeAxis,
    config: &SimConfig,
    timing: Timing,
) -> RangeCompressedData {
    let cells_per_metre = 2.0 * config.bandwidth / SPEED_OF_LIGHT;
    let mut samples = vec![Complex32::ZERO; trajectory.len() * range_axis.len];
    samples
        .par_chunks_mut(range_axis.len)
        .enumerate()
        .for_each(|(n, pulse)| {
            let echoes: Vec<(f64, Complex64)> = targets
                .iter()
                .map(|target| {
                    let range = trajectory.two_way_range(n, target.position, timing);
                    let weight = config.pattern_weight(trajectory, n, target.position);
                    let phase = -4.0 * PI * range / config.wavelength;
                    (range, target.amplitude * weight * Complex64::cis(phase))
                })
                .collect();
            for (i, sample) in pulse.iter_mut().enumerate() {
                let r = range_axis.range(i);
                let sum: Complex64 = echoes
                    .iter()
                    .map(|&(range, echo)| {
                        echo * config.window.response((r - range) * cells_per_metre)
                    })
                    .sum();
                *sample = Complex32::new(sum.re as f32, sum.im as f32);
            }
        });
    RangeCompressedData::new(samples, range_axis, config.wavelength)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One pulse from the origin and a target at a range of exactly 500 m.
    fn single_echo(wavelength: f64) -> RangeCompressedData {
        let trajectory = Trajectory::new(vec![0.0], vec![Vec3::ZERO]);
        let target = PointTarget::unit(Vec3::new(300.0, 0.0, -400.0));
        let axis = RangeAxis {
            start: 400.0,
            spacing: 5.0,
            len: 41,
        };
        let config = SimConfig {
            wavelength,
            ..SimConfig::new(&RadarParams::default())
        };
        simulate(&trajectory, &[target], axis, &config)
    }

    #[test]
    fn echo_has_the_expected_delay_and_phase() {
        // 2R / λ = 1000 / 0.32 = 3125 cycles: phase 0.
        let whole = single_echo(0.32).pulse(0)[20];
        assert!((whole - Complex32::ONE).norm() < 1e-6, "{whole}");
        // 2R / λ = 1000 / 0.8 + 1/4 cycles more: phase -90°.
        let quarter = single_echo(1000.0 / 1250.25).pulse(0)[20];
        assert!((quarter + Complex32::I).norm() < 1e-6, "{quarter}");
        // sinc response 25 m = 25 / 7.4948 cells away from the peak.
        let side = single_echo(0.32).pulse(0)[25];
        let expected = sinc(25.0 * 40e6 / SPEED_OF_LIGHT) as f32;
        assert!((side - Complex32::from(expected)).norm() < 1e-6, "{side}");
    }

    #[test]
    fn raised_cosine_response_is_normalised_and_has_low_sidelobes() {
        let hamming = RangeWindow::RaisedCosine { alpha: 0.54 };
        assert!((hamming.response(0.0) - 1.0).abs() < 1e-15);
        let sidelobe = (200..2000)
            .map(|i| hamming.response(i as f64 * 0.01).abs())
            .fold(0.0, f64::max);
        assert!(20.0 * sidelobe.log10() < -40.0);
    }

    #[test]
    fn antenna_pattern_falls_to_its_half_beamwidth_value() {
        let config = SimConfig {
            wavelength: 0.24,
            bandwidth: 20e6,
            window: RangeWindow::Rectangular,
            pattern: AzimuthPattern::UniformAperture { length: 12.0 },
        };
        let trajectory = Trajectory::straight_line(Vec3::ZERO, Vec3::new(100.0, 0.0, 0.0), 10.0, 3);
        let at_squint = |s: f64| Vec3::new(s, (1.0 - s * s).sqrt(), 0.0) * 1000.0;
        let weight = |s| config.pattern_weight(&trajectory, 1, at_squint(s));
        assert!((weight(0.0) - 1.0).abs() < 1e-12);
        // Half of λ / L off broadside: sinc²(1/2) = 4 / π².
        assert!((weight(0.01) - 4.0 / (PI * PI)).abs() < 1e-9);
        assert!(weight(0.02) < 1e-12);
    }
}
