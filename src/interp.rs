//! Range interpolation.

use num_complex::{Complex32, Complex64};

use crate::math::{bessel_i0, sinc};

/// Number of kernel rows per sample interval. Blending two neighbouring rows
/// linearly leaves an error of about 1e-7, the resolution of the `f32` samples.
const PHASES: usize = 2048;

/// Kaiser-windowed sinc interpolator.
///
/// The default has 32 taps and β = 8. For a signal oversampled by 1.2 its worst error,
/// at the band edge, is 1.5e-4 (-77 dB). With 8 taps and β = 2.5 it is 0.17,
/// too coarse for a reference.
#[derive(Debug, Clone)]
pub struct SincInterpolator {
    taps: usize,
    /// `PHASES + 1` rows of `taps` weights, for fractional offsets 0 to 1.
    weights: Vec<f64>,
}

impl Default for SincInterpolator {
    fn default() -> Self {
        Self::new(32, 8.0)
    }
}

impl SincInterpolator {
    /// # Panics
    /// If `taps` is zero or odd.
    pub fn new(taps: usize, kaiser_beta: f64) -> Self {
        assert!(
            taps > 0 && taps.is_multiple_of(2),
            "taps must be even and non-zero"
        );
        let half = (taps / 2) as f64;
        let weights = (0..=PHASES)
            .flat_map(|phase| {
                let fraction = phase as f64 / PHASES as f64;
                (0..taps).map(move |k| {
                    // Distance from the tap to the interpolated position.
                    let d = fraction + (half - 1.0) - k as f64;
                    let window_arg = (1.0 - (d / half).powi(2)).max(0.0).sqrt();
                    sinc(d) * bessel_i0(kaiser_beta * window_arg) / bessel_i0(kaiser_beta)
                })
            })
            .collect();
        Self { taps, weights }
    }

    pub fn taps(&self) -> usize {
        self.taps
    }

    /// Kernel table with `rows` rows per sample interval instead of the internal one:
    /// `rows + 1` rows of [`Self::taps`] weights, for fractional offsets 0 to 1.
    ///
    /// # Panics
    /// If `rows` does not divide 2048.
    pub fn table(&self, rows: usize) -> Vec<f64> {
        assert!(rows > 0 && PHASES.is_multiple_of(rows));
        self.weights
            .chunks(self.taps)
            .step_by(PHASES / rows)
            .flatten()
            .copied()
            .collect()
    }

    /// Largest error for a tone of unit amplitude at the band edge of a signal
    /// oversampled by `oversampling`.
    pub fn band_edge_error(&self, oversampling: f64) -> f64 {
        let omega = std::f64::consts::PI / oversampling;
        let samples: Vec<Complex32> = (0..2 * self.taps + 40)
            .map(|i| {
                let v = Complex64::cis(omega * i as f64);
                Complex32::new(v.re as f32, v.im as f32)
            })
            .collect();
        (0..1000)
            .map(|i| self.taps as f64 + f64::from(i) * 0.0317)
            .filter_map(|x| {
                Some((self.interpolate(&samples, x)? - Complex64::cis(omega * x)).norm())
            })
            .fold(0.0, f64::max)
    }

    /// Value of `samples` at the fractional index `x`, or `None` if the kernel
    /// does not lie entirely within the samples.
    pub fn interpolate(&self, samples: &[Complex32], x: f64) -> Option<Complex64> {
        let base = x.floor();
        let first = base - (self.taps / 2 - 1) as f64;
        if first < 0.0 || first + self.taps as f64 > samples.len() as f64 {
            return None;
        }
        let samples = &samples[first as usize..][..self.taps];

        let phase = (x - base) * PHASES as f64;
        // `x - base` can round up to 1; stay on the last pair of rows then.
        let row = (phase as usize).min(PHASES - 1);
        let blend = phase - row as f64;
        let rows = &self.weights[row * self.taps..][..2 * self.taps];
        let (lower, upper) = rows.split_at(self.taps);

        let mut sum = Complex64::ZERO;
        for ((s, &a), &b) in samples.iter().zip(lower).zip(upper) {
            let w = a + blend * (b - a);
            sum.re += w * f64::from(s.re);
            sum.im += w * f64::from(s.im);
        }
        Some(sum)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_kernel_is_accurate_up_to_the_band_edge() {
        let error = SincInterpolator::default().band_edge_error(1.2);
        println!("band-edge error, 32 taps: {error:.2e}");
        println!(
            "band-edge error, 8 taps: {:.2e}",
            SincInterpolator::new(8, 2.5).band_edge_error(1.2)
        );
        assert!(error < 2e-4, "{error}");
    }

    #[test]
    fn integer_positions_return_the_samples() {
        let samples: Vec<Complex32> = (0..40).map(|i| Complex32::new(i as f32, -1.0)).collect();
        let v = SincInterpolator::default()
            .interpolate(&samples, 20.0)
            .unwrap();
        assert!((v - Complex64::new(20.0, -1.0)).norm() < 1e-12);
    }

    #[test]
    fn positions_without_full_support_give_none() {
        let samples = [Complex32::ONE; 40];
        let interp = SincInterpolator::default();
        // Taps run from floor(x) - 15 to floor(x) + 16.
        assert!(interp.interpolate(&samples, 14.99).is_none());
        assert!(interp.interpolate(&samples, 15.0).is_some());
        assert!(interp.interpolate(&samples, 23.99).is_some());
        assert!(interp.interpolate(&samples, 24.0).is_none());
        assert!(interp.interpolate(&samples, -1e9).is_none());
    }
}
