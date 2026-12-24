//! Range interpolation.
//!
//! A [`SincInterpolator`] turns the samples of a pulse into its value anywhere in
//! between. For data at the sampling rate of the receiver, 1.2 times the bandwidth,
//! this takes a long kernel: 32 taps for an error of 1.5e-4 at the band edge.
//!
//! # Upsampling first
//!
//! [`Interpolation::Upsampled`] does most of the work once per pulse instead of once
//! per pixel and pulse. Range compression ends with an inverse FFT, and one of
//! `factor` times the length gives samples as many times finer
//! ([`crate::rangecomp::Compressor::upsampling`]). Between those a kernel of 4 to 8 taps
//! is enough. As in gridding, or the non-uniform FFT, the kernel is not a sinc but
//! the Kaiser-Bessel function
//!
//! `φ(d) = I0(β sqrt(1 - (2 d / W)²)) / I0(β)`, `|d| <= W / 2`,
//!
//! whose transform `Φ(f) = W sinh(z) / (z I0(β))`, `z² = β² - (π W f)²`, falls off
//! faster than that of any windowed sinc of the length. It does not have a flat
//! passband, but as the spectrum is at hand while upsampling, it is divided by `Φ`
//! there. What remains are the images of the band around multiples of the new
//! sampling rate, whose amplitude falls like `exp(-π W sqrt(1 - 1 / factor))` for
//! the best `β`. That is so even at the ends of the *whole* band of the receiver, not
//! only of the chirp. The largest error of any tone, by [`Interpolation::tone_error`]:
//!
//! | factor, taps | in the chirp's band (1 / 1.2) | in that of the receiver |
//! |---|---|---|
//! | none, 32 | 1.5e-4 | 1 |
//! | none, 16 | 1.0e-2 | 1 |
//! | 2, 4 | 9e-4 | 1.5e-3 |
//! | 2, 6 | 1.0e-5 | 1.4e-5 |
//! | 4, 4 | 1.8e-4 | 1.8e-4 |
//! | 4, 6 | 9e-7 | 1.0e-6 |
//! | 8, 2 | 4e-2 | 4e-2 |

use num_complex::{Complex32, Complex64};

use crate::math::{bessel_i0, sinc};

/// Number of kernel rows per sample interval. Blending two neighbouring rows
/// linearly leaves an error of about 1e-7, the resolution of the `f32` samples.
const PHASES: usize = 2048;

/// Interpolator with a tabulated kernel: a Kaiser-windowed sinc ([`Self::new`]), or
/// the kernel for upsampled data ([`Interpolation::kernel`]).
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

    /// The Kaiser-Bessel function; see the module docs. It is not an interpolator on
    /// its own.
    fn kaiser_bessel(taps: usize, beta: f64) -> Self {
        assert!(taps > 0 && taps.is_multiple_of(2));
        let half = (taps / 2) as f64;
        let weights = (0..=PHASES)
            .flat_map(|phase| {
                let fraction = phase as f64 / PHASES as f64;
                (0..taps).map(move |k| {
                    let d = fraction + (half - 1.0) - k as f64;
                    let root = (1.0 - (d / half).powi(2)).max(0.0).sqrt();
                    bessel_i0(beta * root) / bessel_i0(beta)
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

    /// The kernel as polynomials, if it has at most 8 taps and is smooth enough for them
    /// to be accurate to [`POLYNOMIAL_TOLERANCE`]. The kernels for upsampled data are.
    pub(crate) fn polynomials(&self) -> Option<KernelPolynomials> {
        let taps = self.taps;
        if taps > 8 {
            return None;
        }
        let weight = |phase: usize, k: usize| self.weights[phase * taps + k];
        // Tap `k` and its mirror image are functions of u and -u, u = fraction - 1/2.
        let parts = |offset: usize, k: usize| {
            let (after, before) = (
                weight(PHASES / 2 + offset, k),
                weight(PHASES / 2 - offset, k),
            );
            (0.5 * (after + before), 0.5 * (after - before))
        };
        let u = |offset: usize| offset as f64 / PHASES as f64;
        // Interpolates between the Chebyshev nodes of v = u², in [0, 1/4].
        let nodes: [usize; 4] = std::array::from_fn(|i| {
            let x = (std::f64::consts::PI * (i as f64 + 0.5) / 4.0).cos();
            ((0.125 * (1.0 + x)).sqrt() * PHASES as f64).round() as usize
        });
        let mut found = KernelPolynomials::default();
        for k in 0..taps / 2 {
            let even = cubic_through(nodes.map(|n| (u(n).powi(2), parts(n, k).0)));
            let odd = cubic_through(nodes.map(|n| (u(n).powi(2), parts(n, k).1 / u(n))));
            for power in 0..4 {
                found.even[power][k] = even[power] as f32;
                found.odd[power][k] = odd[power] as f32;
            }
        }
        let accurate = (0..=PHASES).all(|phase| {
            let weights = found.weights(phase as f64 / PHASES as f64, taps);
            let errors = weights
                .iter()
                .enumerate()
                .map(|(k, w)| w - weight(phase, k));
            errors.fold(0.0, |a: f64, e| a.max(e.abs())) < POLYNOMIAL_TOLERANCE
        });
        accurate.then_some(found)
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

/// Accepted error of the weights from polynomials: that of the `f32` table of the
/// Vulkan back-projector.
const POLYNOMIAL_TOLERANCE: f64 = 2e-6;

/// A symmetric kernel of up to 8 taps as polynomials of `u = fraction - 1/2`. The weights
/// of tap `k` and of its mirror image `taps - 1 - k` are `E + O` and `E - O`, with
/// `E = Σ even[p][k] u^2p` and `O = u Σ odd[p][k] u^2p`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct KernelPolynomials {
    pub even: [[f32; 4]; 4],
    pub odd: [[f32; 4]; 4],
}

impl KernelPolynomials {
    fn weights(&self, fraction: f64, taps: usize) -> Vec<f64> {
        let u = fraction - 0.5;
        let value = |of: &[[f32; 4]; 4], k: usize| {
            let terms = of.iter().rev();
            terms.fold(0.0, |sum, c| sum * u * u + f64::from(c[k]))
        };
        let mut weights = vec![0.0; taps];
        for k in 0..taps / 2 {
            let (even, odd) = (value(&self.even, k), u * value(&self.odd, k));
            weights[k] = even + odd;
            weights[taps - 1 - k] = even - odd;
        }
        weights
    }
}

/// Coefficients, constant first, of the cubic through four points.
fn cubic_through(points: [(f64, f64); 4]) -> [f64; 4] {
    let mut sum = [0.0; 4];
    for (i, &(x, y)) in points.iter().enumerate() {
        // The Lagrange polynomial of this point, multiplied out.
        let mut basis = [1.0, 0.0, 0.0, 0.0];
        let mut scale = y;
        for (j, &(other, _)) in points.iter().enumerate() {
            if i != j {
                for power in (0..4).rev() {
                    let lower = if power > 0 { basis[power - 1] } else { 0.0 };
                    basis[power] = lower - other * basis[power];
                }
                scale /= x - other;
            }
        }
        for (s, b) in sum.iter_mut().zip(basis) {
            *s += scale * b;
        }
    }
    sum
}

/// How to get the values between the range samples; see the module docs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Interpolation {
    /// Straight from the samples, with a Kaiser-windowed sinc (β = `taps` / 4).
    Sinc { taps: usize },
    /// The samples are first made `factor` times finer.
    Upsampled { factor: usize, taps: usize },
}

impl Interpolation {
    /// The one all others are measured against, [`SincInterpolator::default`].
    pub const REFERENCE: Self = Self::Sinc { taps: 32 };

    /// The default: an error a tenth of that of the reference, with a fifth of the taps.
    pub const DEFAULT: Self = Self::Upsampled { factor: 2, taps: 6 };

    /// Whether the numbers are in the supported range: 4 to 64 taps for a sinc, 2 to
    /// 16 and a factor of 2 to 16 after upsampling, all taps even.
    pub fn is_valid(&self) -> bool {
        match *self {
            Self::Sinc { taps } => (4..=64).contains(&taps) && taps.is_multiple_of(2),
            Self::Upsampled { factor, taps } => {
                (2..=16).contains(&factor) && (2..=16).contains(&taps) && taps.is_multiple_of(2)
            }
        }
    }

    /// Samples per sample of the receiver.
    pub fn factor(&self) -> usize {
        match *self {
            Self::Sinc { .. } => 1,
            Self::Upsampled { factor, .. } => factor,
        }
    }

    pub fn taps(&self) -> usize {
        match *self {
            Self::Sinc { taps } | Self::Upsampled { taps, .. } => taps,
        }
    }

    /// Shape parameter of the Kaiser-Bessel kernel that is best for a band that fills
    /// the spectrum before upsampling (Beatty et al., IEEE Trans. Med. Imaging 24
    /// (2005) 799, eq. 5).
    fn beta(factor: usize, taps: usize) -> f64 {
        let (factor, taps) = (factor as f64, taps as f64);
        std::f64::consts::PI * ((taps / factor * (factor - 0.5)).powi(2) - 0.8).sqrt()
    }

    /// Kernel for the back-projectors. It fits only samples with [`Self::correction`].
    ///
    /// # Panics
    /// If the numbers are not valid ([`Self::is_valid`]).
    pub fn kernel(&self) -> SincInterpolator {
        assert!(self.is_valid(), "unsupported interpolation {self:?}");
        match *self {
            Self::Sinc { taps } => SincInterpolator::new(taps, taps as f64 / 4.0),
            Self::Upsampled { factor, taps } => {
                SincInterpolator::kaiser_bessel(taps, Self::beta(factor, taps))
            }
        }
    }

    /// What the spectrum has to be multiplied by for the kernel to have a gain of 1, at
    /// the frequency `f` in cycles per sample *before* upsampling.
    pub fn correction(&self, f: f64) -> f64 {
        let Self::Upsampled { factor, taps } = *self else {
            return 1.0;
        };
        let beta = Self::beta(factor, taps);
        let width = taps as f64;
        // Real throughout the band for all valid factors but 2 taps.
        let z2 = beta * beta - (std::f64::consts::PI * width * f / factor as f64).powi(2);
        let ratio = if z2 > 1e-12 {
            let z = z2.sqrt();
            z.sinh() / z
        } else {
            sinc((-z2).max(0.0).sqrt() / std::f64::consts::PI)
        };
        bessel_i0(beta) / (width * ratio)
    }

    /// Largest error for a tone of unit amplitude at `f` cycles per sample of the
    /// receiver, `|f| <= 1/2`, upsampled exactly.
    pub fn tone_error(&self, f: f64) -> f64 {
        let kernel = self.kernel();
        let per_sample = 2.0 * std::f64::consts::PI * f / self.factor() as f64;
        let gain = self.correction(f);
        let samples: Vec<Complex32> = (0..2 * kernel.taps + 40)
            .map(|i| {
                let v = Complex64::cis(per_sample * i as f64) * gain;
                Complex32::new(v.re as f32, v.im as f32)
            })
            .collect();
        (0..1000)
            .map(|i| kernel.taps as f64 + f64::from(i) * 0.0317)
            .filter_map(|x| {
                let exact = Complex64::cis(per_sample * x);
                Some((kernel.interpolate(&samples, x)? - exact).norm())
            })
            .fold(0.0, f64::max)
    }
}

impl Default for Interpolation {
    fn default() -> Self {
        Self::DEFAULT
    }
}

impl std::fmt::Display for Interpolation {
    /// As parsed: `32`, or `2x6` for a factor of 2 and 6 taps.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Sinc { taps } => write!(f, "{taps}"),
            Self::Upsampled { factor, taps } => write!(f, "{factor}x{taps}"),
        }
    }
}

impl std::str::FromStr for Interpolation {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, String> {
        let number = |v: &str| v.parse().ok();
        let parsed = match s.split_once('x') {
            None => number(s).map(|taps| Self::Sinc { taps }),
            Some((factor, taps)) => number(factor)
                .zip(number(taps))
                .map(|(factor, taps)| Self::Upsampled { factor, taps }),
        };
        parsed.filter(Self::is_valid).ok_or_else(|| {
            format!(
                "{s}: expected <taps>, even, 4 to 64, or <factor>x<taps>, 2 to 16 times 2 to 16 \
                 taps, even"
            )
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn upsampling_makes_short_kernels_accurate() {
        let chirp = 0.5 / 1.2;
        println!("interpolation: error at the edge of the chirp's band, of the receiver's band");
        let errors = |text: &str| {
            let interpolation: Interpolation = text.parse().unwrap();
            assert_eq!(interpolation.to_string(), text);
            // The error need not be largest at the very edge.
            let up_to = |limit: f64| {
                let of = |i: i32| interpolation.tone_error(limit * f64::from(i) / 40.0);
                (-40..=40).map(of).fold(0.0, f64::max)
            };
            let (inner, outer) = (up_to(chirp), up_to(0.5));
            println!("{text:>5}: {inner:.1e}, {outer:.1e}");
            (inner, outer)
        };
        for text in [
            "8", "16", "2x2", "3x2", "4x2", "8x2", "16x2", "3x4", "4x4", "8x4", "4x6",
        ] {
            errors(text);
        }
        assert!(errors("32").0 < 2e-4);
        assert!(errors("2x4").1 < 2e-3);
        assert!(errors("2x6").1 < 2e-5);
        assert!(errors("2x8").1 < 2e-6);
    }

    #[test]
    fn kernels_for_upsampled_data_are_polynomials() {
        for text in ["2x2", "2x4", "2x6", "2x8", "3x4", "4x4", "4x6", "8x4"] {
            let kernel = text.parse::<Interpolation>().unwrap().kernel();
            assert!(kernel.polynomials().is_some(), "{text}");
        }
        // Too long, and too sharp.
        assert!(SincInterpolator::default().polynomials().is_none());
        assert!(SincInterpolator::new(4, 20.0).polynomials().is_none());
        let cubic = cubic_through([0.0, 1.0, 2.0, 4.0].map(|x| (x, 3.0 - x + 0.5 * x * x * x)));
        for (a, b) in cubic.into_iter().zip([3.0, -1.0, 0.0, 0.5]) {
            assert!((a - b).abs() < 1e-12);
        }
    }

    #[test]
    fn interpolations_that_make_no_sense_are_refused() {
        for text in ["", "7", "2", "66", "1x4", "2x5", "17x4", "2x", "x4", "axb"] {
            assert!(text.parse::<Interpolation>().is_err(), "{text}");
        }
    }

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
