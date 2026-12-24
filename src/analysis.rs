//! Impulse-response analysis of a focused point target.
//!
//! The measurements work on 1-D *magnitude* profiles through the peak, one per
//! image axis ([`measure_profile`]). [`measure_point_target`] makes those
//! profiles by back-projecting directly onto finely spaced pixels, because the
//! complex image cannot be upsampled (see the phase note on
//! [`crate::image::ComplexImage`]).
//!
//! # Definitions
//!
//! - **Width**: distance between the two half-power (-3.01 dB) points around the
//!   peak.
//! - **Main lobe**: from the first minimum on one side of the peak to the first
//!   minimum on the other (null to null).
//! - **Integration extent**: the peak ± [`ISLR_EXTENT`] (10) times half the
//!   null-to-null width. For an unweighted sinc that is ±10 resolution cells.
//! - **PSLR**: highest sidelobe power within the extent over the peak power, dB.
//! - **ISLR**: energy within the extent but outside the main lobe over the energy
//!   of the main lobe, dB. An unweighted sinc gives -10.16 dB (an unlimited
//!   extent would give -9.68 dB).

use std::{error::Error, fmt};

use num_complex::Complex64;

use crate::{
    aperture::Beam,
    bp_cpu::backproject,
    data::RangeCompressedData,
    geometry::{SPEED_OF_LIGHT, Trajectory, Vec3},
    grid::GroundPatch,
    interp::SincInterpolator,
    sim::RangeWindow,
};

/// Half-length of the PSLR/ISLR integration extent, in half main-lobe widths.
pub const ISLR_EXTENT: f64 = 10.0;

/// Measured response along one axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxisResponse {
    /// Refined peak position, m.
    pub peak: f64,
    /// -3 dB width, m.
    pub width: f64,
    /// Peak sidelobe ratio, dB.
    pub pslr_db: f64,
    /// Integrated sidelobe ratio, dB.
    pub islr_db: f64,
}

/// Measured response of a point target along both ground axes.
///
/// Peak positions are local coordinates of the ground patch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ImpulseResponse {
    pub along: AxisResponse,
    pub cross: AxisResponse,
}

impl fmt::Display for ImpulseResponse {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(
            f,
            "{:<6} {:>10} {:>11} {:>10} {:>10}",
            "axis", "peak (m)", "-3 dB (m)", "PSLR (dB)", "ISLR (dB)"
        )?;
        for (name, r) in [("along", self.along), ("cross", self.cross)] {
            writeln!(
                f,
                "{name:<6} {:>10.3} {:>11.3} {:>10.2} {:>10.2}",
                r.peak, r.width, r.pslr_db, r.islr_db
            )?;
        }
        Ok(())
    }
}

/// Why a profile could not be measured.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AnalysisError {
    /// There is no positive peak with a minimum on both sides of it.
    NoMainLobe,
    /// The profile ends before the integration extent does.
    TooShort,
}

impl fmt::Display for AnalysisError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoMainLobe => "profile has no main lobe bounded by minima",
            Self::TooShort => "profile is shorter than the sidelobe integration extent",
        })
    }
}

impl Error for AnalysisError {}

/// Vertex of the parabola through samples `i - 1`, `i`, `i + 1`: position in
/// samples and value. `i` must not be an end of `p`.
fn vertex(p: &[f64], i: usize) -> (f64, f64) {
    let (l, c, r) = (p[i - 1], p[i], p[i + 1]);
    let curvature = l - 2.0 * c + r;
    if curvature == 0.0 {
        return (i as f64, c);
    }
    let offset = 0.5 * (l - r) / curvature;
    (i as f64 + offset, c - 0.25 * (l - r) * offset)
}

/// Integral from `a` to `b` (in samples) of the piecewise linear function `p`.
fn integrate(p: &[f64], a: f64, b: f64) -> f64 {
    (a.floor() as usize..b.ceil() as usize)
        .map(|i| {
            let lo = a.max(i as f64);
            let hi = b.min(i as f64 + 1.0);
            let middle = 0.5 * (lo + hi) - i as f64;
            (hi - lo) * (p[i] + (p[i + 1] - p[i]) * middle)
        })
        .sum()
}

/// Measures the response in `magnitude`, a cut through the peak sampled every
/// `spacing` metres. The largest sample is taken as the target. The returned
/// peak position is relative to sample 0. See the module docs for definitions.
///
/// The accuracy relies on fine sampling, some tens of samples per main lobe.
pub fn measure_profile(magnitude: &[f64], spacing: f64) -> Result<AxisResponse, AnalysisError> {
    let power: Vec<f64> = magnitude.iter().map(|&m| m * m).collect();
    let n = power.len();
    let top = (0..n)
        .max_by(|&a, &b| power[a].total_cmp(&power[b]))
        .ok_or(AnalysisError::NoMainLobe)?;
    if top == 0 || top + 1 == n || power[top] <= 0.0 {
        return Err(AnalysisError::NoMainLobe);
    }
    let (peak, peak_power) = vertex(&power, top);

    // First minimum on each side.
    let mut left = top;
    while left > 0 && power[left - 1] < power[left] {
        left -= 1;
    }
    let mut right = top;
    while right + 1 < n && power[right + 1] < power[right] {
        right += 1;
    }
    if left == 0 || right + 1 == n {
        return Err(AnalysisError::NoMainLobe);
    }
    let (null_left, _) = vertex(&power, left);
    let (null_right, _) = vertex(&power, right);

    // Half-power crossings, interpolated linearly.
    let half = 0.5 * peak_power;
    let crossing = |inside: usize, outside: usize| {
        let t = (power[inside] - half) / (power[inside] - power[outside]);
        inside as f64 + t * (outside as f64 - inside as f64)
    };
    let below_left = (left..top).rev().find(|&i| power[i] < half);
    let below_right = (top + 1..=right).find(|&i| power[i] < half);
    let (Some(l), Some(r)) = (below_left, below_right) else {
        return Err(AnalysisError::NoMainLobe);
    };
    let width = crossing(r - 1, r) - crossing(l + 1, l);

    let reach = ISLR_EXTENT * 0.5 * (null_right - null_left);
    let (start, end) = (peak - reach, peak + reach);
    if start < 0.0 || end > (n - 1) as f64 {
        return Err(AnalysisError::TooShort);
    }
    let sidelobe = (start.ceil() as usize..=end.floor() as usize)
        .filter(|&i| i < left || i > right)
        .map(|i| {
            let is_maximum =
                i > 0 && i + 1 < n && power[i] >= power[i - 1] && power[i] >= power[i + 1];
            if is_maximum {
                vertex(&power, i).1
            } else {
                power[i]
            }
        })
        .fold(0.0, f64::max);
    let main = integrate(&power, null_left, null_right);
    let total = integrate(&power, start, end);

    Ok(AxisResponse {
        peak: peak * spacing,
        width: width * spacing,
        pslr_db: 10.0 * (sidelobe / peak_power).log10(),
        islr_db: 10.0 * ((total - main) / main).log10(),
    })
}

/// Theoretical response of a range window, with lengths in resolution cells.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IdealResponse {
    /// -3 dB width.
    pub width: f64,
    /// Distance from the peak to the first null.
    pub first_null: f64,
    pub pslr_db: f64,
    pub islr_db: f64,
}

impl IdealResponse {
    /// Measures the analytic [`RangeWindow::response`], by the same definitions
    /// as for images. [`RangeWindow::Rectangular`] is also the along-track
    /// response of a uniformly weighted aperture.
    ///
    /// # Panics
    /// If the window's first null is more than 4 cells from the peak.
    pub fn of(window: RangeWindow) -> Self {
        const STEP: f64 = 0.002;
        const HALF: i32 = 22_000; // 44 cells.
        let magnitude: Vec<f64> = (-HALF..=HALF)
            .map(|i| window.response(f64::from(i) * STEP).abs())
            .collect();
        let measured = measure_profile(&magnitude, STEP).expect("window response has a main lobe");
        let first_null = (1..HALF as usize)
            .map(|i| HALF as usize + i)
            .find(|&i| magnitude[i + 1] > magnitude[i])
            .map(|i| (i - HALF as usize) as f64 * STEP)
            .expect("window response has a null");
        Self {
            width: measured.width,
            first_null,
            pslr_db: measured.pslr_db,
            islr_db: measured.islr_db,
        }
    }
}

/// Resolution cells of a point target, from the acquisition geometry.
///
/// A cell is the peak-to-first-null distance of the unweighted response.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ResolutionCells {
    /// Along-track, `λ / (2 Δk)`, m, where `Δk` is the change over the aperture of
    /// `∂R/∂along` (the angular extent of the aperture as seen along the ground).
    pub along: f64,
    /// Cross-track, `c / (2 B)` over `∂R/∂cross`, m.
    pub cross: f64,
    /// Mean `∂R/∂cross`: the sine of the incidence angle at broadside.
    pub sin_incidence: f64,
}

impl ResolutionCells {
    /// Cells at local coordinates `target = (along, cross)` of `patch`, for equal
    /// weight on every pulse of `trajectory`.
    ///
    /// # Panics
    /// If the trajectory has fewer than two pulses.
    pub fn new(
        trajectory: &Trajectory,
        patch: &GroundPatch,
        target: (f64, f64),
        wavelength: f64,
        bandwidth: f64,
    ) -> Self {
        let weights = vec![1.0; trajectory.len()];
        Self::weighted(trajectory, patch, target, wavelength, bandwidth, &weights)
    }

    /// Cells for the pulses that `beam` selects for the target, from wherever these
    /// are on the trajectory. The window of the beam does not matter here: it
    /// changes the response but not the cell.
    ///
    /// # Panics
    /// As [`Beam::weights`], and if no pulse is selected.
    pub fn for_beam(
        trajectory: &Trajectory,
        patch: &GroundPatch,
        target: (f64, f64),
        wavelength: f64,
        bandwidth: f64,
        beam: &Beam,
    ) -> Self {
        let x = patch.point(target.0, target.1);
        let shares = beam
            .with_window(RangeWindow::Rectangular)
            .weights(trajectory, x);
        Self::weighted(trajectory, patch, target, wavelength, bandwidth, &shares)
    }

    /// `shares` says how much of the interval around each pulse is in the aperture.
    fn weighted(
        trajectory: &Trajectory,
        patch: &GroundPatch,
        target: (f64, f64),
        wavelength: f64,
        bandwidth: f64,
        shares: &[f64],
    ) -> Self {
        assert!(
            trajectory.len() >= 2,
            "an aperture needs at least two pulses"
        );
        // Derivative of the range by central difference over ±1 m.
        let (a, c) = target;
        let gradient = |position: Vec3, da: f64, dc: f64| {
            0.5 * (position.distance(patch.point(a + da, c + dc))
                - position.distance(patch.point(a - da, c - dc)))
        };
        let positions = trajectory.positions();
        let used = |n: &usize| shares[*n] > 0.0;
        let first = (0..positions.len()).find(used).expect("no pulse is used");
        let last = (0..positions.len()).rfind(used).expect("no pulse is used");
        assert!(last > first, "an aperture needs at least two pulses");
        let total: f64 = shares[first..=last].iter().sum();
        // Each pulse stands for one pulse interval, or its share of that, hence
        // N / (N - 1) for N whole ones.
        let delta_k = (gradient(positions[last], 1.0, 0.0) - gradient(positions[first], 1.0, 0.0))
            .abs()
            * total
            / (last - first) as f64;
        let sin_incidence = positions
            .iter()
            .zip(shares)
            .filter(|(_, share)| **share > 0.0)
            .map(|(&p, share)| share * gradient(p, 0.0, 1.0))
            .sum::<f64>()
            / total;
        Self {
            along: wavelength / (2.0 * delta_k),
            cross: SPEED_OF_LIGHT / (2.0 * bandwidth) / sin_incidence,
            sin_incidence,
        }
    }
}

/// Sampling of one cut, centred on the target.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CutSpec {
    /// Distance covered on each side of the centre, m.
    pub half_length: f64,
    /// Pixel spacing, m.
    pub spacing: f64,
}

impl CutSpec {
    /// Suitable cut for a response expected to have its first null `first_null`
    /// metres from the peak: 50 samples in that distance, and a length 10 % more
    /// than the integration extent.
    pub fn for_first_null(first_null: f64) -> Self {
        Self {
            half_length: 1.1 * ISLR_EXTENT * first_null,
            spacing: first_null / 50.0,
        }
    }

    /// Offsets of the pixels from the centre, m.
    pub fn offsets(self) -> impl Iterator<Item = f64> {
        let n = (self.half_length / self.spacing).ceil() as i64;
        (-n..=n).map(move |i| i as f64 * self.spacing)
    }

    /// The first and last offset, and zero, for sizing a range axis.
    pub fn extremes(self) -> [f64; 3] {
        let n = (self.half_length / self.spacing).ceil();
        [-n * self.spacing, 0.0, n * self.spacing]
    }
}

/// Back-projects a cut along each ground axis through a point target and
/// measures them.
///
/// `nominal = (along, cross)` must lie within the main lobe of the target. Each
/// cut is taken through the peak position found by the other.
///
/// The range axis of `data` must cover both cuts with room for the interpolation
/// kernel, as the back-projector silently leaves out pulses that do not.
pub fn measure_point_target(
    data: &RangeCompressedData,
    positions: &[Vec3],
    patch: &GroundPatch,
    nominal: (f64, f64),
    along: CutSpec,
    cross: CutSpec,
) -> Result<ImpulseResponse, AnalysisError> {
    let interpolator = SincInterpolator::default();
    measure_point_target_with(
        |pixels| Ok(backproject(data, positions, pixels, &interpolator)),
        patch,
        nominal,
        along,
        cross,
    )
}

/// [`measure_point_target`] with any back-projector: `focus` returns the image at
/// the pixels it is given.
pub fn measure_point_target_with<E: From<AnalysisError>>(
    focus: impl Fn(&[Vec3]) -> Result<Vec<Complex64>, E>,
    patch: &GroundPatch,
    nominal: (f64, f64),
    along: CutSpec,
    cross: CutSpec,
) -> Result<ImpulseResponse, E> {
    let cut = |spec: CutSpec, centre: f64, point: &dyn Fn(f64) -> Vec3| {
        let pixels: Vec<Vec3> = spec.offsets().map(|d| point(centre + d)).collect();
        let magnitude: Vec<f64> = focus(&pixels)?.iter().map(|v| v.norm()).collect();
        let start = centre + spec.offsets().next().expect("cut has pixels");
        let response = measure_profile(&magnitude, spec.spacing)?;
        Ok::<_, E>(AxisResponse {
            peak: start + response.peak,
            ..response
        })
    };
    let (mut a, mut c) = nominal;
    let mut pass = || {
        let along_response = cut(along, a, &|x| patch.point(x, c))?;
        a = along_response.peak;
        let cross_response = cut(cross, c, &|x| patch.point(a, x))?;
        c = cross_response.peak;
        Ok::<_, E>(ImpulseResponse {
            along: along_response,
            cross: cross_response,
        })
    };
    // The first pass centres the cuts, the second measures.
    pass()?;
    pass()
}

/// Difference between an image and a reference with the same pixels.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ImageDifference {
    /// Phase difference at the peak of the reference, rad.
    pub peak_phase: f64,
    /// Relative magnitude difference at the peak of the reference.
    pub peak_magnitude: f64,
    /// Largest absolute phase difference over the bright pixels, rad.
    pub max_phase: f64,
    /// Largest absolute relative magnitude difference over the bright pixels.
    pub max_magnitude: f64,
    /// Largest complex difference over all pixels, relative to the peak.
    pub max_error: f64,
    /// Number of bright pixels.
    pub bright: usize,
}

impl ImageDifference {
    /// Amplitude relative to the peak from which a pixel counts as bright: -20 dB.
    /// This takes in the main lobe but for the surroundings of its nulls, where
    /// phase means nothing, and the first sidelobes.
    pub const BRIGHT: f64 = 0.1;

    /// # Panics
    /// If the lengths differ or there are no pixels.
    pub fn new(image: &[Complex64], reference: &[Complex64]) -> Self {
        assert_eq!(image.len(), reference.len());
        let peak = (0..reference.len())
            .max_by(|&a, &b| reference[a].norm().total_cmp(&reference[b].norm()))
            .expect("image is empty");
        let top = reference[peak].norm();
        let phase = |i: usize| (image[i] * reference[i].conj()).arg();
        let magnitude = |i: usize| image[i].norm() / reference[i].norm() - 1.0;
        // Unlike `f64::max`, this does not lose NaNs.
        let max = |a: f64, b: f64| if b <= a { a } else { b };
        let bright: Vec<usize> = (0..reference.len())
            .filter(|&i| reference[i].norm() >= Self::BRIGHT * top)
            .collect();
        Self {
            peak_phase: phase(peak),
            peak_magnitude: magnitude(peak),
            max_phase: bright.iter().map(|&i| phase(i).abs()).fold(0.0, max),
            max_magnitude: bright.iter().map(|&i| magnitude(i).abs()).fold(0.0, max),
            max_error: image
                .iter()
                .zip(reference)
                .map(|(a, b)| (a - b).norm() / top)
                .fold(0.0, max),
            bright: bright.len(),
        }
    }
}

impl fmt::Display for ImageDifference {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "peak: phase {:+.1e} rad, magnitude {:+.1e}; {} pixels above -20 dB: phase \
             {:.1e} rad, magnitude {:.1e}; all: {:.1e} of peak",
            self.peak_phase,
            self.peak_magnitude,
            self.bright,
            self.max_phase,
            self.max_magnitude,
            self.max_error,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::sinc;

    /// |sinc| with cell `cell`, peak at `centre`, sampled every `spacing`.
    fn sinc_profile(cell: f64, centre: f64, spacing: f64, n: usize) -> Vec<f64> {
        (0..n)
            .map(|i| 3.0 * sinc((i as f64 * spacing - centre) / cell).abs())
            .collect()
    }

    #[test]
    fn analytic_sinc_has_the_textbook_figures() {
        let (cell, centre) = (6.0, 80.037);
        let r = measure_profile(&sinc_profile(cell, centre, 0.15, 1100), 0.15).unwrap();
        assert!((r.peak - centre).abs() < 1e-3, "{r:?}");
        assert!((r.width / cell - 0.885_893).abs() < 1e-3, "{r:?}");
        assert!((r.pslr_db + 13.261).abs() < 0.01, "{r:?}");
        // Main lobe 0.902823 of the total energy 1; beyond ±10 cells lies
        // 1 / (10 π²) = 0.010132.
        assert!((r.islr_db + 10.158).abs() < 0.01, "{r:?}");
    }

    #[test]
    fn short_or_flat_profiles_are_errors() {
        let short = sinc_profile(6.0, 30.0, 0.15, 400);
        assert_eq!(measure_profile(&short, 0.15), Err(AnalysisError::TooShort));
        for flat in [vec![], vec![0.0; 9], vec![1.0; 9]] {
            assert_eq!(measure_profile(&flat, 1.0), Err(AnalysisError::NoMainLobe));
        }
    }

    #[test]
    fn ideal_windows_have_the_textbook_figures() {
        let rect = IdealResponse::of(RangeWindow::Rectangular);
        assert!((rect.width - 0.886).abs() < 1e-3 && (rect.first_null - 1.0).abs() < 0.01);
        assert!((rect.pslr_db + 13.26).abs() < 0.01);
        // Harris (1978): 1.30 bins and -43 dB for Hamming.
        let hamming = IdealResponse::of(RangeWindow::RaisedCosine { alpha: 0.54 });
        assert!((hamming.width - 1.303).abs() < 3e-3, "{hamming:?}");
        assert!((hamming.first_null - 2.0).abs() < 0.01, "{hamming:?}");
        assert!((hamming.pslr_db + 42.7).abs() < 0.1, "{hamming:?}");
    }
}
