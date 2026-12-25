//! Reference back-projector on the CPU.

use std::f64::consts::PI;

use num_complex::Complex64;
use rayon::prelude::*;

use crate::{
    aperture::{BackprojectionConfig, Correction, Normalisation, Track},
    data::RangeCompressedData,
    geometry::{Trajectory, Vec3},
    grid::GroundGrid,
    image::ComplexImage,
    interp::SincInterpolator,
};

/// Back-projects `data` onto arbitrary `pixels`.
///
/// For each pixel this returns `Σ_n interp(pulse_n, R_n) · exp(+j 4π R_n / λ)`,
/// where `R_n` is the distance from `positions[n]` to the pixel. Geometry, phase
/// and accumulation are in `f64`. The sum is not normalised: a unit target that is
/// equally visible in `N` pulses gives a peak of `N`.
///
/// - All pulses are used for all pixels with equal weight; there is no selection of
///   the pulses whose beam contains the pixel.
/// - A pulse is left out for a pixel if the interpolation kernel does not lie
///   entirely within its range samples. Pixels never covered are zero.
/// - This assumes stop-and-go (see [`crate::sim`]).
///
/// [`backproject_with`] has options for all of these but the second.
///
/// # Panics
/// If the number of positions differs from the number of pulses.
pub fn backproject(
    data: &RangeCompressedData,
    positions: &[Vec3],
    pixels: &[Vec3],
    interpolator: &SincInterpolator,
) -> Vec<Complex64> {
    assert_eq!(
        positions.len(),
        data.n_pulses(),
        "one antenna position per pulse"
    );
    let track = Track::stationary(positions);
    let none = Normalisation::None;
    accumulate(data, &track, pixels, &[], interpolator, none)
}

/// Back-projects `data` onto arbitrary `pixels` as `config` says.
///
/// For each pixel this is `Σ_n w_n · interp(pulse_n, R_n) · exp(+j 4π R_n / λ)`,
/// possibly divided by `Σ_n w_n`. [`crate::aperture`] defines the ranges `R_n` and
/// the weights `w_n`. Both sums omit the pulses that do not record the pixel, as in
/// [`backproject`], which this equals for the default options.
///
/// # Panics
/// If `trajectory` has another number of pulses than `data`. With a beam, also if
/// it has fewer than two, if the platform does not move, or if the beam has no
/// positive width.
pub fn backproject_with(
    data: &RangeCompressedData,
    trajectory: &Trajectory,
    pixels: &[Vec3],
    interpolator: &SincInterpolator,
    config: &BackprojectionConfig,
) -> Vec<Complex64> {
    backproject_corrected(data, trajectory, pixels, &[], interpolator, config)
}

/// [`backproject_with`] with a [`Correction`] for each pixel, or none if this is empty:
/// `R_n + delay` takes the place of `R_n`, and the beam is turned by `squint`.
///
/// # Panics
/// As [`backproject_with`], and if the number of corrections is neither 0 nor that of the
/// pixels.
pub fn backproject_corrected(
    data: &RangeCompressedData,
    trajectory: &Trajectory,
    pixels: &[Vec3],
    corrections: &[Correction],
    interpolator: &SincInterpolator,
    config: &BackprojectionConfig,
) -> Vec<Complex64> {
    assert_eq!(
        trajectory.len(),
        data.n_pulses(),
        "one antenna position per pulse"
    );
    let track = Track::new(trajectory, data.range_axis(), config);
    accumulate(
        data,
        &track,
        pixels,
        corrections,
        interpolator,
        config.normalisation,
    )
}

fn accumulate(
    data: &RangeCompressedData,
    track: &Track,
    pixels: &[Vec3],
    corrections: &[Correction],
    interpolator: &SincInterpolator,
    normalisation: Normalisation,
) -> Vec<Complex64> {
    assert!(corrections.is_empty() || corrections.len() == pixels.len());
    let axis = data.range_axis();
    let phase_per_metre = 4.0 * PI / data.wavelength();
    pixels
        .par_iter()
        .enumerate()
        .map(|(i, &pixel)| {
            let Correction { delay, squint } = corrections.get(i).copied().unwrap_or_default();
            let mut sum = Complex64::ZERO;
            let mut weights = 0.0;
            for n in track.turned_pulses(pixel, 0.0, squint.abs()) {
                let weight = track.turned_weight(n, pixel, squint);
                if weight == 0.0 {
                    continue;
                }
                let range = track.range(n, pixel) + delay;
                if let Some(echo) = interpolator.interpolate(data.pulse(n), axis.index(range)) {
                    sum += echo * Complex64::cis(phase_per_metre * range) * weight;
                    weights += weight;
                }
            }
            match normalisation {
                Normalisation::Weights if weights > 0.0 => sum / weights,
                _ => sum,
            }
        })
        .collect()
}

/// Back-projects `data` onto a regular ground grid; see [`backproject`].
pub fn backproject_grid(
    data: &RangeCompressedData,
    positions: &[Vec3],
    grid: &GroundGrid,
    interpolator: &SincInterpolator,
) -> ComplexImage {
    ComplexImage {
        data: backproject(data, positions, &grid.pixels(), interpolator),
        n_along: grid.n_along,
        n_cross: grid.n_cross,
        along_spacing: grid.along_spacing,
        cross_spacing: grid.cross_spacing,
        along_start: grid.along_start(),
        cross_start: grid.cross_start(),
    }
}
