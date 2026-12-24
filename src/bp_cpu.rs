//! Reference back-projector on the CPU.

use std::f64::consts::PI;

use num_complex::Complex64;
use rayon::prelude::*;

use crate::{
    data::RangeCompressedData, geometry::Vec3, grid::GroundGrid, image::ComplexImage,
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
/// - Like the simulator, this assumes stop-and-go (see [`crate::sim`]).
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
    let axis = data.range_axis();
    let phase_per_metre = 4.0 * PI / data.wavelength();
    pixels
        .par_iter()
        .map(|&pixel| {
            let mut sum = Complex64::ZERO;
            for (n, &position) in positions.iter().enumerate() {
                let range = position.distance(pixel);
                if let Some(echo) = interpolator.interpolate(data.pulse(n), axis.index(range)) {
                    sum += echo * Complex64::cis(phase_per_metre * range);
                }
            }
            sum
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
