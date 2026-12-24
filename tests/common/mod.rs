//! Shared by the tests of the processing geometry.
#![allow(dead_code)]

use std::io::Write;

use nisar_bp::{
    analysis::{
        AxisResponse, CutSpec, IdealResponse, ImageDifference, ImpulseResponse, ResolutionCells,
        measure_point_target_with,
    },
    aperture::BackprojectionConfig,
    bp_cpu,
    bp_vulkan::{Precision, Stats, VulkanBackprojector, VulkanConfig},
    data::{RangeAxis, RangeCompressedData},
    geometry::Vec3,
    grid::GroundGrid,
    interp::SincInterpolator,
    params::RadarParams,
    scene::Scene,
    vulkan::{DeviceSelector, VulkanError},
};
use num_complex::Complex64;

/// Local (along, cross) coordinates, m.
pub type Local = (f64, f64);

/// As in `impulse_response.rs`.
pub const PEAK_TOL: f64 = 0.02; // m
pub const WIDTH_TOL: f64 = 0.01; // relative
pub const PSLR_TOL: f64 = 0.2; // dB
pub const ISLR_TOL: f64 = 0.2; // dB

/// As in `vulkan.rs`.
pub const GPU_PHASE_TOL: f64 = 5e-3; // rad
pub const GPU_MAGNITUDE_TOL: f64 = 1e-3;
pub const GPU_ERROR_TOL: f64 = 5e-3;

/// `None`, after a message, if there is nothing to test on.
pub fn vulkan(config: VulkanConfig) -> Option<VulkanBackprojector> {
    let device =
        std::env::var("NISAR_BP_TEST_DEVICE").map_or(DeviceSelector::Best, |d| d.parse().unwrap());
    let float64 = config.precision == Precision::F64;
    match VulkanBackprojector::new(VulkanConfig { device, ..config }) {
        Ok(vulkan) => Some(vulkan),
        Err(e @ VulkanError::Unsupported(_)) if !float64 => panic!("{e}"),
        Err(e @ (VulkanError::Unavailable(_) | VulkanError::Unsupported(_))) => {
            // Unlike eprintln!, this shows up even though the test passes.
            let _ = writeln!(std::io::stderr(), "SKIPPED a Vulkan test: {e}");
            None
        }
        Err(e) => panic!("{e}"),
    }
}

/// Range axis for pixels within `radius` m of `points`.
pub fn axis(params: &RadarParams, scene: &Scene, points: &[Vec3], radius: f64) -> RangeAxis {
    let spacing = params.range_spacing();
    // The exact range differs from the geometric one by up to v τ / 2 = 22 m times
    // the sine of the squint; the 40 samples of 6 m and less cover that too.
    let margin = (radius / spacing).ceil() as usize + 40;
    RangeAxis::covering(scene.trajectory.positions(), points, spacing, margin)
}

pub fn grid(scene: &Scene, centre: Local, n: usize, spacing: f64) -> GroundGrid {
    GroundGrid {
        patch: scene.ground,
        centre,
        n_along: n,
        n_cross: n,
        along_spacing: spacing,
        cross_spacing: spacing,
    }
}

pub fn focus(
    data: &RangeCompressedData,
    scene: &Scene,
    pixels: &[Vec3],
    config: &BackprojectionConfig,
) -> Vec<Complex64> {
    let interpolator = SincInterpolator::default();
    bp_cpu::backproject_with(data, &scene.trajectory, pixels, &interpolator, config)
}

/// Impulse response of the target near `nominal`.
pub fn measure(
    data: &RangeCompressedData,
    scene: &Scene,
    nominal: Local,
    cells: &ResolutionCells,
    (azimuth, range): (IdealResponse, IdealResponse),
    config: &BackprojectionConfig,
) -> ImpulseResponse {
    measure_point_target_with(
        |pixels| Ok::<_, nisar_bp::analysis::AnalysisError>(focus(data, scene, pixels, config)),
        &scene.ground,
        nominal,
        CutSpec::for_first_null(azimuth.first_null * cells.along),
        CutSpec::for_first_null(range.first_null * cells.cross),
    )
    .unwrap()
}

/// Prints the measured response, with the deviations from the ideal.
pub fn describe(label: &str, r: AxisResponse, position: f64, cell: f64, ideal: IdealResponse) {
    let width = ideal.width * cell;
    println!(
        "{label}: peak error {:+.4} m, width {:.3} m (theory {width:.3}, {:+.2} %), \
         PSLR {:.2} (theory {:.2}), ISLR {:.2} (theory {:.2})",
        r.peak - position,
        r.width,
        100.0 * (r.width / width - 1.0),
        r.pslr_db,
        ideal.pslr_db,
        r.islr_db,
        ideal.islr_db,
    );
}

pub fn check_axis(label: &str, r: AxisResponse, position: f64, cell: f64, ideal: IdealResponse) {
    describe(label, r, position, cell, ideal);
    let width = ideal.width * cell;
    assert!((r.peak - position).abs() < PEAK_TOL, "{label}: peak");
    assert!((r.width / width - 1.0).abs() < WIDTH_TOL, "{label}: width");
    assert!(
        (r.pslr_db - ideal.pslr_db).abs() < PSLR_TOL,
        "{label}: PSLR"
    );
    assert!(
        (r.islr_db - ideal.islr_db).abs() < ISLR_TOL,
        "{label}: ISLR"
    );
}

/// Focuses with both back-projectors and checks the difference by the criteria of
/// `vulkan.rs`. Returns the Vulkan image.
pub fn check_vulkan(
    label: &str,
    vulkan: &VulkanBackprojector,
    scene: &Scene,
    data: &RangeCompressedData,
    pixels: &[Vec3],
    config: &BackprojectionConfig,
) -> (Vec<Complex64>, Stats) {
    let interpolator = SincInterpolator::default();
    let reference = focus(data, scene, pixels, config);
    let (image, stats) = vulkan
        .backproject_with(data, &scene.trajectory, pixels, &interpolator, config)
        .unwrap();
    let difference = ImageDifference::new(&image, &reference);
    println!(
        "{label}: {} pixels, {} pulses, {} tiles\n  {difference}",
        pixels.len(),
        data.n_pulses(),
        stats.tiles
    );
    assert!(difference.bright > 0, "{label}");
    assert!(difference.max_phase < GPU_PHASE_TOL, "{label}");
    assert!(difference.max_magnitude < GPU_MAGNITUDE_TOL, "{label}");
    assert!(difference.max_error < GPU_ERROR_TOL, "{label}");
    (image, stats)
}
