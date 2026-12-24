//! The whole chain from raw echoes: range compression, then the Vulkan
//! back-projector against the CPU reference.
//!
//! Skipped, with a message, without a Vulkan device; see `vulkan.rs`, whose
//! criteria these are.

use std::io::Write;

use nisar_bp::{
    analysis::ImageDifference,
    bp_cpu::backproject,
    bp_vulkan::{VulkanBackprojector, VulkanConfig},
    data::RangeAxis,
    geometry::Vec3,
    grid::GroundGrid,
    interp::SincInterpolator,
    params::RadarParams,
    rangecomp::{Chirp, ReceiveWindow, compress},
    raw_sim::{RawSimConfig, simulate_raw},
    scene::Scene,
    sim::{AzimuthPattern, PointTarget},
    vulkan::{DeviceSelector, VulkanError},
};
use num_complex::Complex64;

const PHASE_TOL: f64 = 5e-3;
const MAGNITUDE_TOL: f64 = 1e-3;
const ERROR_TOL: f64 = 5e-3;

/// `None`, after a message, if there is nothing to test on.
fn vulkan() -> Option<VulkanBackprojector> {
    let device =
        std::env::var("NISAR_BP_TEST_DEVICE").map_or(DeviceSelector::Best, |d| d.parse().unwrap());
    let config = VulkanConfig {
        device,
        ..VulkanConfig::default()
    };
    match VulkanBackprojector::new(config) {
        Ok(vulkan) => Some(vulkan),
        Err(e @ VulkanError::Unavailable(_)) => {
            // Unlike eprintln!, this shows up even though the test passes.
            let _ = writeln!(std::io::stderr(), "SKIPPED a Vulkan test: {e}");
            None
        }
        Err(e) => panic!("{e}"),
    }
}

#[test]
fn range_compressed_raw_echoes() {
    let Some(vulkan) = vulkan() else {
        return;
    };
    let params = RadarParams::default();
    let scene = Scene::circular_orbit(&params, None);
    let positions = scene.trajectory.positions();
    let at = (61.7, -48.2);
    let target = scene.ground.point(at.0, at.1);

    let chirp = Chirp::new(params.range_bandwidth);
    let replica = chirp.replica(params.range_oversampling * params.range_bandwidth);
    // Room for the pixels, all within 200 m of the target, and the kernel.
    let spacing = params.range_spacing();
    let margin = (200.0 / spacing).ceil() as usize + 40;
    let axis = RangeAxis::covering(positions, &[target], spacing, margin);
    let config = RawSimConfig {
        wavelength: params.wavelength(),
        chirp,
        pattern: AzimuthPattern::Isotropic,
    };
    let receive = ReceiveWindow::for_axis(&axis, &replica);
    let raw = simulate_raw(
        &scene.trajectory,
        &[PointTarget::unit(target)],
        receive,
        &config,
    );
    let data = compress(&raw, &replica, None).data;

    let grid = |centre, spacing| GroundGrid {
        patch: scene.ground,
        centre,
        n_along: 41,
        n_cross: 41,
        along_spacing: spacing,
        cross_spacing: spacing,
    };
    // The scene, the main lobe in detail, and the target itself.
    let mut pixels: Vec<Vec3> = grid((0.0, 0.0), 5.0).pixels();
    pixels.extend(grid(at, 0.6).pixels());
    pixels.push(target);

    let interpolator = SincInterpolator::default();
    let reference = backproject(&data, positions, &pixels, &interpolator);
    let image = vulkan
        .backproject(&data, positions, &pixels, &interpolator)
        .unwrap();
    let difference = ImageDifference::new(&image, &reference);
    println!(
        "{} pixels, {} pulses\n  {difference}",
        pixels.len(),
        data.n_pulses()
    );
    assert!(difference.bright > 0);
    assert!(difference.max_phase < PHASE_TOL);
    assert!(difference.max_magnitude < MAGNITUDE_TOL);
    assert!(difference.max_error < ERROR_TOL);
    // Absolute check, not involving the CPU back-projector.
    let peak = image[pixels.len() - 1] / data.n_pulses() as f64;
    assert!((peak - Complex64::ONE).norm() < 5e-3, "{peak}");
}
