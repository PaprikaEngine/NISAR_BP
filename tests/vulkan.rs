//! The Vulkan back-projector against the CPU reference.
//!
//! Run with `cargo test --test vulkan -- --nocapture` to see the measured
//! differences. Without a Vulkan device the tests are skipped, with a message. Set
//! `NISAR_BP_TEST_DEVICE` to an index or name to choose the device.

use std::io::Write;

use nisar_bp::{
    analysis::ImageDifference,
    bp_cpu::backproject,
    bp_vulkan::{Precision, Stats, VulkanBackprojector, VulkanConfig},
    data::{RangeAxis, RangeCompressedData},
    geometry::Vec3,
    grid::GroundGrid,
    interp::SincInterpolator,
    params::RadarParams,
    scene::Scene,
    sim::{PointTarget, SimConfig, simulate},
    tiling::Tiling,
    vulkan::{DeviceSelector, VulkanError},
};
use num_complex::Complex64;

/// Largest phase and relative magnitude differences allowed at the peak and in all
/// pixels above -20 dB. The requirement on phase is 0.05 rad; the default
/// configuration bounds the error of single pulses by 0.01 rad.
const PHASE_TOL: f64 = 5e-3;
const MAGNITUDE_TOL: f64 = 1e-3;
/// Largest complex difference at any pixel, relative to the peak.
const ERROR_TOL: f64 = 5e-3;

/// `None`, after a message, if there is nothing to test on.
fn vulkan(config: VulkanConfig) -> Option<VulkanBackprojector> {
    let device =
        std::env::var("NISAR_BP_TEST_DEVICE").map_or(DeviceSelector::Best, |d| d.parse().unwrap());
    let float64 = config.precision == Precision::F64;
    match VulkanBackprojector::new(VulkanConfig { device, ..config }) {
        Ok(vulkan) => Some(vulkan),
        Err(e @ VulkanError::Unavailable(_)) => skip(&e),
        Err(e @ VulkanError::Unsupported(_)) if float64 => skip(&e),
        Err(e) => panic!("{e}"),
    }
}

fn skip<T>(why: &VulkanError) -> Option<T> {
    // Unlike eprintln!, this shows up even though the test passes.
    let _ = writeln!(std::io::stderr(), "SKIPPED a Vulkan test: {why}");
    None
}

fn scenes(params: &RadarParams) -> [(&'static str, Scene); 2] {
    [
        ("line", Scene::straight_line(params, None)),
        ("orbit", Scene::circular_orbit(params, None)),
    ]
}

fn params(bandwidth: f64) -> RadarParams {
    RadarParams {
        range_bandwidth: bandwidth,
        ..RadarParams::default()
    }
}

fn grid(scene: &Scene, centre: (f64, f64), n: usize, spacing: f64) -> GroundGrid {
    GroundGrid {
        patch: scene.ground,
        centre,
        n_along: n,
        n_cross: n,
        along_spacing: spacing,
        cross_spacing: spacing,
    }
}

/// Echoes of a unit target, with room for pixels within `radius` m of it.
fn echoes(params: &RadarParams, scene: &Scene, target: Vec3, radius: f64) -> RangeCompressedData {
    let spacing = params.range_spacing();
    let margin = (radius / spacing).ceil() as usize + 40;
    let positions = scene.trajectory.positions();
    let axis = RangeAxis::covering(positions, &[target], spacing, margin);
    let targets = [PointTarget::unit(target)];
    simulate(&scene.trajectory, &targets, axis, &SimConfig::new(params))
}

/// Focuses with both back-projectors and checks the difference.
fn check(
    label: &str,
    vulkan: &VulkanBackprojector,
    scene: &Scene,
    data: &RangeCompressedData,
    pixels: &[Vec3],
    interpolator: &SincInterpolator,
) -> (Vec<Complex64>, Stats) {
    let positions = scene.trajectory.positions();
    let reference = backproject(data, positions, pixels, interpolator);
    let (image, stats) = vulkan
        .backproject_with_stats(data, positions, pixels, interpolator)
        .unwrap();
    let difference = ImageDifference::new(&image, &reference);
    println!(
        "{label}: {} pixels, {} pulses, {} tiles\n  {difference}",
        pixels.len(),
        data.n_pulses(),
        stats.tiles
    );
    assert!(difference.bright > 0, "{label}");
    assert!(difference.max_phase < PHASE_TOL, "{label}");
    assert!(difference.max_magnitude < MAGNITUDE_TOL, "{label}");
    assert!(difference.max_error < ERROR_TOL, "{label}");
    (image, stats)
}

#[test]
fn full_aperture_scenes_with_an_off_centre_target() {
    let Some(vulkan) = vulkan(VulkanConfig::default()) else {
        return;
    };
    let target = (61.7, -48.2);
    for bandwidth in [20e6, 80e6] {
        let params = params(bandwidth);
        for (name, scene) in scenes(&params) {
            let position = scene.ground.point(target.0, target.1);
            let data = echoes(&params, &scene, position, 200.0);
            // The scene, the main lobe in detail, and the target itself.
            let mut pixels = grid(&scene, (0.0, 0.0), 41, 5.0).pixels();
            pixels.extend(grid(&scene, target, 41, 0.6).pixels());
            pixels.push(position);
            let label = format!("{name}, {} MHz", bandwidth / 1e6);
            let interpolator = SincInterpolator::default();
            let (image, _) = check(&label, &vulkan, &scene, &data, &pixels, &interpolator);
            // Absolute check, not involving the CPU back-projector.
            let peak = image[pixels.len() - 1] / data.n_pulses() as f64;
            assert!((peak - Complex64::ONE).norm() < 5e-3, "{label}: {peak}");
        }
    }
}

/// Where four tiles meet, pixels are farthest from their tile centres, and errors
/// that differ between tiles would show as steps.
#[test]
fn target_at_the_corner_of_four_tiles() {
    let Some(vulkan) = vulkan(VulkanConfig::default()) else {
        return;
    };
    let n = 101;
    for bandwidth in [20e6, 80e6] {
        let params = params(bandwidth);
        for (name, scene) in scenes(&params) {
            let grid = grid(&scene, (15.0, -30.0), n, 3.0);
            let pixels = grid.pixels();
            let tiling = Tiling::new(&pixels, vulkan.tile_extent(params.wavelength()), usize::MAX);
            let mut tile_of = vec![0; pixels.len()];
            for (t, tile) in tiling.tiles.iter().enumerate() {
                for &i in &tiling.order[tile.pixels.clone()] {
                    tile_of[i as usize] = t;
                }
            }
            // The sphere may also be cut horizontally, hence "at least 3".
            let corner = (0..n * (n - 1))
                .filter(|i| i % n < n - 1)
                .find(|&i| {
                    let mut around = [i, i + 1, i + n, i + n + 1].map(|i| tile_of[i]).to_vec();
                    around.sort_unstable();
                    around.dedup();
                    around.len() >= 3
                })
                .expect("the grid has several tiles in both directions");
            let target = scene.ground.point(
                grid.along_start() + ((corner / n) as f64 + 0.5) * grid.along_spacing,
                grid.cross_start() + ((corner % n) as f64 + 0.5) * grid.cross_spacing,
            );
            let data = echoes(&params, &scene, target, 450.0);
            let label = format!("tile corner, {name}, {} MHz", bandwidth / 1e6);
            let interpolator = SincInterpolator::default();
            let (_, stats) = check(&label, &vulkan, &scene, &data, &pixels, &interpolator);
            assert!(stats.tiles >= 9);
        }
    }
}

#[test]
fn many_pulse_batches_and_dispatches() {
    let Some(vulkan) = vulkan(VulkanConfig {
        // Far less than any device can do in 100 ms, to force several dispatches.
        max_dispatch_work: 4_000_000,
        ..VulkanConfig::default()
    }) else {
        return;
    };
    let params = params(20e6);
    let scene = Scene::circular_orbit(&params, None);
    let target = scene.ground.point(103.0, 211.0);
    let data = echoes(&params, &scene, target, 900.0);
    let pixels = grid(&scene, (0.0, 0.0), 160, 6.0).pixels();
    let (_, stats) = check(
        "large grid",
        &vulkan,
        &scene,
        &data,
        &pixels,
        &SincInterpolator::default(),
    );
    println!("  {stats:?}");
    assert_eq!(stats.pulse_batches, data.n_pulses().div_ceil(1024));
    assert!(stats.dispatches > 5 * stats.pulse_batches);
}

/// An unordered list of pixels on rough terrain, many outside the swath.
#[test]
fn arbitrary_pixel_list() {
    let Some(vulkan) = vulkan(VulkanConfig::default()) else {
        return;
    };
    let params = params(40e6);
    let scene = Scene::circular_orbit(&params, Some(2000));
    let target = scene.ground.point(20.0, 10.0) + scene.ground.frame.up * 150.0;
    let data = echoes(&params, &scene, target, 300.0);
    let mut pixels: Vec<Vec3> = (0..6000)
        .map(|i| {
            let t = f64::from(i);
            let at = |s: f64, size: f64| size * (t * s).sin();
            scene.ground.point(at(1.7, 1500.0), at(2.3, 1500.0))
                + scene.ground.frame.up * at(0.9, 400.0)
        })
        .collect();
    pixels.insert(1234, target);
    let (image, _) = check(
        "scattered pixels",
        &vulkan,
        &scene,
        &data,
        &pixels,
        &SincInterpolator::default(),
    );
    let zeros = image.iter().filter(|&&v| v == Complex64::ZERO).count();
    println!("  {zeros} pixels outside the swath");
    assert!((100..5900).contains(&zeros));
}

#[test]
fn other_kernels() {
    let Some(vulkan) = vulkan(VulkanConfig::default()) else {
        return;
    };
    let params = params(20e6);
    let scene = Scene::straight_line(&params, Some(1500));
    let target = scene.ground.point(3.0, 4.0);
    let data = echoes(&params, &scene, target, 200.0);
    let pixels = grid(&scene, (0.0, 0.0), 41, 5.0).pixels();
    for (taps, beta) in [(8, 2.5), (16, 4.0), (64, 12.0)] {
        let interpolator = SincInterpolator::new(taps, beta);
        let label = format!("{taps} taps");
        check(&label, &vulkan, &scene, &data, &pixels, &interpolator);
    }
}

#[test]
fn f32_shader_against_f64_shader() {
    let f64_config = VulkanConfig {
        precision: Precision::F64,
        ..VulkanConfig::default()
    };
    let (Some(single), Some(double)) = (vulkan(VulkanConfig::default()), vulkan(f64_config)) else {
        return;
    };
    let params = params(80e6);
    for (name, scene) in scenes(&params) {
        let positions = scene.trajectory.positions();
        let target = scene.ground.point(61.7, -48.2);
        let data = echoes(&params, &scene, target, 250.0);
        let mut pixels = grid(&scene, (0.0, 0.0), 61, 4.0).pixels();
        pixels.push(target);
        let interpolator = SincInterpolator::default();
        let focus = |vulkan: &VulkanBackprojector| {
            vulkan
                .backproject(&data, positions, &pixels, &interpolator)
                .unwrap()
        };
        let (single, double) = (focus(&single), focus(&double));
        let shaders = ImageDifference::new(&single, &double);
        println!("{name}, f32 minus f64 shader\n  {shaders}");
        assert!(shaders.max_phase < PHASE_TOL && shaders.max_magnitude < MAGNITUDE_TOL);

        // What remains in f64 is the interpolation of the f32 kernel table.
        let reference = backproject(&data, positions, &pixels, &interpolator);
        let cpu = ImageDifference::new(&double, &reference);
        println!("{name}, f64 shader minus CPU\n  {cpu}");
        assert!(cpu.max_phase < 1e-5 && cpu.max_magnitude < 1e-4);
        assert!(cpu.max_error < 1e-5);
    }
}

/// Small buffers and few work groups, with and without staging copies.
#[test]
fn tiny_device_limits() {
    let params = params(20e6);
    let scene = Scene::straight_line(&params, Some(1000));
    let target = scene.ground.point(-40.0, 70.0);
    let data = echoes(&params, &scene, target, 500.0);
    // More pixels than fit into one buffer.
    let pixels = grid(&scene, (0.0, 0.0), 110, 5.0).pixels();
    let interpolator = SincInterpolator::default();
    for force_staging in [false, true] {
        let Some(vulkan) = vulkan(VulkanConfig {
            // Just enough for the kernel table.
            max_buffer_bytes: 128 << 10,
            max_workgroups: 5,
            force_staging,
            ..VulkanConfig::default()
        }) else {
            return;
        };
        let label = format!("tiny limits, staging {force_staging}");
        let (_, stats) = check(&label, &vulkan, &scene, &data, &pixels, &interpolator);
        println!("  {stats:?}");
        assert!(stats.pixel_chunks > 1 && stats.pulse_batches > 5);
        // 5 groups of at most 64 pixels each.
        assert!(stats.dispatches >= stats.pulse_batches * pixels.len().div_ceil(320));
    }
}

/// Reusing a back-projector must not leave anything behind from the last call.
#[test]
fn repeated_calls_are_independent() {
    let Some(vulkan) = vulkan(VulkanConfig::default()) else {
        return;
    };
    let params = params(20e6);
    let scene = Scene::straight_line(&params, Some(200));
    let target = scene.ground.point(0.0, 0.0);
    let data = echoes(&params, &scene, target, 200.0);
    let pixels = grid(&scene, (0.0, 0.0), 31, 5.0).pixels();
    let interpolator = SincInterpolator::default();
    let positions = scene.trajectory.positions();
    let focus = |pixels: &[Vec3], interpolator: &SincInterpolator| {
        vulkan
            .backproject(&data, positions, pixels, interpolator)
            .unwrap()
    };
    let first = focus(&pixels, &interpolator);
    assert_eq!(focus(&[], &interpolator), []);
    focus(&pixels[..10], &SincInterpolator::new(8, 2.0));
    let again = focus(&pixels, &interpolator);
    let difference = ImageDifference::new(&again, &first);
    // The division into dispatches may differ, and with it the rounding.
    assert!(difference.max_error < 1e-5, "{difference}");
}

#[test]
fn problems_are_errors() {
    if vulkan(VulkanConfig::default()).is_none() {
        return;
    }
    for device in ["999", "no such device"] {
        let config = VulkanConfig {
            device: device.parse().unwrap(),
            ..VulkanConfig::default()
        };
        let error = VulkanBackprojector::new(config).err().unwrap();
        println!("{error}");
        assert!(matches!(error, VulkanError::NoSuchDevice(_)));
    }

    let params = params(20e6);
    let scene = Scene::straight_line(&params, Some(100));
    let target = scene.ground.point(0.0, 0.0);
    let data = echoes(&params, &scene, target, 100.0);
    let focus = |max_buffer_bytes, pixel| {
        let config = VulkanConfig {
            max_buffer_bytes,
            ..VulkanConfig::default()
        };
        vulkan(config)
            .unwrap()
            .backproject(
                &data,
                scene.trajectory.positions(),
                &[pixel],
                &SincInterpolator::default(),
            )
            .unwrap_err()
    };
    let too_small = focus(100, target);
    println!("{too_small}");
    assert!(matches!(too_small, VulkanError::Unsupported(_)));
    let not_finite = focus(1 << 20, Vec3::new(f64::NAN, 0.0, 0.0));
    println!("{not_finite}");
    assert!(matches!(not_finite, VulkanError::InvalidInput(_)));
}
