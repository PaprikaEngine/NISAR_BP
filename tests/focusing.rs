//! End-to-end tests: simulate point targets, back-project, check the image.
//!
//! Run with `cargo test -- --nocapture` to see the measured errors.

use std::f64::consts::PI;

use nisar_bp::{
    bp_cpu::{backproject, backproject_grid},
    data::{RangeAxis, RangeCompressedData},
    geometry::{Trajectory, Vec3},
    grid::GroundGrid,
    image::ComplexImage,
    interp::SincInterpolator,
    params::RadarParams,
    scene::Scene,
    sim::{AzimuthPattern, PointTarget, RangeWindow, SimConfig, simulate},
};
use num_complex::Complex64;

/// Local (along, cross) coordinates, m.
type Local = (f64, f64);

fn scenes(params: &RadarParams) -> [(&'static str, Scene); 2] {
    [
        ("line", Scene::straight_line(params, None)),
        ("orbit", Scene::circular_orbit(params, None)),
    ]
}

fn grid(scene: &Scene, centre: Local, n: usize, spacing: f64) -> GroundGrid {
    GroundGrid {
        patch: scene.ground,
        centre,
        n_along: n,
        n_cross: n,
        along_spacing: spacing,
        cross_spacing: spacing,
    }
}

/// Echoes of unit targets, on a range axis with room for a 150 m scene radius.
fn echoes(
    params: &RadarParams,
    scene: &Scene,
    targets: &[Local],
    config: &SimConfig,
) -> RangeCompressedData {
    let points: Vec<Vec3> = targets
        .iter()
        .map(|&(a, c)| scene.ground.point(a, c))
        .collect();
    let spacing = params.range_spacing();
    let margin = (150.0 / spacing).ceil() as usize + SincInterpolator::default().taps();
    let axis = RangeAxis::covering(scene.trajectory.positions(), &points, spacing, margin);
    let targets: Vec<PointTarget> = points.into_iter().map(PointTarget::unit).collect();
    simulate(&scene.trajectory, &targets, axis, config)
}

fn focus(data: &RangeCompressedData, scene: &Scene, grid: &GroundGrid) -> ComplexImage {
    backproject_grid(
        data,
        scene.trajectory.positions(),
        grid,
        &SincInterpolator::default(),
    )
}

/// Peak position to a small fraction of a metre: finds the peak pixel of a coarse
/// image, back-projects a 0.5 m grid around it and fits a parabola to that.
fn refined_peak(data: &RangeCompressedData, scene: &Scene, coarse: &ComplexImage) -> Local {
    let (i, j) = coarse.peak();
    let n = 2 * coarse.along_spacing.max(coarse.cross_spacing).ceil() as usize * 2 + 1;
    let fine = focus(
        data,
        scene,
        &grid(scene, (coarse.along(i), coarse.cross(j)), n, 0.5),
    );
    let (i, j) = fine.peak();
    assert!(
        (1..n - 1).contains(&i) && (1..n - 1).contains(&j),
        "peak at the edge of the refinement grid"
    );
    let power = |i, j| fine.get(i, j).norm_sqr();
    let vertex = |l: f64, c: f64, r: f64| 0.5 * (l - r) / (l - 2.0 * c + r);
    (
        fine.along(i) + 0.5 * vertex(power(i - 1, j), power(i, j), power(i + 1, j)),
        fine.cross(j) + 0.5 * vertex(power(i, j - 1), power(i, j), power(i, j + 1)),
    )
}

/// Checks one unit target at `target` on a grid around the scene centre: position,
/// phase and magnitude of its peak. `expected_sum` is the ideal peak magnitude.
fn check_single_target(
    label: &str,
    scene: &Scene,
    data: &RangeCompressedData,
    target: Local,
    expected_sum: f64,
) {
    let spacing = 5.0;
    let image = focus(data, scene, &grid(scene, (0.0, 0.0), 41, spacing));
    let (i, j) = image.peak();
    let pixel_error = (image.along(i) - target.0, image.cross(j) - target.1);
    let peak = refined_peak(data, scene, &image);
    let error = (peak.0 - target.0, peak.1 - target.1);
    let at_target = backproject(
        data,
        scene.trajectory.positions(),
        &[scene.ground.point(target.0, target.1)],
        &SincInterpolator::default(),
    )[0];
    let gain = at_target.norm() / expected_sum;
    println!(
        "{label}: {} pulses, peak pixel off by ({:.2}, {:.2}) m, refined peak off by \
         ({:.1e}, {:.1e}) m, phase {:.1e} rad, magnitude / ideal - 1 = {:.1e}",
        data.n_pulses(),
        pixel_error.0,
        pixel_error.1,
        error.0,
        error.1,
        at_target.arg(),
        gain - 1.0,
    );
    // The peak pixel is the one nearest to the target.
    assert!(pixel_error.0.abs() <= 0.5 * spacing + 1e-6, "{label}");
    assert!(pixel_error.1.abs() <= 0.5 * spacing + 1e-6, "{label}");
    assert!(error.0.abs() < 0.05 && error.1.abs() < 0.05, "{label}");
    assert!(at_target.arg().abs() < 1e-3, "{label}");
    assert!((gain - 1.0).abs() < 1e-3, "{label}");
}

#[test]
fn target_at_the_scene_centre() {
    let params = RadarParams::default();
    for (name, scene) in scenes(&params) {
        let data = echoes(&params, &scene, &[(0.0, 0.0)], &SimConfig::new(&params));
        let n = data.n_pulses() as f64;
        check_single_target(name, &scene, &data, (0.0, 0.0), n);

        // The target sits on the centre pixel, so the image itself has phase 0.
        let image = focus(&data, &scene, &grid(&scene, (0.0, 0.0), 41, 5.0));
        assert_eq!(image.peak(), (20, 20));
        assert!(image.get(20, 20).arg().abs() < 1e-3);
    }
}

#[test]
fn target_off_the_grid_centre_and_between_pixels() {
    let params = RadarParams::default();
    let target = (61.7, -48.2);
    for (name, scene) in scenes(&params) {
        let data = echoes(&params, &scene, &[target], &SimConfig::new(&params));
        let n = data.n_pulses() as f64;
        check_single_target(name, &scene, &data, target, n);
    }
}

#[test]
fn wider_bandwidths() {
    for bandwidth in [40e6, 80e6] {
        let params = RadarParams {
            range_bandwidth: bandwidth,
            ..RadarParams::default()
        };
        // On a pixel: at 80 MHz the response is narrower than two 5 m pixels.
        let target = (-35.0, 20.0);
        for (name, scene) in scenes(&params) {
            let data = echoes(&params, &scene, &[target], &SimConfig::new(&params));
            let n = data.n_pulses() as f64;
            let label = format!("{name}, {} MHz", bandwidth / 1e6);
            check_single_target(&label, &scene, &data, target, n);
        }
    }
}

#[test]
fn range_window_and_antenna_pattern() {
    let params = RadarParams::default();
    let config = SimConfig {
        window: RangeWindow::RaisedCosine { alpha: 0.54 },
        pattern: AzimuthPattern::UniformAperture {
            length: params.antenna_length,
        },
        ..SimConfig::new(&params)
    };
    let target = (12.0, 33.0);
    for (name, scene) in scenes(&params) {
        let data = echoes(&params, &scene, &[target], &config);
        let position = scene.ground.point(target.0, target.1);
        let weights = (0..data.n_pulses())
            .map(|n| config.pattern_weight(&scene.trajectory, n, position))
            .sum();
        check_single_target(name, &scene, &data, target, weights);
    }
}

/// Nothing in the processor may rely on a smooth or uniformly sampled path.
#[test]
fn irregular_trajectory() {
    let params = RadarParams::default();
    let mut scene = Scene::circular_orbit(&params, None);
    let times = scene.trajectory.times().to_vec();
    let positions = scene
        .trajectory
        .positions()
        .iter()
        .zip(&times)
        .map(|(&p, &t)| p + Vec3::new(1.3 * (9.0 * t).sin(), 4.0 * (5.0 * t).cos(), 7.0 * t * t))
        .collect();
    scene.trajectory = Trajectory::new(times, positions);
    let target = (-22.4, 17.9);
    let data = echoes(&params, &scene, &[target], &SimConfig::new(&params));
    let n = data.n_pulses() as f64;
    check_single_target("irregular", &scene, &data, target, n);
}

/// Close to a target the image phase follows the pixel's own range:
/// `4π (R_pixel - R_target) / λ`. This pins down the sign convention.
#[test]
fn phase_next_to_the_target_follows_the_range_difference() {
    let params = RadarParams::default();
    for (name, scene) in scenes(&params) {
        let data = echoes(&params, &scene, &[(0.0, 0.0)], &SimConfig::new(&params));
        let platform = Vec3::new(
            0.0,
            0.0,
            scene.trajectory.positions()[data.n_pulses() / 2].norm(),
        );
        let target = scene.ground.point(0.0, 0.0);
        for cross in [-0.05, 0.05] {
            let pixel = scene.ground.point(0.0, cross);
            let value = backproject(
                &data,
                scene.trajectory.positions(),
                &[pixel],
                &SincInterpolator::default(),
            )[0];
            let range_difference = platform.distance(pixel) - platform.distance(target);
            assert_eq!(range_difference > 0.0, cross > 0.0);
            let expected = 4.0 * PI * range_difference / params.wavelength();
            let error = (value * Complex64::cis(-expected)).arg();
            println!("{name}: phase {:.4}, expected {expected:.4}", value.arg());
            assert!(expected.abs() > 1.0 && error.abs() < 1e-3, "{name}");
        }
    }
}

#[test]
fn two_targets_are_resolved() {
    let params = RadarParams::default();
    // Cells are about 6 m along track and 12-13 m in ground range (at 20 MHz).
    let separations = [
        ("along", [(-12.0, 0.0), (12.0, 0.0)]),
        ("cross", [(0.0, -24.0), (0.0, 24.0)]),
        ("diagonal", [(-10.0, -20.0), (10.0, 20.0)]),
    ];
    for (name, scene) in scenes(&params) {
        for (direction, targets) in separations {
            let data = echoes(&params, &scene, &targets, &SimConfig::new(&params));
            let n = data.n_pulses() as f64;
            for target in targets {
                // A grid reaching half way to the other target.
                let image = focus(&data, &scene, &grid(&scene, target, 17, 1.0));
                let peak = refined_peak(&data, &scene, &image);
                let error = (peak.0 - target.0, peak.1 - target.1);
                let (i, j) = image.peak();
                println!(
                    "{name}, {direction}: refined peak off by ({:.2}, {:.2}) m, magnitude {:.3} N",
                    error.0,
                    error.1,
                    image.get(i, j).norm() / n
                );
                // The other target's sidelobes shift the peak slightly.
                assert!(error.0.abs() < 1.0 && error.1.abs() < 1.0);
                assert!((image.get(i, j).norm() / n - 1.0).abs() < 0.15);
            }
            let middle = backproject(
                &data,
                scene.trajectory.positions(),
                &[scene.ground.point(0.0, 0.0)],
                &SincInterpolator::default(),
            )[0];
            println!(
                "{name}, {direction}: between them {:.3} N",
                middle.norm() / n
            );
            assert!(middle.norm() / n < 0.5);
        }
    }
}

#[test]
fn pixels_outside_the_recorded_swath_are_zero() {
    let params = RadarParams::default();
    let scene = Scene::straight_line(&params, Some(64));
    let data = echoes(&params, &scene, &[(0.0, 0.0)], &SimConfig::new(&params));
    let values = backproject(
        &data,
        scene.trajectory.positions(),
        &[
            scene.ground.point(0.0, -5000.0),
            scene.ground.point(0.0, 5000.0),
        ],
        &SincInterpolator::default(),
    );
    assert_eq!(values, [Complex64::ZERO; 2]);
}
