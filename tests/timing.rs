//! Echoes with the true delays, for a platform that moves while the pulse travels.
//!
//! The simulator solves the light-time equation in an inertial frame with the
//! analytic orbit; the back-projector uses a bistatic range in the frame of the
//! trajectory. Run with `cargo test --test timing -- --nocapture` for the values.

mod common;

use common::*;
use nisar_bp::{
    analysis::{IdealResponse, ResolutionCells},
    aperture::{BackprojectionConfig, Normalisation},
    bp_vulkan::{Precision, VulkanConfig},
    data::RangeCompressedData,
    geometry::{Timing, Trajectory, Vec3},
    params::RadarParams,
    rangecomp::{Chirp, ReceiveWindow, compress},
    raw_sim::{RawSimConfig, simulate_raw_with},
    scene::Scene,
    sim::{AzimuthPattern, PointTarget, RangeWindow, SimConfig, simulate_with},
};
use num_complex::Complex64;

const TARGET: Local = (7.3, -11.9);

/// Peak phase allowed, rad. The rotation of the Earth during the round trip, which
/// the processor neglects, gives up to 2 mrad (see `nisar_bp::aperture`); interpolation
/// errors and the finite chirp add up to 2 mrad (`range_compression.rs`).
const PEAK_PHASE_TOL: f64 = 5e-3;

const EXACT: BackprojectionConfig = BackprojectionConfig {
    timing: Timing::LightTime,
    beam: None,
    normalisation: Normalisation::Weights,
};
const STOP_AND_GO: BackprojectionConfig = BackprojectionConfig {
    timing: Timing::StopAndGo,
    ..EXACT
};

fn scenes(params: &RadarParams) -> [(&'static str, Scene); 3] {
    [
        ("line", Scene::straight_line(params, None)),
        ("orbit", Scene::circular_orbit(params, None)),
        (
            "Earth-fixed",
            Scene::earth_fixed_orbit(params, 98.4, 45.0, None),
        ),
    ]
}

/// Exactly timed echoes of a unit target.
fn echoes(params: &RadarParams, scene: &Scene, target: Vec3, raw: bool) -> RangeCompressedData {
    let axis = axis(params, scene, &[target], 200.0);
    let targets = [PointTarget::unit(target)];
    if !raw {
        let config = SimConfig::new(params);
        return simulate_with(
            &scene.trajectory,
            &targets,
            axis,
            &config,
            Timing::LightTime,
        );
    }
    let chirp = Chirp::new(params.range_bandwidth);
    let replica = chirp.replica(params.range_oversampling * params.range_bandwidth);
    let receive = ReceiveWindow::for_axis(&axis, &replica);
    let config = RawSimConfig {
        wavelength: params.wavelength(),
        chirp,
        pattern: AzimuthPattern::Isotropic,
    };
    let raw = simulate_raw_with(
        &scene.trajectory,
        &targets,
        receive,
        &config,
        Timing::LightTime,
    );
    compress(&raw, &replica, None).data
}

/// The usual tolerances are met with the correction, and missed without it: the
/// target appears behind by half the distance flown during the round trip.
#[test]
fn exact_echoes_need_the_correction() {
    let sinc = IdealResponse::of(RangeWindow::Rectangular);
    for (bandwidth, raw) in [(20e6, false), (80e6, false), (20e6, true)] {
        let params = RadarParams {
            range_bandwidth: bandwidth,
            ..RadarParams::default()
        };
        for (name, scene) in scenes(&params) {
            // All combinations take long and show nothing more.
            if (raw || bandwidth > 20e6) && name != "Earth-fixed" {
                continue;
            }
            let target = scene.ground.point(TARGET.0, TARGET.1);
            let data = echoes(&params, &scene, target, raw);
            let cells = ResolutionCells::new(
                &scene.trajectory,
                &scene.ground,
                TARGET,
                params.wavelength(),
                bandwidth,
            );
            println!("{name}, {} MHz, raw {raw}", bandwidth / 1e6);
            let look =
                |nominal, config| measure(&data, &scene, nominal, &cells, (sinc, sinc), config);
            let at = |config, at: Local| {
                focus(&data, &scene, &[scene.ground.point(at.0, at.1)], config)[0]
            };

            let wrong = look((TARGET.0 - 20.0, TARGET.1), &STOP_AND_GO);
            describe(
                "  stop-and-go, along",
                wrong.along,
                TARGET.0,
                cells.along,
                sinc,
            );
            describe(
                "  stop-and-go, cross",
                wrong.cross,
                TARGET.1,
                cells.cross,
                sinc,
            );
            let (there, peak) = (
                at(&STOP_AND_GO, TARGET),
                at(&STOP_AND_GO, (wrong.along.peak, wrong.cross.peak)),
            );
            println!(
                "    at the target: {:.3}; at the peak: {:.4}, phase {:+.4} rad",
                there.norm(),
                peak.norm(),
                peak.arg()
            );
            // On the ground of an orbit it appears shorter by about the ratio of the
            // radii, as the echo is matched by its Doppler frequency.
            let middle = scene.trajectory.len() / 2;
            let v = scene.trajectory.velocity(middle);
            let position = scene.trajectory.positions()[middle];
            let range = position.distance(target);
            let flown = v.norm() * range / nisar_bp::geometry::SPEED_OF_LIGHT;
            println!("    distance flown / 2 = {flown:.2} m");
            let shift = wrong.along.peak - TARGET.0;
            assert!((-24.0..-20.0).contains(&shift));
            if name == "line" {
                assert!((shift + flown).abs() < PEAK_TOL);
            }
            assert!(there.norm() < 0.3);

            let right = look(TARGET, &EXACT);
            check_axis(
                "  corrected, along",
                right.along,
                TARGET.0,
                cells.along,
                sinc,
            );
            check_axis(
                "  corrected, cross",
                right.cross,
                TARGET.1,
                cells.cross,
                sinc,
            );
            let value = at(&EXACT, TARGET);
            println!(
                "    at the target: {:.4}, phase {:+.4} rad",
                value.norm(),
                value.arg()
            );
            assert!(value.arg().abs() < PEAK_PHASE_TOL);
            assert!((value.norm() - 1.0).abs() < 5e-3);
        }
    }
}

/// Far from the reference point of the delay, and with a trajectory known only at
/// the pulses, as from a product.
#[test]
fn wide_swath_and_sampled_trajectory() {
    let params = RadarParams::default();
    let mut scene = Scene::earth_fixed_orbit(&params, 98.4, 45.0, None);
    let targets: Vec<Vec3> = [-100e3, 0.0, 110e3]
        .map(|c| scene.ground.point(300.0, c))
        .into();
    // Kept short in time: only every 8th pulse.
    let every: Vec<usize> = (0..scene.trajectory.len()).step_by(8).collect();
    let times: Vec<f64> = every.iter().map(|&n| scene.trajectory.times()[n]).collect();
    let analytic = scene.trajectory.clone();
    let path = |t| analytic.position_at(t);
    scene.trajectory =
        Trajectory::from_path(times.clone(), path).with_frame_rotation(analytic.frame_rotation());
    let units: Vec<PointTarget> = targets.iter().map(|&t| PointTarget::unit(t)).collect();
    let axis = axis(&params, &scene, &targets, 100.0);
    let data = simulate_with(
        &scene.trajectory,
        &units,
        axis,
        &SimConfig::new(&params),
        Timing::LightTime,
    );
    // Now from the pulses alone.
    scene.trajectory = Trajectory::new(times.clone(), times.iter().map(|&t| path(t)).collect());
    for (value, target) in focus(&data, &scene, &targets, &EXACT).iter().zip(&targets) {
        println!(
            "range {:.0} km: {:.4}, phase {:+.4} rad",
            scene.trajectory.positions()[every.len() / 2].distance(*target) / 1e3,
            value.norm(),
            value.arg()
        );
        // The other targets are 100 km away, their sidelobes below 1e-4.
        assert!((value - Complex64::ONE).norm() < PEAK_PHASE_TOL);
    }
}

#[test]
fn vulkan_agrees_on_exact_timing() {
    let Some(single) = vulkan(VulkanConfig::default()) else {
        return;
    };
    let double = vulkan(VulkanConfig {
        precision: Precision::F64,
        ..VulkanConfig::default()
    });
    for bandwidth in [20e6, 80e6] {
        let params = RadarParams {
            range_bandwidth: bandwidth,
            ..RadarParams::default()
        };
        let scene = Scene::earth_fixed_orbit(&params, 98.4, 45.0, None);
        let at = (61.7, -48.2);
        let target = scene.ground.point(at.0, at.1);
        let data = echoes(&params, &scene, target, false);
        let mut pixels = grid(&scene, (0.0, 0.0), 41, 6.0).pixels();
        pixels.extend(grid(&scene, at, 31, 0.6).pixels());
        pixels.push(target);
        for (name, vulkan) in [("f32", Some(&single)), ("f64", double.as_ref())] {
            let Some(vulkan) = vulkan else { continue };
            let label = format!("{name}, {} MHz", bandwidth / 1e6);
            let (image, _) = check_vulkan(&label, vulkan, &scene, &data, &pixels, &EXACT);
            let peak = image[pixels.len() - 1];
            println!(
                "  at the target: {:.5}, phase {:+.5} rad",
                peak.norm(),
                peak.arg()
            );
            assert!((peak - Complex64::ONE).norm() < 5e-3, "{peak}");
        }
    }
}
