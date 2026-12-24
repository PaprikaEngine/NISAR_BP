//! Focusing in an Earth-fixed frame: a circular inertial orbit around a rotating
//! Earth, whose path in that frame is neither circular nor flown at constant speed.
//!
//! Run with `cargo test --test earth_fixed -- --nocapture` for the values.

mod common;

use common::*;
use nisar_bp::{
    analysis::{IdealResponse, ResolutionCells},
    aperture::BackprojectionConfig,
    geometry::{SPEED_OF_LIGHT, Timing, Vec3},
    params::RadarParams,
    scene::Scene,
    sim::{PointTarget, RangeWindow, SimConfig, simulate},
};

const TARGET: Local = (7.3, -11.9);

/// As in `impulse_response.rs`: from vectors only, independent of
/// [`ResolutionCells`], which differentiates ranges numerically.
fn textbook_cells(params: &RadarParams, scene: &Scene) -> (f64, f64) {
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let up = target.normalized();
    let along = scene.ground.point(TARGET.0 + 1.0, TARGET.1) - target;
    let along = (along - up * along.dot(up)).normalized();
    let positions = scene.trajectory.positions();
    let n = positions.len();
    let unit = |i: usize| (positions[i] - target).normalized();
    let sin_incidence = unit(n / 2).cross(up).norm();
    let delta_k = (unit(n - 1) - unit(0)).dot(along).abs() * n as f64 / (n - 1) as f64;
    (
        params.wavelength() / (2.0 * delta_k),
        SPEED_OF_LIGHT / (2.0 * params.range_bandwidth) / sin_incidence,
    )
}

/// Largest distance of the path from the one of constant velocity, and of constant
/// velocity and acceleration, that fit it best in the middle.
fn path_curvature(scene: &Scene) -> (f64, f64) {
    let t = &scene.trajectory;
    let h = 0.1;
    let [before, middle, after] = [-h, 0.0, h].map(|time| t.position_at(time));
    let v = (after - before) * (0.5 / h);
    let a = (after + before - middle * 2.0) * (1.0 / (h * h));
    let far = |model: &dyn Fn(f64) -> Vec3| {
        t.times()
            .iter()
            .zip(t.positions())
            .map(|(&time, p)| p.distance(model(time)))
            .fold(0.0, f64::max)
    };
    (
        far(&|time| middle + v * time),
        far(&|time| middle + v * time + a * (0.5 * time * time)),
    )
}

/// Stop-and-go here, to have the Earth's rotation alone; `timing.rs` has both.
#[test]
fn focuses_at_several_latitudes() {
    let sinc = IdealResponse::of(RangeWindow::Rectangular);
    let config = BackprojectionConfig::default();
    assert_eq!(config.timing, Timing::StopAndGo);
    for (latitude, bandwidth) in [(45.0, 20e6), (45.0, 80e6), (0.0, 20e6), (-65.0, 20e6)] {
        let params = RadarParams {
            range_bandwidth: bandwidth,
            ..RadarParams::default()
        };
        let scene = Scene::earth_fixed_orbit(&params, 98.4, latitude, None);
        let target = scene.ground.point(TARGET.0, TARGET.1);
        let cells = ResolutionCells::new(
            &scene.trajectory,
            &scene.ground,
            TARGET,
            params.wavelength(),
            bandwidth,
        );
        let (along, cross) = textbook_cells(&params, &scene);
        let (line, parabola) = path_curvature(&scene);
        println!(
            "platform at latitude {latitude}, target at {:.2}, {} MHz: {} pulses, speed \
             {:.1} m/s; path leaves a straight line by {line:.1} m, a parabola by \
             {parabola:.4} m; cells {:.3} x {:.3} m",
            (target.z / target.norm()).asin().to_degrees(),
            bandwidth / 1e6,
            scene.trajectory.len(),
            scene.trajectory.velocity(scene.trajectory.len() / 2).norm(),
            cells.along,
            cells.cross,
        );
        assert!((cells.along / along - 1.0).abs() < 1e-3, "{along}");
        assert!((cells.cross / cross - 1.0).abs() < 1e-3, "{cross}");

        let axis = axis(&params, &scene, &[target], 200.0);
        let targets = [PointTarget::unit(target)];
        let data = simulate(&scene.trajectory, &targets, axis, &SimConfig::new(&params));
        let r = measure(&data, &scene, TARGET, &cells, (sinc, sinc), &config);
        check_axis("  along", r.along, TARGET.0, cells.along, sinc);
        check_axis("  cross", r.cross, TARGET.1, cells.cross, sinc);
        let value = focus(&data, &scene, &[target], &config)[0] / data.n_pulses() as f64;
        println!(
            "  at the target: {:.5}, {:+.5} rad",
            value.norm(),
            value.arg()
        );
        assert!(value.arg().abs() < 1e-3 && (value.norm() - 1.0).abs() < 1e-3);
    }
}
