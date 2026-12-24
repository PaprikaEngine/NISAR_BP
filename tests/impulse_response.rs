//! Point-target impulse response against theory.
//!
//! Expected resolutions come from the scene geometry, expected shapes from the
//! textbook figures. Run with `cargo test -- --nocapture` to see the values.

use nisar_bp::{
    analysis::{
        AxisResponse, CutSpec, IdealResponse, ImpulseResponse, ResolutionCells,
        measure_point_target, measure_profile,
    },
    data::RangeAxis,
    geometry::{SPEED_OF_LIGHT, Vec3},
    interp::SincInterpolator,
    params::RadarParams,
    scene::Scene,
    sim::{PointTarget, RangeWindow, SimConfig, simulate},
};

/// Off the scene centre, so that the peak position has to be found.
const TARGET: (f64, f64) = (7.3, -11.9);

const HAMMING: RangeWindow = RangeWindow::RaisedCosine { alpha: 0.54 };

/// Tolerances. The theory neglects range migration across the cuts, which leaves
/// widths alone but lowers the along-track sidelobes a little (by up to 0.15 dB
/// of ISLR at 80 MHz, see [`range_migration_explains_the_wideband_sidelobes`]),
/// and the non-uniformity of the aperture, which is far smaller.
const PEAK_TOL: f64 = 0.02; // m
const WIDTH_TOL: f64 = 0.01; // relative
const PSLR_TOL: f64 = 0.2; // dB
const ISLR_TOL: f64 = 0.2; // dB

/// -3 dB width in cells, PSLR and ISLR (±10 first-null distances) of a sinc.
const SINC: (f64, f64, f64) = (0.885_893, -13.261, -10.158);

/// Sine of the incidence angle at the target and the angular extent of the
/// aperture projected on the ground, from vectors only. This is independent of
/// [`ResolutionCells`], which differentiates ranges numerically.
fn textbook_cells(params: &RadarParams, scene: &Scene, orbit: bool) -> (f64, f64) {
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let up = if orbit {
        target.normalized()
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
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

fn measure(
    params: &RadarParams,
    scene: &Scene,
    window: RangeWindow,
    cells: ResolutionCells,
) -> ImpulseResponse {
    let along = CutSpec::for_first_null(cells.along);
    let cross = CutSpec::for_first_null(IdealResponse::of(window).first_null * cells.cross);
    let positions = scene.trajectory.positions();
    // Where the measurement starts looking: well off the peak, in the main lobe.
    let nominal = (TARGET.0 - 0.3 * cells.along, TARGET.1 + 0.3 * cells.cross);
    let ends: Vec<Vec3> = along
        .extremes()
        .map(|a| scene.ground.point(nominal.0 + a, TARGET.1))
        .into_iter()
        .chain(
            cross
                .extremes()
                .map(|c| scene.ground.point(TARGET.0, nominal.1 + c)),
        )
        .collect();
    let axis = RangeAxis::covering(
        positions,
        &ends,
        params.range_spacing(),
        SincInterpolator::default().taps() + 16,
    );
    let config = SimConfig {
        window,
        ..SimConfig::new(params)
    };
    let target = PointTarget::unit(scene.ground.point(TARGET.0, TARGET.1));
    let data = simulate(&scene.trajectory, &[target], axis, &config);
    measure_point_target(&data, positions, &scene.ground, nominal, along, cross).unwrap()
}

fn check_axis(label: &str, r: AxisResponse, position: f64, cell: f64, ideal: (f64, f64, f64)) {
    let (width, pslr, islr) = (ideal.0 * cell, ideal.1, ideal.2);
    println!(
        "{label}: peak error {:+.4} m, width {:.3} m (theory {width:.3}, {:+.2} %), \
         PSLR {:.2} (theory {pslr:.2}), ISLR {:.2} (theory {islr:.2})",
        r.peak - position,
        r.width,
        100.0 * (r.width / width - 1.0),
        r.pslr_db,
        r.islr_db,
    );
    assert!((r.peak - position).abs() < PEAK_TOL, "{label}: peak");
    assert!((r.width / width - 1.0).abs() < WIDTH_TOL, "{label}: width");
    assert!((r.pslr_db - pslr).abs() < PSLR_TOL, "{label}: PSLR");
    assert!((r.islr_db - islr).abs() < ISLR_TOL, "{label}: ISLR");
}

/// Runs both trajectories; `range` holds the ideal figures of `window`.
fn check(bandwidth: f64, window: RangeWindow, range: (f64, f64, f64)) -> [ImpulseResponse; 2] {
    let params = RadarParams {
        range_bandwidth: bandwidth,
        ..RadarParams::default()
    };
    let scenes = [
        ("line", false, Scene::straight_line(&params, None)),
        ("orbit", true, Scene::circular_orbit(&params, None)),
    ];
    scenes.map(|(name, orbit, scene)| {
        let cells = ResolutionCells::new(
            &scene.trajectory,
            &scene.ground,
            TARGET,
            params.wavelength(),
            bandwidth,
        );
        let (along, cross) = textbook_cells(&params, &scene, orbit);
        println!(
            "{name}, {} MHz, {window:?}: {} pulses, cells {:.3} x {:.3} m, incidence {:.3} deg",
            bandwidth / 1e6,
            scene.trajectory.len(),
            cells.along,
            cells.cross,
            cells.sin_incidence.asin().to_degrees(),
        );
        assert!((cells.along / along - 1.0).abs() < 1e-3, "{along}");
        assert!((cells.cross / cross - 1.0).abs() < 1e-3, "{cross}");

        let r = measure(&params, &scene, window, cells);
        check_axis("  along", r.along, TARGET.0, cells.along, SINC);
        check_axis("  cross", r.cross, TARGET.1, cells.cross, range);
        r
    })
}

#[test]
fn unweighted_20_mhz() {
    check(20e6, RangeWindow::Rectangular, SINC);
}

#[test]
fn unweighted_40_mhz() {
    check(40e6, RangeWindow::Rectangular, SINC);
}

#[test]
fn unweighted_80_mhz() {
    check(80e6, RangeWindow::Rectangular, SINC);
}

#[test]
fn hamming_range_window() {
    // Width and PSLR from the literature (Harris 1978: 1.30 cells, -43 dB); ISLR
    // by this crate's definition, applied to the analytic response.
    let ideal = (1.303, -42.7, IdealResponse::of(HAMMING).islr_db);
    println!("Hamming ideal: {:?}", IdealResponse::of(HAMMING));
    let hamming = check(20e6, HAMMING, ideal);
    let flat = check(20e6, RangeWindow::Rectangular, SINC);
    for (h, f) in hamming.iter().zip(&flat) {
        assert!(h.cross.width > 1.4 * f.cross.width);
        assert!(h.cross.pslr_db < f.cross.pslr_db - 25.0);
    }
}

/// At wide bandwidths the along-track sidelobes drop below those of a sinc. The
/// pixels of a long cut are at different ranges from each pulse than the target,
/// so the narrow range response no longer weights all pulses equally. Summing
/// that response over the exact ranges, without the data or the interpolator,
/// must reproduce what the back-projector measures.
#[test]
fn range_migration_explains_the_wideband_sidelobes() {
    for bandwidth in [80e6, 200e6] {
        let params = RadarParams {
            range_bandwidth: bandwidth,
            ..RadarParams::default()
        };
        let scene = Scene::circular_orbit(&params, None);
        let cells = ResolutionCells::new(
            &scene.trajectory,
            &scene.ground,
            TARGET,
            params.wavelength(),
            bandwidth,
        );
        let measured = measure(&params, &scene, RangeWindow::Rectangular, cells).along;

        let positions = scene.trajectory.positions();
        let target = scene.ground.point(TARGET.0, TARGET.1);
        let spec = CutSpec::for_first_null(cells.along);
        let magnitude: Vec<f64> = (-550..=550)
            .map(|i| {
                let pixel = scene
                    .ground
                    .point(TARGET.0 + f64::from(i) * spec.spacing, TARGET.1);
                let (mut re, mut im) = (0.0, 0.0);
                for p in positions {
                    let d = p.distance(pixel) - p.distance(target);
                    let envelope =
                        RangeWindow::Rectangular.response(d * 2.0 * bandwidth / SPEED_OF_LIGHT);
                    let (sin, cos) =
                        (4.0 * std::f64::consts::PI * d / params.wavelength()).sin_cos();
                    re += envelope * cos;
                    im += envelope * sin;
                }
                f64::hypot(re, im)
            })
            .collect();
        let model = measure_profile(&magnitude, spec.spacing).unwrap();
        println!(
            "{} MHz: PSLR {:.3} (model {:.3}), ISLR {:.3} (model {:.3})",
            bandwidth / 1e6,
            measured.pslr_db,
            model.pslr_db,
            measured.islr_db,
            model.islr_db
        );
        assert!((measured.width / model.width - 1.0).abs() < 1e-3);
        assert!((measured.pslr_db - model.pslr_db).abs() < 0.02);
        assert!((measured.islr_db - model.islr_db).abs() < 0.02);
        assert!(measured.islr_db < SINC.2 - 0.1);
    }
}
