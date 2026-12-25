//! Selection of the pulses for each pixel by the azimuth beam, on long strips.
//!
//! The simulated antenna is isotropic: every pulse holds echoes of every target. So
//! the resolution is that of the processed beam only if the processor selects the
//! right pulses. Run with `cargo test --test aperture -- --nocapture` for the values.

mod common;

use std::{f64::consts::PI, time::Instant};

use common::*;
use nisar_bp::{
    analysis::{
        AxisResponse, CutSpec, IdealResponse, ImageDifference, ResolutionCells, measure_profile,
    },
    aperture::{BackprojectionConfig, Beam, Correction, Normalisation},
    bp_cpu,
    bp_vulkan::{Precision, VulkanConfig},
    data::{RangeAxis, RangeCompressedData},
    geometry::{SPEED_OF_LIGHT, Timing, Vec3},
    interp::SincInterpolator,
    params::RadarParams,
    scene::Scene,
    sim::{PointTarget, RangeWindow, SimConfig, simulate_with},
};
use num_complex::Complex64;
use rayon::prelude::*;

const RECT: RangeWindow = RangeWindow::Rectangular;
const HAMMING: RangeWindow = RangeWindow::RaisedCosine { alpha: 0.54 };

/// Two-way beamwidth of the antenna, rad.
fn full_beam(params: &RadarParams) -> f64 {
    params.wavelength() / params.antenna_length
}

fn strip(params: &RadarParams, n_pulses: usize) -> Scene {
    Scene::earth_fixed_orbit(params, 98.4, 45.0, Some(n_pulses))
}

/// Exactly timed echoes of unit targets, with room for pixels within `radius` m.
fn echoes(
    params: &RadarParams,
    scene: &Scene,
    targets: &[Local],
    radius: f64,
) -> RangeCompressedData {
    let points: Vec<Vec3> = targets
        .iter()
        .map(|&(a, c)| scene.ground.point(a, c))
        .collect();
    let targets: Vec<PointTarget> = points.iter().copied().map(PointTarget::unit).collect();
    simulate_with(
        &scene.trajectory,
        &targets,
        axis(params, scene, &points, radius),
        &SimConfig::new(params),
        Timing::LightTime,
    )
}

fn cells(params: &RadarParams, scene: &Scene, target: Local, beam: &Beam) -> ResolutionCells {
    ResolutionCells::for_beam(
        &scene.trajectory,
        &scene.ground,
        target,
        params.wavelength(),
        params.range_bandwidth,
        beam,
    )
}

/// Along-track cell from vectors only: the pulses within the beam by their angle,
/// and the angle that these span at the target.
fn textbook_along(params: &RadarParams, scene: &Scene, target: Local, beam: &Beam) -> f64 {
    let x = scene.ground.point(target.0, target.1);
    let along = (scene.ground.point(target.0 + 0.5, target.1)
        - scene.ground.point(target.0 - 0.5, target.1))
    .normalized();
    let t = &scene.trajectory;
    let k: Vec<f64> = (0..t.len())
        .filter(|&n| {
            let sine = (x - t.positions()[n])
                .normalized()
                .dot(t.velocity(n).normalized());
            (sine - beam.centre).abs() <= 0.5 * beam.width
        })
        .map(|n| (t.positions()[n] - x).normalized().dot(along))
        .collect();
    let n = k.len() as f64;
    params.wavelength() / (2.0 * (k[k.len() - 1] - k[0]).abs() * n / (n - 1.0))
}

#[test]
fn each_target_of_a_strip_has_the_resolution_of_the_beam() {
    let params = RadarParams::default();
    // Five apertures: 14 s, 94 km on the ground.
    let scene = strip(&params, 26_000);
    // The outermost still get their full aperture.
    let targets = [
        (-36e3, 300.0),
        (-15.5e3, -700.0),
        (12.3, 34.5),
        (14e3, 150.0),
        (36e3, -400.0),
    ];
    let data = echoes(&params, &scene, &targets, 300.0);
    let sinc = IdealResponse::of(RECT);
    let full = full_beam(&params);
    let some = [targets[1], targets[4]];
    for (width, window, targets) in [
        (full, RECT, &targets[..]),
        (0.5 * full, RECT, &some),
        (full, HAMMING, &some),
    ] {
        let beam = Beam::from_angles(0.0, width).with_window(window);
        let config = BackprojectionConfig::for_beam(beam);
        println!("beam {:.3} deg, {window:?}", width.to_degrees());
        let azimuth = IdealResponse::of(window);
        for &target in targets {
            let cells = cells(&params, &scene, target, &beam);
            let textbook = textbook_along(&params, &scene, target, &beam);
            assert!((cells.along / textbook - 1.0).abs() < 1e-3, "{textbook}");
            let pulses = beam.weights(&scene.trajectory, scene.ground.point(target.0, target.1));
            let used = pulses.iter().filter(|&&w| w > 0.0).count();
            let r = measure(&data, &scene, target, &cells, (azimuth, sinc), &config);
            println!(" target {target:?}: {used} pulses");
            check_axis("  along", r.along, target.0, cells.along, azimuth);
            check_axis("  cross", r.cross, target.1, cells.cross, sinc);
            let at = scene.ground.point(target.0, target.1);
            let value = focus(&data, &scene, &[at], &config)[0];
            println!(
                "  at the target: {:.4}, {:+.4} rad",
                value.norm(),
                value.arg()
            );
            assert!((value - Complex64::ONE).norm() < 5e-3, "{value}");
        }
    }
}

/// Amplitudes do not depend on how many pulses contribute, not even where the data
/// end in the middle of the aperture.
#[test]
fn normalised_amplitudes() {
    let params = RadarParams::default();
    let scene = strip(&params, 6000);
    let edge = {
        // Below the last pulse, seen by half of its aperture.
        let ahead = scene.trajectory.positions()[5999] - scene.trajectory.positions()[3000];
        ahead.dot(scene.ground.frame.along) * params.earth_radius
            / (params.earth_radius + params.altitude)
    };
    let targets = [(0.0, 0.0), (edge, 200.0)];
    let data = echoes(&params, &scene, &targets, 100.0);
    let pixels = targets.map(|(a, c)| scene.ground.point(a, c));
    for (width, window) in [
        (0.25, RECT),
        (0.5, RECT),
        (0.5, HAMMING),
        (1.0, RECT),
        (1.0, HAMMING),
    ] {
        let beam = Beam::from_angles(0.0, width * full_beam(&params)).with_window(window);
        let config = BackprojectionConfig::for_beam(beam);
        let plain = BackprojectionConfig {
            normalisation: Normalisation::None,
            ..config
        };
        let normalised = focus(&data, &scene, &pixels, &config);
        let sums = focus(&data, &scene, &pixels, &plain);
        println!(
            "{width} beams, {window:?}: normalised {:.4} and {:.4}, sums {:.0} and {:.0}",
            normalised[0].norm(),
            normalised[1].norm(),
            sums[0].norm(),
            sums[1].norm()
        );
        for i in 0..2 {
            assert!((normalised[i] - Complex64::ONE).norm() < 5e-3);
            let weights: f64 = beam.weights(&scene.trajectory, pixels[i]).iter().sum();
            assert!((sums[i] - normalised[i] * weights).norm() < 1e-6 * weights);
        }
        assert!((sums[1].norm() / sums[0].norm() - 0.5).abs() < 0.05);
    }
    // Never seen.
    let far = scene.ground.point(500e3, 0.0);
    let beam = Beam::from_angles(0.0, full_beam(&params));
    let zero = focus(&data, &scene, &[far], &BackprojectionConfig::for_beam(beam))[0];
    assert_eq!(zero, Complex64::ZERO);
}

/// The magnitude along a cut through a target, by summing the ideal range response
/// over the pulses that a plain comparison of angles selects. This involves
/// neither the data nor the processor.
fn model(
    params: &RadarParams,
    scene: &Scene,
    target: Vec3,
    pixels: &[Vec3],
    beam: &Beam,
) -> Vec<f64> {
    let t = &scene.trajectory;
    let headings: Vec<Vec3> = (0..t.len()).map(|n| t.velocity(n).normalized()).collect();
    let position = |n: usize, x: Vec3| {
        ((x - t.positions()[n]).normalized().dot(headings[n]) - beam.centre) / beam.width
    };
    // Those that see the target or are close to that; the cuts are short.
    let near: Vec<usize> = (0..t.len())
        .filter(|&n| position(n, target).abs() < 0.6)
        .collect();
    pixels
        .par_iter()
        .map(|&x| {
            let mut sum = Complex64::ZERO;
            for &n in &near {
                let q = position(n, x);
                if q.abs() > 0.5 {
                    continue;
                }
                let d = t.two_way_range(n, x, Timing::LightTime)
                    - t.two_way_range(n, target, Timing::LightTime);
                let envelope = RECT.response(d * 2.0 * params.range_bandwidth / SPEED_OF_LIGHT);
                sum += Complex64::cis(4.0 * PI * d / params.wavelength())
                    * (envelope * beam.window.weight(q));
            }
            sum.norm()
        })
        .collect()
}

/// A beam that points far ahead or behind, with a Doppler centroid of several kHz.
/// Its ground resolution cell is a skewed parallelogram, for which the textbook
/// figures do not hold; the expected figures are those of the model.
#[test]
fn squinted_beams() {
    let params = RadarParams::default();
    let scene = strip(&params, 26_000);
    let speed = scene.trajectory.velocity(13_000).norm();
    let hertz = 2.0 * speed / params.wavelength();
    let vulkan = vulkan(VulkanConfig::default());
    for squint in [1.0f64, 3.0, -3.0] {
        let beam = Beam::from_doppler(
            hertz * squint.to_radians().sin(),
            hertz * 0.5 * full_beam(&params),
            params.wavelength(),
            speed,
        );
        // Such that the beam passes over it near the middle of the strip.
        let target = (940e3 * squint.to_radians().tan(), 0.0);
        let data = echoes(&params, &scene, &[target], 500.0);
        let config = BackprojectionConfig::for_beam(beam);
        let cells = cells(&params, &scene, target, &beam);
        let x = scene.ground.point(target.0, target.1);
        let sinc = IdealResponse::of(RECT);
        println!(
            "squint {squint} deg, Doppler centroid {:.0} Hz, PRF {:.0} Hz",
            hertz * beam.centre,
            params.prf
        );
        let r = measure(&data, &scene, target, &cells, (sinc, sinc), &config);
        for (name, measured, cell, nominal, point) in [
            (
                "along",
                r.along,
                cells.along,
                target.0,
                (&|d| scene.ground.point(target.0 + d, target.1)) as &dyn Fn(f64) -> Vec3,
            ),
            ("cross", r.cross, cells.cross, target.1, &|d| {
                scene.ground.point(target.0, target.1 + d)
            }),
        ] {
            describe(&format!("  {name}"), measured, nominal, cell, sinc);
            let spec = CutSpec::for_first_null(cell);
            let pixels: Vec<Vec3> = spec.offsets().map(point).collect();
            let magnitude = model(&params, &scene, x, &pixels, &beam);
            let expected: AxisResponse = measure_profile(&magnitude, spec.spacing).unwrap();
            println!(
                "    model: width {:.3}, PSLR {:.2}, ISLR {:.2}",
                expected.width, expected.pslr_db, expected.islr_db
            );
            assert!((measured.peak - nominal).abs() < PEAK_TOL);
            assert!((measured.width / expected.width - 1.0).abs() < 2e-3);
            assert!((measured.pslr_db - expected.pslr_db).abs() < 0.03);
            assert!((measured.islr_db - expected.islr_db).abs() < 0.03);
        }
        let value = focus(&data, &scene, &[x], &config)[0];
        println!(
            "  at the target: {:.4}, {:+.4} rad",
            value.norm(),
            value.arg()
        );
        assert!((value - Complex64::ONE).norm() < 5e-3);
        if let Some(vulkan) = &vulkan {
            let pixels = grid(&scene, target, 31, 7.0).pixels();
            check_vulkan("  Vulkan", vulkan, &scene, &data, &pixels, &config);
        }
    }
}

/// All new modes, on several tile sizes, with a second target far away, and with
/// limits that split tiles and apertures between batches.
#[test]
fn vulkan_agrees_with_the_cpu() {
    let params = RadarParams::default();
    let scene = strip(&params, 12_000);
    let targets = [(61.7, -48.2), (9e3, 40.0)];
    let data = echoes(&params, &scene, &targets, 300.0);
    let mut pixels = Vec::new();
    for target in targets {
        pixels.extend(grid(&scene, target, 25, 11.0).pixels());
        pixels.extend(grid(&scene, target, 21, 0.7).pixels());
    }
    // Everywhere along the strip and beyond, where the aperture is incomplete.
    pixels.extend((-150..150).map(|i| scene.ground.point(f64::from(i) * 311.0, 25.0)));

    let full = full_beam(&params);
    let beam = |squint: f64, width: f64| Beam::from_angles(squint * full, width * full);
    let normalised = BackprojectionConfig::for_beam;
    let modes = [
        ("full beam", normalised(beam(0.0, 1.0))),
        ("Hamming", normalised(beam(0.0, 0.8).with_window(HAMMING))),
        ("squinted", normalised(beam(0.4, 0.3))),
        (
            "Hamming, stop-and-go, not normalised",
            BackprojectionConfig {
                timing: Timing::StopAndGo,
                beam: Some(beam(-0.2, 0.4).with_window(HAMMING)),
                normalisation: Normalisation::None,
            },
        ),
        (
            "all pulses, normalised",
            BackprojectionConfig {
                normalisation: Normalisation::Weights,
                ..BackprojectionConfig::default()
            },
        ),
    ];
    let base = VulkanConfig::default();
    let devices = [
        ("f32", base.clone()),
        (
            "f32, tiny limits, staging",
            VulkanConfig {
                max_buffer_bytes: 128 << 10,
                max_workgroups: 5,
                force_staging: true,
                ..base.clone()
            },
        ),
        (
            "f64",
            VulkanConfig {
                precision: Precision::F64,
                ..base
            },
        ),
    ];
    for (device, config) in devices {
        let Some(vulkan) = vulkan(config) else {
            continue;
        };
        for (i, (mode, config)) in modes.iter().enumerate() {
            // The slow ones show enough with the most demanding mode.
            if device != "f32" && i != 1 {
                continue;
            }
            let label = format!("{device}, {mode}");
            let (_, stats) = check_vulkan(&label, &vulkan, &scene, &data, &pixels, config);
            let all = (pixels.len() * data.n_pulses()) as f64;
            println!(
                "  {:.1} % of all pixel pulses, {} batches, {} dispatches",
                100.0 * stats.pixel_pulses as f64 / all,
                stats.pulse_batches,
                stats.dispatches
            );
        }
    }
}

/// Neither the size of the tiles nor the order of the pixels matters.
#[test]
fn result_does_not_depend_on_the_tiles() {
    let params = RadarParams::default();
    let scene = strip(&params, 8000);
    let target = (50.0, 20.0);
    let data = echoes(&params, &scene, &[target], 700.0);
    let mut pixels = grid(&scene, (0.0, 0.0), 71, 9.0).pixels();
    pixels.extend(grid(&scene, target, 21, 0.7).pixels());
    let beam = Beam::from_angles(0.0, 0.6 * full_beam(&params)).with_window(HAMMING);
    let config = BackprojectionConfig::for_beam(beam);
    let interpolator = SincInterpolator::default();
    let mut first: Option<Vec<Complex64>> = None;
    for (tolerance, max_pulses, reversed) in [
        (0.01, 1024, false),
        (0.01, 700, true),
        (0.002, 1024, false),
        (0.0045, 333, false),
        (0.03, 1024, false),
    ] {
        let Some(vulkan) = vulkan(VulkanConfig {
            phase_tolerance: tolerance,
            max_pulses_per_batch: max_pulses,
            ..VulkanConfig::default()
        }) else {
            return;
        };
        let mut order = pixels.clone();
        if reversed {
            order.reverse();
        }
        let (mut image, stats) = vulkan
            .backproject_with(&data, &scene.trajectory, &order, &interpolator, &config)
            .unwrap();
        if reversed {
            image.reverse();
        }
        let extent = vulkan.tile_extent(params.wavelength());
        match &first {
            None => first = Some(image),
            Some(first) => {
                let difference = ImageDifference::new(&image, first);
                println!("tiles of {extent:.0} m ({}): {difference}", stats.tiles);
                assert!(difference.max_phase < GPU_PHASE_TOL);
                assert!(difference.max_magnitude < GPU_MAGNITUDE_TOL);
                assert!(difference.max_error < 1e-3);
            }
        }
    }
}

/// How much work the selection saves on a strip. The times printed are those of whatever device this runs on.
#[test]
fn selection_skips_most_of_a_strip() {
    let Some(vulkan) = vulkan(VulkanConfig::default()) else {
        return;
    };
    let params = RadarParams::default();
    let scene = strip(&params, 40_000);
    let data = echoes(&params, &scene, &[(0.0, 0.0)], 300.0);
    // Patches spread over 100 km along the track. A whole image has as many pixels in
    // each tile, but would take too long here.
    let pixels: Vec<Vec3> = (-5..5)
        .flat_map(|i| grid(&scene, (f64::from(i) * 10e3 + 5e3, 0.0), 16, 7.0).pixels())
        .collect();
    let interpolator = SincInterpolator::default();
    let beam = BackprojectionConfig::for_beam(Beam::from_angles(0.0, full_beam(&params)));
    let all = BackprojectionConfig { beam: None, ..beam };
    let mut results = Vec::new();
    for (name, config) in [("all pulses", all), ("beam", beam)] {
        // The first run finds the speed of the device.
        let run = || {
            let start = Instant::now();
            let trajectory = &scene.trajectory;
            let (_, stats) = vulkan
                .backproject_with(&data, trajectory, &pixels, &interpolator, &config)
                .unwrap();
            (stats, start.elapsed().as_secs_f64())
        };
        run();
        let (stats, seconds) = run();
        println!(
            "{name}: {:.2e} pixel pulses, {seconds:.3} s, {} dispatches",
            stats.pixel_pulses as f64, stats.dispatches
        );
        results.push((stats.pixel_pulses as f64, seconds));
    }
    let used: f64 = pixels
        .iter()
        .step_by(97)
        .map(|&x| {
            let weights = beam.beam.unwrap().weights(&scene.trajectory, x);
            weights.iter().filter(|&&w| w > 0.0).count() as f64
        })
        .sum::<f64>()
        / pixels.iter().step_by(97).count() as f64;
    let work = results[0].0 / results[1].0;
    println!(
        "work reduced {work:.2} times (ideal {:.2}), time {:.2} times",
        40_000.0 / used,
        results[0].1 / results[1].1
    );
    // Nothing to do at all.
    let unseen = [scene.ground.point(500e3, 0.0); 3];
    let (image, stats) = vulkan
        .backproject_with(&data, &scene.trajectory, &unseen, &interpolator, &beam)
        .unwrap();
    assert_eq!(image, [Complex64::ZERO; 3]);
    assert_eq!((stats.dispatches, stats.pixel_pulses), (0, 0));
    // Tiles are small compared with the beam, so little more than necessary is done.
    assert!(work > 0.9 * 40_000.0 / used);
}

/// Corrections that differ from pixel to pixel by far more than they do in practice.
fn corrections(n: usize, width: f64) -> Vec<Correction> {
    let part = |i: usize, k: usize| (i * k % 97) as f64 / 96.0 - 0.5;
    let correction = |i| Correction {
        delay: 3.0 + 4.0 * part(i, 31),
        squint: 0.2 * width * part(i, 59),
    };
    (0..n).map(correction).collect()
}

/// A delay is a shift of the range axis and a phase, and a squint is another beam: both
/// can be had without corrections, one pixel at a time.
#[test]
fn corrections_of_the_pixels() {
    let params = RadarParams::default();
    let scene = strip(&params, 6000);
    let target = (50.0, 20.0);
    let data = echoes(&params, &scene, &[target], 200.0);
    let pixels = grid(&scene, target, 7, 3.0).pixels();
    let width = 0.6 * full_beam(&params);
    let beam = Beam::from_angles(0.0, width).with_window(HAMMING);
    let config = BackprojectionConfig::for_beam(beam);
    let interpolator = SincInterpolator::default();
    let corrections = corrections(pixels.len(), beam.width);
    let image = bp_cpu::backproject_corrected(
        &data,
        &scene.trajectory,
        &pixels,
        &corrections,
        &interpolator,
        &config,
    );
    let one_by_one: Vec<Complex64> = pixels
        .iter()
        .zip(&corrections)
        .map(|(&x, c)| {
            let axis = data.range_axis();
            let shifted = RangeAxis {
                start: axis.start - c.delay,
                ..*axis
            };
            let samples = (0..data.n_pulses()).flat_map(|n| data.pulse(n).to_vec());
            let shifted = RangeCompressedData::new(samples.collect(), shifted, params.wavelength());
            let turned = Beam {
                centre: beam.centre + c.squint,
                ..beam
            };
            let config = BackprojectionConfig::for_beam(turned);
            let phase = 4.0 * PI * c.delay / params.wavelength();
            focus(&shifted, &scene, &[x], &config)[0] * Complex64::cis(phase)
        })
        .collect();
    let peak = one_by_one.iter().map(|v| v.norm()).fold(0.0, f64::max);
    assert!(peak > 0.0);
    for (a, b) in image.iter().zip(&one_by_one) {
        assert!((a - b).norm() < 1e-6 * peak, "{a} {b}");
    }
}

/// In both precisions, and without corrections where these are all zero.
#[test]
fn vulkan_agrees_with_the_cpu_on_corrections() {
    let params = RadarParams::default();
    let scene = strip(&params, 8000);
    let target = (61.7, -48.2);
    let data = echoes(&params, &scene, &[target], 400.0);
    let mut pixels = grid(&scene, target, 25, 11.0).pixels();
    pixels.extend(grid(&scene, target, 21, 0.7).pixels());
    let beam = Beam::from_angles(0.0, 0.6 * full_beam(&params)).with_window(HAMMING);
    let config = BackprojectionConfig::for_beam(beam);
    let interpolator = SincInterpolator::default();
    let corrections = corrections(pixels.len(), beam.width);
    let reference = bp_cpu::backproject_corrected(
        &data,
        &scene.trajectory,
        &pixels,
        &corrections,
        &interpolator,
        &config,
    );
    for (precision, phase, magnitude, error) in [
        (
            Precision::F32,
            GPU_PHASE_TOL,
            GPU_MAGNITUDE_TOL,
            GPU_ERROR_TOL,
        ),
        (Precision::F64, 1e-4, 1e-4, 1e-4),
    ] {
        let Some(vulkan) = vulkan(VulkanConfig {
            precision,
            ..VulkanConfig::default()
        }) else {
            continue;
        };
        let run = |corrections: &[Correction]| {
            let track = &scene.trajectory;
            let run = vulkan.backproject_corrected(
                &data,
                track,
                &pixels,
                corrections,
                &interpolator,
                &config,
            );
            run.unwrap().0
        };
        let difference = ImageDifference::new(&run(&corrections), &reference);
        println!("{precision:?}: {difference}");
        assert!(difference.bright > 0);
        assert!(difference.max_phase < phase);
        assert!(difference.max_magnitude < magnitude);
        assert!(difference.max_error < error);
        // Dispatches are sized by the time they take, so on a busy machine two runs of the
        // same differ by rounding, too: some 1e-6.
        let zero = run(&vec![Correction::default(); pixels.len()]);
        let same = ImageDifference::new(&zero, &run(&[]));
        println!("  corrections of zero: {same}");
        assert!(same.max_error < 1e-5);
    }
}
