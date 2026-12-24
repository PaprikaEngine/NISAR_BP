//! Short kernels on upsampled data against the 32-tap reference, from raw echoes to
//! images, on the CPU and with Vulkan.
//!
//! Run with `cargo test --test interpolation -- --nocapture` to see the differences.

use nisar_bp::{
    analysis::ImageDifference,
    aperture::{BackprojectionConfig, Beam},
    bp_cpu,
    bp_vulkan::{Precision, VulkanBackprojector, VulkanConfig},
    data::{RangeAxis, RangeCompressedData},
    geometry::{Timing, Vec3},
    grid::GroundGrid,
    interp::Interpolation,
    params::RadarParams,
    rangecomp::{Chirp, Compressor, RawData, ReceiveWindow, SpectralWindow, upsample},
    raw_sim::{RawSimConfig, simulate_raw},
    scene::Scene,
    sim::{AzimuthPattern, PointTarget, RangeWindow, SimConfig, simulate_with},
    vulkan::{DeviceSelector, VulkanError},
};
use num_complex::{Complex32, Complex64};

const HAMMING: RangeWindow = RangeWindow::RaisedCosine { alpha: 0.54 };

fn parse(text: &str) -> Interpolation {
    text.parse().unwrap()
}

fn vulkan(config: VulkanConfig) -> Option<VulkanBackprojector> {
    let device =
        std::env::var("NISAR_BP_TEST_DEVICE").map_or(DeviceSelector::Best, |d| d.parse().unwrap());
    let float64 = config.precision == Precision::F64;
    match VulkanBackprojector::new(VulkanConfig { device, ..config }) {
        Ok(vulkan) => Some(vulkan),
        Err(VulkanError::Unavailable(e)) => {
            eprintln!("SKIPPED: {e}");
            None
        }
        Err(VulkanError::Unsupported(e)) if float64 => {
            eprintln!("SKIPPED: {e}");
            None
        }
        Err(e) => panic!("{e}"),
    }
}

/// One pulse with the echo of a point `delay` samples after the start of the window.
fn single_echo(chirp: &Chirp, rate: f64, len: usize, delay: f64) -> RawData {
    let samples = (0..len).map(|i| {
        let v = chirp.value((i as f64 - delay) / rate);
        Complex32::new(v.re as f32, v.im as f32)
    });
    let window = ReceiveWindow {
        start: 5e-3,
        sample_rate: rate,
        len,
    };
    RawData::new(samples.collect(), window, 0.24)
}

/// The compressed echo at any position is the same with all interpolations, also when it
/// lies near the ends of the output.
#[test]
fn upsampled_compression_gives_the_same_echo() {
    let params = RadarParams::default();
    let rate = params.range_oversampling * params.range_bandwidth;
    let chirp = Chirp::new(params.range_bandwidth);
    let replica = chirp.replica(rate);
    let lags = 600;
    let len = replica.samples.len() + lags - 1;
    let window = SpectralWindow {
        shape: RangeWindow::Rectangular,
        bandwidth: params.range_bandwidth,
    };
    // Start of the replica relative to the echo's delay.
    let origin = -replica.start * rate;
    for at in [300.37, 40.37, 559.71] {
        let mut peaks: Vec<(Interpolation, Vec<Complex64>)> = Vec::new();
        for text in ["32", "2x4", "2x6", "4x4"] {
            let interpolation = parse(text);
            let raw = single_echo(&chirp, rate, len, origin + at);
            let receive = *raw.window();
            let compressor = Compressor::new(receive, &replica, Some(window), true);
            let compressor = compressor.upsampling(interpolation);
            let data = compressor.compress(&raw).data;
            let kernel = interpolation.kernel();
            let factor = interpolation.factor() as f64;
            assert_eq!(
                data.range_axis().len,
                interpolation.factor() * (lags - 1) + 1
            );
            // Around the echo, between the samples.
            let values = (-40..=40).map(|i| {
                let position = (at + 0.13 * f64::from(i)) * factor;
                kernel.interpolate(data.pulse(0), position).unwrap()
            });
            peaks.push((interpolation, values.collect()));
        }
        let (_, reference) = &peaks[0];
        let peak = reference.iter().fold(0.0, |a: f64, v| a.max(v.norm()));
        assert!((peak - 1.0).abs() < 0.02, "{peak}");
        for (interpolation, values) in &peaks[1..] {
            let errors = values.iter().zip(reference).map(|(a, b)| (a - b).norm());
            let error = errors.fold(0.0, f64::max);
            println!("echo at {at} of {lags}, {interpolation}: {error:.1e}");
            let tolerance = if interpolation.taps() == 6 {
                1e-5
            } else {
                1e-3
            };
            assert!(error < tolerance, "{interpolation} at {at}: {error}");
        }
    }
}

struct Case {
    scene: Scene,
    config: BackprojectionConfig,
    pixels: Vec<Vec3>,
}

fn case(window: RangeWindow) -> Case {
    let params = RadarParams::default();
    let scene = Scene::earth_fixed_orbit(&params, 98.4, 45.0, Some(6000));
    let beam = Beam::from_angles(0.0, 0.5 * params.wavelength() / 12.0).with_window(window);
    let pixels = |n: usize, spacing: f64| {
        let grid = GroundGrid {
            patch: scene.ground,
            centre: (7.3, -4.1),
            n_along: n,
            n_cross: n,
            along_spacing: spacing,
            cross_spacing: spacing,
        };
        grid.pixels()
    };
    let pixels = [pixels(25, 13.0), pixels(25, 1.7)].concat();
    Case {
        scene,
        config: BackprojectionConfig::for_beam(beam),
        pixels,
    }
}

fn axis(case: &Case) -> RangeAxis {
    let positions = case.scene.trajectory.positions();
    let spacing = RadarParams::default().range_spacing();
    RangeAxis::covering(positions, &case.pixels, spacing, 60)
}

fn target(case: &Case) -> [PointTarget; 1] {
    [PointTarget::unit(case.scene.ground.point(7.3, -4.1))]
}

fn simulated(case: &Case) -> RangeCompressedData {
    let config = SimConfig::new(&RadarParams::default());
    let trajectory = &case.scene.trajectory;
    simulate_with(
        trajectory,
        &target(case),
        axis(case),
        &config,
        Timing::LightTime,
    )
}

fn cpu(case: &Case, data: &RangeCompressedData, interpolation: Interpolation) -> Vec<Complex64> {
    let kernel = interpolation.kernel();
    bp_cpu::backproject_with(
        data,
        &case.scene.trajectory,
        &case.pixels,
        &kernel,
        &case.config,
    )
}

/// From raw chirps, and from simulated compressed pulses.
#[test]
fn images_do_not_depend_on_the_interpolation() {
    let params = RadarParams::default();
    let mut case = case(RangeWindow::Rectangular);
    case.config.timing = Timing::StopAndGo; // As the raw simulator.
    let chirp = Chirp::new(params.range_bandwidth);
    let replica = chirp.replica(params.range_oversampling * params.range_bandwidth);
    let receive = ReceiveWindow::for_axis(&axis(&case), &replica);
    let config = RawSimConfig {
        wavelength: params.wavelength(),
        chirp,
        pattern: AzimuthPattern::Isotropic,
    };
    let raw = simulate_raw(&case.scene.trajectory, &target(&case), receive, &config);
    let window = SpectralWindow {
        shape: RangeWindow::Rectangular,
        bandwidth: params.range_bandwidth,
    };
    let focus = |interpolation: Interpolation| {
        let compressor = Compressor::new(receive, &replica, Some(window), true);
        let data = compressor.upsampling(interpolation).compress(&raw).data;
        cpu(&case, &data, interpolation)
    };
    let reference = focus(Interpolation::REFERENCE);
    for (text, tolerance) in [("2x4", 1e-3), ("2x6", 5e-4), ("4x4", 5e-4)] {
        let difference = ImageDifference::new(&focus(parse(text)), &reference);
        println!("raw echoes, {text} minus 32 taps\n  {difference}");
        assert!(difference.max_phase < tolerance && difference.max_magnitude < tolerance);
    }
}

/// The default interpolation in all ways to run it.
#[test]
fn vulkan_options_do_not_change_the_image() {
    let interpolation = Interpolation::default();
    for window in [RangeWindow::Rectangular, HAMMING] {
        let case = case(window);
        let data = upsample(&simulated(&case), interpolation);
        let reference = cpu(&case, &data, interpolation);
        let base = VulkanConfig::default;
        let options = [
            ("defaults", base()),
            (
                "kernel table",
                VulkanConfig {
                    kernel_table: true,
                    ..base()
                },
            ),
            (
                "no overlap",
                VulkanConfig {
                    overlap: false,
                    ..base()
                },
            ),
            (
                "work groups of 16",
                VulkanConfig {
                    workgroup_size: 16,
                    ..base()
                },
            ),
            (
                "work groups of 256",
                VulkanConfig {
                    workgroup_size: 256,
                    ..base()
                },
            ),
            (
                "small buffers, staging",
                VulkanConfig {
                    max_buffer_bytes: 128 << 10,
                    max_workgroups: 5,
                    force_staging: true,
                    ..base()
                },
            ),
            (
                "f64",
                VulkanConfig {
                    precision: Precision::F64,
                    ..base()
                },
            ),
        ];
        for (name, config) in options {
            let double = config.precision == Precision::F64;
            let Some(vulkan) = vulkan(config) else {
                continue;
            };
            let kernel = interpolation.kernel();
            let trajectory = &case.scene.trajectory;
            let (image, stats) = vulkan
                .backproject_with(&data, trajectory, &case.pixels, &kernel, &case.config)
                .unwrap();
            let d = ImageDifference::new(&image, &reference);
            println!("{window:?}, {name}, {} batches\n  {d}", stats.pulse_batches);
            let (phase, magnitude) = if double { (1e-5, 1e-5) } else { (5e-3, 1e-3) };
            assert!(
                d.max_phase < phase && d.max_magnitude < magnitude,
                "{name}: {d}"
            );
        }
    }
}
