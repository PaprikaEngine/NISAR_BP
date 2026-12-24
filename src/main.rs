//! Command-line front end: list Vulkan devices, analyse a simulated target, or
//! measure the speed of a back-projector.

use std::{error::Error, process::ExitCode, time::Instant};

use nisar_bp::{
    analysis::{
        AxisResponse, CutSpec, IdealResponse, ImageDifference, ImpulseResponse, ResolutionCells,
        measure_point_target_with,
    },
    bp_cpu,
    bp_vulkan::{Precision, VulkanBackprojector, VulkanConfig},
    data::{RangeAxis, RangeCompressedData},
    geometry::Vec3,
    grid::GroundGrid,
    interp::SincInterpolator,
    params::RadarParams,
    rangecomp::{
        Chirp, ChirpDirection, DEFAULT_PULSE_DURATION, ReceiveWindow, SpectralWindow, compress,
        compress_equalised,
    },
    raw_sim::{RawSimConfig, simulate_raw},
    scene::Scene,
    sim::{AzimuthPattern, PointTarget, RangeWindow, SimConfig, simulate},
    vulkan::{DeviceSelector, list_devices},
};

const USAGE: &str = "\
usage: nisar-bp [devices]
       nisar-bp simulate [options]
       nisar-bp bench [options]

common options:
  --trajectory line|orbit     platform path (default: line)
  --bandwidth <MHz>           range bandwidth (default: 20)
  --window rect|hamming|hann  range spectrum weighting (default: rect); with
                              --input raw it is applied by range compression,
                              and the default is none: the plain matched filter
  --pulses <n>                pulses (default: full aperture, at least 100;
                              bench: 1024)
  --taps <n>                  interpolation kernel length, 4 to 64, even
                              (default: 32; fewer are faster but less accurate)
  --backend cpu|vulkan        (default: cpu; bench: vulkan)
  --device <index|name>       Vulkan device, by number in the device list or part
                              of the name (default: discrete, integrated, CPU)
  --precision f32|f64         of the Vulkan shader (default: f32; f64 is a check)

simulate options:
  --input compressed|raw      simulate range-compressed pulses (default), or raw
                              chirp echoes that are then range compressed
  --pulse-duration <us>       1 to 100 (default: 25), at least 20 over the
                              bandwidth in MHz; needs --input raw
  --chirp up|down             sense of the frequency sweep (default: up); needs
                              --input raw
  --equalise                  takes no value; divide the chirp spectrum out, for
                              a response close to that of the window (which
                              defaults to rect then); no longer the matched
                              filter; needs --input raw

bench options:
  --grid <n>                  n x n pixels (default: 512)
  --spacing <m>               pixel spacing (default: 5)";

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}

fn run() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    match args.as_slice() {
        [] | ["devices"] => devices(),
        ["simulate", options @ ..] => run_simulation(options),
        ["bench", options @ ..] => run_benchmark(options),
        ["help" | "--help" | "-h"] => {
            println!("{USAGE}");
            Ok(())
        }
        _ => Err(format!("unknown command\n{USAGE}").into()),
    }
}

/// Least time-bandwidth product of a simulated chirp.
const MIN_TIME_BANDWIDTH: f64 = 20.0;

struct Options {
    orbit: bool,
    bandwidth: f64,
    /// `None` is no weighting, for range compression only.
    window: Option<RangeWindow>,
    window_name: &'static str,
    /// Simulate raw echoes and range compress them.
    raw: bool,
    chirp_duration: f64,
    chirp_direction: ChirpDirection,
    equalise: bool,
    pulses: Option<usize>,
    interpolator: SincInterpolator,
    vulkan: bool,
    config: VulkanConfig,
    grid: usize,
    spacing: f64,
}

fn parse(mut args: &[&str], bench: bool) -> Result<Options, String> {
    let mut options = Options {
        orbit: false,
        bandwidth: 20e6,
        window: Some(RangeWindow::Rectangular),
        window_name: "rect",
        raw: false,
        chirp_duration: DEFAULT_PULSE_DURATION,
        chirp_direction: ChirpDirection::Up,
        equalise: false,
        pulses: bench.then_some(1024),
        interpolator: SincInterpolator::default(),
        vulkan: bench,
        config: VulkanConfig::default(),
        grid: 512,
        spacing: 5.0,
    };
    let mut vulkan_option = None;
    let mut raw_option = None;
    let mut window_given = false;
    while let [name, rest @ ..] = args {
        if *name == "--equalise" && !bench {
            raw_option = Some(*name);
            options.equalise = true;
            args = rest;
            continue;
        }
        let [value, rest @ ..] = rest else {
            return Err(format!("{name} needs a value"));
        };
        let invalid = || format!("invalid value for {name}: {value}");
        match *name {
            "--trajectory" => {
                options.orbit = match *value {
                    "line" => false,
                    "orbit" => true,
                    _ => return Err(invalid()),
                }
            }
            "--bandwidth" => {
                let mhz: f64 = value.parse().map_err(|_| invalid())?;
                // Outside this the cuts or the pulses get absurdly large.
                if !(5.0..=200.0).contains(&mhz) {
                    return Err(format!("{}: expected 5 to 200 MHz", invalid()));
                }
                options.bandwidth = mhz * 1e6;
            }
            "--window" => {
                window_given = true;
                (options.window_name, options.window) = match *value {
                    "none" if !bench => ("none", None),
                    "rect" => ("rect", Some(RangeWindow::Rectangular)),
                    "hamming" => ("hamming", Some(RangeWindow::RaisedCosine { alpha: 0.54 })),
                    "hann" => ("hann", Some(RangeWindow::RaisedCosine { alpha: 0.5 })),
                    _ => return Err(invalid()),
                }
            }
            "--input" if !bench => {
                options.raw = match *value {
                    "compressed" => false,
                    "raw" => true,
                    _ => return Err(invalid()),
                }
            }
            "--pulse-duration" if !bench => {
                raw_option = Some(*name);
                let us: f64 = value.parse().map_err(|_| invalid())?;
                if !(1.0..=100.0).contains(&us) {
                    return Err(format!("{}: expected 1 to 100 us", invalid()));
                }
                options.chirp_duration = us * 1e-6;
            }
            "--chirp" if !bench => {
                raw_option = Some(*name);
                options.chirp_direction = match *value {
                    "up" => ChirpDirection::Up,
                    "down" => ChirpDirection::Down,
                    _ => return Err(invalid()),
                }
            }
            "--pulses" => {
                let n: usize = value.parse().map_err(|_| invalid())?;
                if !(100..=100_000).contains(&n) {
                    return Err(format!("{}: expected 100 to 100000", invalid()));
                }
                options.pulses = Some(n);
            }
            "--taps" => {
                let n: usize = value.parse().map_err(|_| invalid())?;
                if !(4..=64).contains(&n) || !n.is_multiple_of(2) {
                    return Err(format!("{}: expected an even number, 4 to 64", invalid()));
                }
                // The default kernel's ratio of window parameter to length.
                options.interpolator = SincInterpolator::new(n, n as f64 / 4.0);
            }
            "--backend" => {
                options.vulkan = match *value {
                    "cpu" => false,
                    "vulkan" => true,
                    _ => return Err(invalid()),
                }
            }
            "--device" => {
                vulkan_option = Some(*name);
                options.config.device = match value.parse::<DeviceSelector>() {
                    Ok(device) => device,
                    Err(never) => match never {},
                }
            }
            "--precision" => {
                vulkan_option = Some(*name);
                options.config.precision = match *value {
                    "f32" => Precision::F32,
                    "f64" => Precision::F64,
                    _ => return Err(invalid()),
                }
            }
            "--grid" if bench => {
                options.grid = value.parse().map_err(|_| invalid())?;
                if !(1..=32_768).contains(&options.grid) {
                    return Err(format!("{}: expected 1 to 32768", invalid()));
                }
            }
            "--spacing" if bench => {
                options.spacing = value.parse().map_err(|_| invalid())?;
                if !(0.01..=100.0).contains(&options.spacing) {
                    return Err(format!("{}: expected 0.01 to 100 m", invalid()));
                }
            }
            _ => return Err(format!("unknown option {name}")),
        }
        args = rest;
    }
    if let (Some(name), false) = (vulkan_option, options.vulkan) {
        return Err(format!("{name} needs --backend vulkan"));
    }
    if let (Some(name), false) = (raw_option, options.raw) {
        return Err(format!("{name} needs --input raw"));
    }
    // With fewer cycles the pulse is too short to compress to a clean response.
    if options.raw && options.bandwidth * options.chirp_duration < MIN_TIME_BANDWIDTH - 1e-9 {
        return Err(format!(
            "bandwidth times pulse duration must be at least {MIN_TIME_BANDWIDTH}"
        ));
    }
    if options.raw && !window_given && !options.equalise {
        (options.window_name, options.window) = ("none", None);
    }
    if options.window.is_none() {
        if !options.raw {
            return Err("--window none needs --input raw".into());
        }
        if options.equalise {
            return Err("--equalise needs a window: rect, hamming or hann".into());
        }
    }
    Ok(options)
}

/// Creates the back-projector if one is wanted, and says which.
fn vulkan_backend(options: &Options) -> Result<Option<VulkanBackprojector>, Box<dyn Error>> {
    if !options.vulkan {
        return Ok(None);
    }
    let vulkan = VulkanBackprojector::new(options.config.clone())?;
    println!(
        "device: {}\nshader precision: {:?}",
        vulkan.device_info(),
        options.config.precision
    );
    Ok(Some(vulkan))
}

fn print_kernel(options: &Options, params: &RadarParams) {
    println!(
        "interpolation: {} taps, error at the band edge {:.1e}",
        options.interpolator.taps(),
        options
            .interpolator
            .band_edge_error(params.range_oversampling)
    );
}

/// Simulates a unit target at the scene centre and prints its impulse response.
fn run_simulation(args: &[&str]) -> Result<(), Box<dyn Error>> {
    let options = parse(args, false).map_err(|e| format!("{e}\n{USAGE}"))?;
    let vulkan = vulkan_backend(&options)?;
    let interpolator = &options.interpolator;
    let params = RadarParams {
        range_bandwidth: options.bandwidth,
        ..RadarParams::default()
    };
    let scene = if options.orbit {
        Scene::circular_orbit(&params, options.pulses)
    } else {
        Scene::straight_line(&params, options.pulses)
    };
    // Without weighting the response is close to that of a rectangular window.
    let window = options.window.unwrap_or_default();
    let cells = ResolutionCells::new(
        &scene.trajectory,
        &scene.ground,
        (0.0, 0.0),
        params.wavelength(),
        params.range_bandwidth,
    );
    let azimuth = IdealResponse::of(RangeWindow::Rectangular);
    let range = IdealResponse::of(window);
    let along = CutSpec::for_first_null(azimuth.first_null * cells.along);
    let cross = CutSpec::for_first_null(range.first_null * cells.cross);

    let positions = scene.trajectory.positions();
    let cut_ends: Vec<Vec3> = along
        .extremes()
        .map(|a| scene.ground.point(a, 0.0))
        .into_iter()
        .chain(cross.extremes().map(|c| scene.ground.point(0.0, c)))
        .collect();
    let axis = RangeAxis::covering(
        positions,
        &cut_ends,
        params.range_spacing(),
        interpolator.taps() + 16,
    );
    let target = PointTarget::unit(scene.ground.point(0.0, 0.0));
    let data = if options.raw {
        simulate_and_compress(&options, &params, &scene, target, axis)
    } else {
        let config = SimConfig {
            window,
            ..SimConfig::new(&params)
        };
        simulate(&scene.trajectory, &[target], axis, &config)
    };
    let cpu = |pixels: &[Vec3]| bp_cpu::backproject(&data, positions, pixels, interpolator);
    let measured = measure_point_target_with(
        |pixels| -> Result<_, Box<dyn Error>> {
            Ok(match &vulkan {
                Some(vulkan) => vulkan.backproject(&data, positions, pixels, interpolator)?,
                None => cpu(pixels),
            })
        },
        &scene.ground,
        (0.0, 0.0),
        along,
        cross,
    )?;

    println!(
        "{}, {} MHz, {}, {} pulses, incidence {:.2} deg",
        if options.orbit {
            "circular orbit"
        } else {
            "straight line"
        },
        options.bandwidth / 1e6,
        match options.window {
            Some(_) => format!("{} window", options.window_name),
            None => "no window".to_owned(),
        },
        data.n_pulses(),
        cells.sin_incidence.asin().to_degrees(),
    );
    // The time-bandwidth product of the chirp.
    let bt = options.bandwidth * options.chirp_duration;
    if options.raw {
        println!(
            "raw echoes of a {} us {}-chirp (B T = {bt:.0}), range compressed with the {} filter",
            (options.chirp_duration * 1e9).round() / 1e3,
            match options.chirp_direction {
                ChirpDirection::Up => "up",
                ChirpDirection::Down => "down",
            },
            if options.equalise {
                "equalised"
            } else {
                "matched"
            },
        );
    }
    let full_aperture = if options.orbit {
        Scene::circular_orbit(&params, None)
    } else {
        Scene::straight_line(&params, None)
    };
    if data.n_pulses() > full_aperture.trajectory.len() {
        println!("note: longer than the full aperture; the theory below may not hold");
    }
    println!(
        "resolution cells: along {:.3} m, cross {:.3} m (ground range)\n",
        cells.along, cells.cross
    );
    println!("measured (target at 0, 0)");
    println!("{measured}");
    println!("theory");
    if options.raw {
        if options.equalise {
            println!("textbook values; with equalisation the range response comes close to them");
        } else {
            println!(
                "textbook values; in range, deviation from them is expected at finite B T = {bt:.0}"
            );
        }
    }
    let theory = |ideal: IdealResponse, cell: f64| AxisResponse {
        peak: 0.0,
        width: ideal.width * cell,
        pslr_db: ideal.pslr_db,
        islr_db: ideal.islr_db,
    };
    println!(
        "{}",
        ImpulseResponse {
            along: theory(azimuth, cells.along),
            cross: theory(range, cells.cross),
        }
    );
    if options.vulkan || interpolator.taps() != SincInterpolator::default().taps() {
        print_kernel(&options, &params);
    }
    if let Some(vulkan) = &vulkan {
        println!("\nVulkan minus CPU (f64), relative to the CPU");
        let cuts = [
            (
                "along",
                along
                    .offsets()
                    .map(|a| {
                        scene
                            .ground
                            .point(measured.along.peak + a, measured.cross.peak)
                    })
                    .collect::<Vec<_>>(),
            ),
            (
                "cross",
                cross
                    .offsets()
                    .map(|c| {
                        scene
                            .ground
                            .point(measured.along.peak, measured.cross.peak + c)
                    })
                    .collect(),
            ),
        ];
        for (name, pixels) in cuts {
            let image = vulkan.backproject(&data, positions, &pixels, interpolator)?;
            let difference = ImageDifference::new(&image, &cpu(&pixels));
            println!("{name:<6} {difference}");
        }
    }
    Ok(())
}

/// Simulates the raw chirp echoes of `target` and range compresses them onto
/// `axis`.
fn simulate_and_compress(
    options: &Options,
    params: &RadarParams,
    scene: &Scene,
    target: PointTarget,
    axis: RangeAxis,
) -> RangeCompressedData {
    let chirp = Chirp {
        bandwidth: params.range_bandwidth,
        duration: options.chirp_duration,
        direction: options.chirp_direction,
    };
    let replica = chirp.replica(params.range_oversampling * params.range_bandwidth);
    let receive = ReceiveWindow::for_axis(&axis, &replica);
    let config = RawSimConfig {
        wavelength: params.wavelength(),
        chirp,
        pattern: AzimuthPattern::Isotropic,
    };
    let raw = simulate_raw(&scene.trajectory, &[target], receive, &config);
    let window = options.window.map(|shape| SpectralWindow {
        shape,
        bandwidth: params.range_bandwidth,
    });
    let compressed = match window {
        Some(window) if options.equalise => compress_equalised(&raw, &replica, window),
        _ => compress(&raw, &replica, window),
    };
    compressed.data
}

/// Times the back-projection of a simulated target onto a grid.
fn run_benchmark(args: &[&str]) -> Result<(), Box<dyn Error>> {
    /// The CPU gets a part of the pixels, for about this many pixels times pulses.
    const CPU_WORK: usize = 200_000_000;

    let options = parse(args, true).map_err(|e| format!("{e}\n{USAGE}"))?;
    let vulkan = vulkan_backend(&options)?;
    let interpolator = &options.interpolator;
    let params = RadarParams {
        range_bandwidth: options.bandwidth,
        ..RadarParams::default()
    };
    let scene = if options.orbit {
        Scene::circular_orbit(&params, options.pulses)
    } else {
        Scene::straight_line(&params, options.pulses)
    };
    let positions = scene.trajectory.positions();
    let n = options.grid;
    let grid = GroundGrid {
        patch: scene.ground,
        centre: (0.0, 0.0),
        n_along: n,
        n_cross: n,
        along_spacing: options.spacing,
        cross_spacing: options.spacing,
    };
    // The nearest and farthest points of the grid are on its border or at closest
    // approach; a few samples of margin make up for the coarse sampling.
    let half = grid.along_start().abs();
    let border: Vec<Vec3> = (-4..=4)
        .flat_map(|i| (-4..=4).map(move |j| (f64::from(i) / 4.0, f64::from(j) / 4.0)))
        .map(|(a, c)| scene.ground.point(a * half, c * half))
        .collect();
    let axis = RangeAxis::covering(
        positions,
        &border,
        params.range_spacing(),
        interpolator.taps() + 16,
    );
    let config = SimConfig {
        window: options.window.unwrap_or_default(),
        ..SimConfig::new(&params)
    };
    let target = PointTarget::unit(scene.ground.point(0.0, 0.0));
    let data = simulate(&scene.trajectory, &[target], axis, &config);
    let pixels = grid.pixels();
    println!(
        "{n} x {n} pixels at {} m, {} pulses of {} samples",
        options.spacing,
        data.n_pulses(),
        axis.len
    );
    print_kernel(&options, &params);

    let throughput = |pixels: usize, seconds: f64| {
        let work = pixels as f64 * data.n_pulses() as f64;
        format!("{:.3e} pixel pulses/s", work / seconds)
    };
    let gpu_image = match &vulkan {
        None => None,
        Some(vulkan) => {
            // The first run compiles the shader and finds the dispatch size.
            vulkan.backproject(&data, positions, &pixels, interpolator)?;
            let start = Instant::now();
            let (image, stats) =
                vulkan.backproject_with_stats(&data, positions, &pixels, interpolator)?;
            let elapsed = start.elapsed().as_secs_f64();
            println!(
                "Vulkan: {}, {elapsed:.3} s ({:.3} s in dispatches: {})",
                throughput(pixels.len(), elapsed),
                stats.dispatch_time.as_secs_f64(),
                throughput(pixels.len(), stats.dispatch_time.as_secs_f64()),
            );
            println!(
                "        {} tiles, {} pixel chunks x {} pulse batches, {} dispatches of up to {:.0} ms",
                stats.tiles,
                stats.pixel_chunks,
                stats.pulse_batches,
                stats.dispatches,
                1e3 * stats.longest_dispatch.as_secs_f64(),
            );
            if elapsed < 1.0 {
                println!("        this was short; use a larger --grid or more --pulses");
            }
            Some(image)
        }
    };

    // Rows around the target.
    let rows = (CPU_WORK / (n * data.n_pulses())).clamp(1, n);
    let first = (n / 2).saturating_sub(rows / 2).min(n - rows) * n;
    let part = first..first + rows * n;
    let start = Instant::now();
    let reference = bp_cpu::backproject(&data, positions, &pixels[part.clone()], interpolator);
    let elapsed = start.elapsed().as_secs_f64();
    println!(
        "CPU:    {}, {elapsed:.3} s for {rows} of {n} rows, f64, {} threads",
        throughput(reference.len(), elapsed),
        rayon::current_num_threads(),
    );
    if let Some(image) = gpu_image {
        let difference = ImageDifference::new(&image[part], &reference);
        println!("Vulkan minus CPU, {difference}");
    }
    Ok(())
}

/// Lists the available Vulkan devices.
fn devices() -> Result<(), Box<dyn Error>> {
    for (i, device) in list_devices()?.iter().enumerate() {
        println!("{i}: {device}");
    }
    Ok(())
}
