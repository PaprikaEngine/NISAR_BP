//! Command-line front end: list Vulkan devices, analyse a simulated target, or
//! measure the speed of a back-projector.

mod arguments;
mod bench;
mod insar_commands;
#[cfg(feature = "hdf5")]
mod real;

use std::{error::Error, process::ExitCode, time::Instant};

use nisar_bp::{
    analysis::{
        AxisResponse, CutSpec, IdealResponse, ImageDifference, ImpulseResponse, ResolutionCells,
        measure_point_target_with,
    },
    aperture::{BackprojectionConfig, Beam, Normalisation},
    bp_cpu,
    bp_vulkan::{Precision, VulkanBackprojector, VulkanConfig},
    data::{RangeAxis, RangeCompressedData},
    geometry::{Timing, Vec3},
    grid::GroundGrid,
    interp::Interpolation,
    params::RadarParams,
    rangecomp::{
        Chirp, ChirpDirection, DEFAULT_PULSE_DURATION, ReceiveWindow, SpectralWindow, compress,
        compress_equalised, upsample,
    },
    raw_sim::{RawSimConfig, simulate_raw_with},
    scene::Scene,
    sim::{AzimuthPattern, PointTarget, RangeWindow, SimConfig, simulate_with},
    vulkan::{DeviceSelector, list_devices},
};

const USAGE: &str = "\
usage: nisar-bp [devices]
       nisar-bp simulate [options]
       nisar-bp bench [--quick] [--output <file>] [--device <index|name>]
       nisar-bp bench single [options]
       nisar-bp focus --input <L0B file> --output <name> [options]
       nisar-bp compare --image <name> --rslc <RSLC file>
       nisar-bp ionosphere --input <L0B file> --tec <file> [options]
       nisar-bp interferogram --first <name> --second <name> --output <name> [options]
       nisar-bp sbas --images <name>,<name>,... --output <name> [options]

common options of simulate and bench single:
  --trajectory line|orbit|earth-fixed
                              platform path (default: line); orbit ignores the
                              rotation of the Earth, earth-fixed is an orbit of
                              98.4 deg inclination at 45 deg north, in the frame
                              of the rotating Earth
  --timing stop-and-go|exact|uncorrected
                              the platform stands still while a pulse travels
                              (default), or moves, in the echoes and in the
                              back-projection, or only in the echoes, to show
                              the error
  --beamwidth <deg>           for each pixel, use only the pulses that have it
                              within an azimuth beam of this full width, 0.05 to
                              5 (default: use all pulses)
  --squint <deg>              direction of that beam off broadside, -5 to 5,
                              positive ahead (default: 0); needs --beamwidth
  --azimuth-window rect|hamming|hann
                              weighting over that beam (default: rect); needs
                              --beamwidth
  --bandwidth <MHz>           range bandwidth (default: 20)
  --window rect|hamming|hann  range spectrum weighting (default: rect); with
                              --input raw it is applied by range compression,
                              and the default is none: the plain matched filter
  --pulses <n>                pulses, 100 to 100000 (default: full aperture of
                              the antenna, or what --beamwidth and --squint need;
                              bench single: 1024)
  --taps <n>                  interpolation kernel length, 4 to 64, even
                              (default: 32; fewer are faster but less accurate),
                              or <factor>x<n>: samples made finer first
  --backend cpu|vulkan        (default: cpu; bench single: vulkan)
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

bench single options:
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
        ["bench", "single", options @ ..] => run_benchmark(options),
        ["bench", options @ ..] => bench::run(options),
        ["interferogram", options @ ..] => insar_commands::interferogram(options),
        ["sbas", options @ ..] => insar_commands::sbas(options),
        #[cfg(feature = "hdf5")]
        ["focus", options @ ..] => real::focus(options),
        #[cfg(feature = "hdf5")]
        ["compare", options @ ..] => real::compare(options),
        #[cfg(feature = "hdf5")]
        ["reflectors", options @ ..] if options.contains(&"--input") => {
            real::reflectors_in_echoes(options)
        }
        #[cfg(feature = "hdf5")]
        ["reflectors", options @ ..] => real::reflectors(options),
        #[cfg(feature = "hdf5")]
        ["ionosphere", options @ ..] => real::ionosphere(options),
        #[cfg(not(feature = "hdf5"))]
        ["focus" | "compare" | "reflectors" | "ionosphere", ..] => {
            Err("this needs a build with --features hdf5".into())
        }
        ["help" | "--help" | "-h"] => {
            println!("{USAGE}\n\n{}\n\n{}", bench::USAGE, insar_commands::USAGE);
            #[cfg(feature = "hdf5")]
            println!("\n{}", real::USAGE);
            Ok(())
        }
        _ => Err(format!("unknown command\n{USAGE}").into()),
    }
}

/// Least time-bandwidth product of a simulated chirp.
const MIN_TIME_BANDWIDTH: f64 = 20.0;

/// Platform paths.
#[derive(Clone, Copy, PartialEq)]
enum Path {
    Line,
    Orbit,
    EarthFixed,
}

impl Path {
    fn scene(self, params: &RadarParams, pulses: Option<usize>) -> Scene {
        match self {
            Self::Line => Scene::straight_line(params, pulses),
            Self::Orbit => Scene::circular_orbit(params, pulses),
            Self::EarthFixed => Scene::earth_fixed_orbit(params, 98.4, 45.0, pulses),
        }
    }
}

struct Options {
    path: Path,
    /// Of the simulated echoes.
    timing: Timing,
    processing: BackprojectionConfig,
    /// Middle and full width of the processed beam, rad.
    squint: f64,
    beamwidth: Option<f64>,
    bandwidth: f64,
    /// `None` is no weighting, for range compression only.
    window: Option<RangeWindow>,
    window_name: &'static str,
    azimuth_window_name: &'static str,
    /// Simulate raw echoes and range compress them.
    raw: bool,
    chirp_duration: f64,
    chirp_direction: ChirpDirection,
    equalise: bool,
    pulses: Option<usize>,
    interpolation: Interpolation,
    vulkan: bool,
    config: VulkanConfig,
    grid: usize,
    spacing: f64,
}

impl Options {
    /// The geometry, long enough for the beam unless the pulses are given.
    fn scene(&self, params: &RadarParams) -> Scene {
        let pulses = self.pulses.or_else(|| {
            // Where the beam starts and ends, from broadside, in antenna beams.
            let reach = self.squint.abs() + 0.5 * self.beamwidth?;
            let beams = 2.0 * reach * params.antenna_length / params.wavelength();
            let aperture = self.path.scene(params, None).trajectory.len();
            // Some to spare, as the pulses per angle are not constant.
            Some((1.02 * beams * aperture as f64).ceil() as usize)
        });
        self.path.scene(params, pulses)
    }

    fn describe_processing(&self) -> String {
        let timing = match (self.timing, self.processing.timing) {
            (Timing::StopAndGo, _) => "stop-and-go",
            (Timing::LightTime, Timing::LightTime) => "exact timing",
            (Timing::LightTime, Timing::StopAndGo) => "exact timing, not corrected",
        };
        match self.beamwidth {
            None => format!("{timing}, all pulses"),
            Some(width) => format!(
                "{timing}, processed beam of {:.3} deg at squint {:.3} deg, {} window",
                width.to_degrees(),
                self.squint.to_degrees(),
                self.azimuth_window_name
            ),
        }
    }
}

fn parse(mut args: &[&str], bench: bool) -> Result<Options, String> {
    let mut options = Options {
        path: Path::Line,
        timing: Timing::StopAndGo,
        processing: BackprojectionConfig::default(),
        squint: 0.0,
        beamwidth: None,
        bandwidth: 20e6,
        window: Some(RangeWindow::Rectangular),
        window_name: "rect",
        azimuth_window_name: "rect",
        raw: false,
        chirp_duration: DEFAULT_PULSE_DURATION,
        chirp_direction: ChirpDirection::Up,
        equalise: false,
        pulses: bench.then_some(1024),
        interpolation: Interpolation::REFERENCE,
        vulkan: bench,
        config: VulkanConfig::default(),
        grid: 512,
        spacing: 5.0,
    };
    let mut vulkan_option = None;
    let mut raw_option = None;
    let mut beam_option = None;
    let mut azimuth_window = RangeWindow::Rectangular;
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
                options.path = match *value {
                    "line" => Path::Line,
                    "orbit" => Path::Orbit,
                    "earth-fixed" => Path::EarthFixed,
                    _ => return Err(invalid()),
                }
            }
            "--timing" => {
                (options.timing, options.processing.timing) = match *value {
                    "stop-and-go" => (Timing::StopAndGo, Timing::StopAndGo),
                    "exact" => (Timing::LightTime, Timing::LightTime),
                    "uncorrected" => (Timing::LightTime, Timing::StopAndGo),
                    _ => return Err(invalid()),
                }
            }
            "--beamwidth" => {
                let degrees: f64 = value.parse().map_err(|_| invalid())?;
                if !(0.05..=5.0).contains(&degrees) {
                    return Err(format!("{}: expected 0.05 to 5 degrees", invalid()));
                }
                options.beamwidth = Some(degrees.to_radians());
            }
            "--squint" => {
                beam_option = Some(*name);
                let degrees: f64 = value.parse().map_err(|_| invalid())?;
                if !(-5.0..=5.0).contains(&degrees) {
                    return Err(format!("{}: expected -5 to 5 degrees", invalid()));
                }
                options.squint = degrees.to_radians();
            }
            "--azimuth-window" => {
                beam_option = Some(*name);
                (options.azimuth_window_name, azimuth_window) =
                    named_window(value).ok_or_else(invalid)?;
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
                    _ => {
                        let (name, window) = named_window(value).ok_or_else(invalid)?;
                        (name, Some(window))
                    }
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
                let parsed = value.parse();
                options.interpolation = parsed.map_err(|e| format!("{}: {e}", invalid()))?;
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
    if let (Some(name), None) = (beam_option, options.beamwidth) {
        return Err(format!("{name} needs --beamwidth"));
    }
    options.processing.beam = options
        .beamwidth
        .map(|width| Beam::from_angles(options.squint, width).with_window(azimuth_window));
    options.processing.normalisation = Normalisation::Weights;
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

fn named_window(name: &str) -> Option<(&'static str, RangeWindow)> {
    Some(match name {
        "rect" => ("rect", RangeWindow::Rectangular),
        "hamming" => ("hamming", RangeWindow::RaisedCosine { alpha: 0.54 }),
        "hann" => ("hann", RangeWindow::RaisedCosine { alpha: 0.5 }),
        _ => return None,
    })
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
        "interpolation: {}, error at the band edge {:.1e}",
        options.interpolation,
        options
            .interpolation
            .tone_error(0.5 / params.range_oversampling)
    );
}

/// Simulates a unit target at the scene centre and prints its impulse response.
fn run_simulation(args: &[&str]) -> Result<(), Box<dyn Error>> {
    let options = parse(args, false).map_err(|e| format!("{e}\n{USAGE}"))?;
    let vulkan = vulkan_backend(&options)?;
    let interpolation = options.interpolation;
    let interpolator = &interpolation.kernel();
    let params = RadarParams {
        range_bandwidth: options.bandwidth,
        ..RadarParams::default()
    };
    let scene = options.scene(&params);
    // Without weighting the response is close to that of a rectangular window.
    let window = options.window.unwrap_or_default();
    let target_position = scene.ground.point(0.0, 0.0);
    let (trajectory, ground, centre) = (&scene.trajectory, &scene.ground, (0.0, 0.0));
    let (wavelength, bandwidth) = (params.wavelength(), params.range_bandwidth);
    let (cells, used_pulses) = match &options.processing.beam {
        None => (
            ResolutionCells::new(trajectory, ground, centre, wavelength, bandwidth),
            trajectory.len(),
        ),
        Some(beam) => {
            let weights = beam.weights(trajectory, target_position);
            let used = weights.iter().filter(|&&w| w > 0.0).count();
            if used < 2 {
                return Err("the beam does not see the target in any of the pulses".into());
            }
            (
                ResolutionCells::for_beam(trajectory, ground, centre, wavelength, bandwidth, beam),
                used,
            )
        }
    };
    let azimuth = IdealResponse::of(
        options
            .processing
            .beam
            .map_or(RangeWindow::Rectangular, |beam| beam.window),
    );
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
        interpolation.taps().max(Interpolation::REFERENCE.taps()) + 16,
    );
    let target = PointTarget::unit(target_position);
    let data = if options.raw {
        simulate_and_compress(&options, &params, &scene, target, axis)
    } else {
        let config = SimConfig {
            window,
            ..SimConfig::new(&params)
        };
        simulate_with(trajectory, &[target], axis, &config, options.timing)
    };
    let data = upsample(&data, interpolation);
    let processing = &options.processing;
    let cpu = |pixels: &[Vec3]| {
        bp_cpu::backproject_with(&data, trajectory, pixels, interpolator, processing)
    };
    let gpu = |vulkan: &VulkanBackprojector, pixels: &[Vec3]| {
        vulkan
            .backproject_with(&data, trajectory, pixels, interpolator, processing)
            .map(|(image, _)| image)
    };
    let focus = |pixels: &[Vec3]| -> Result<_, Box<dyn Error>> {
        Ok(match &vulkan {
            Some(vulkan) => gpu(vulkan, pixels)?,
            None => cpu(pixels),
        })
    };
    // Without the correction for exact timing the target appears further back by
    // half the distance flown during the round trip, as seen from the ground.
    let shift = if options.timing == processing.timing {
        0.0
    } else {
        -21.5
    };
    let measured = measure_point_target_with(focus, &scene.ground, (shift, 0.0), along, cross)?;
    let at_target = focus(&[target_position])?[0];

    println!(
        "{}, {} MHz, {}, {} pulses, incidence {:.2} deg",
        match options.path {
            Path::Line => "straight line",
            Path::Orbit => "circular orbit",
            Path::EarthFixed => "orbit in the Earth-fixed frame",
        },
        options.bandwidth / 1e6,
        match options.window {
            Some(_) => format!("{} window", options.window_name),
            None => "no window".to_owned(),
        },
        data.n_pulses(),
        cells.sin_incidence.asin().to_degrees(),
    );
    println!(
        "{}, {used_pulses} pulses used for the target",
        options.describe_processing()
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
    let full_aperture = options.path.scene(&params, None).trajectory.len();
    if used_pulses > full_aperture + 10 || options.squint.abs() > 0.5f64.to_radians() {
        println!(
            "note: longer than the full aperture, or squinted; range migration lowers the \
             sidelobes below the theory"
        );
    }
    println!(
        "resolution cells: along {:.3} m, cross {:.3} m (ground range)\n",
        cells.along, cells.cross
    );
    println!("measured (target at 0, 0)");
    println!("{measured}");
    println!(
        "normalised image at the target: magnitude {:.4}, phase {:+.4} rad\n",
        at_target.norm(),
        at_target.arg()
    );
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
    if options.vulkan || interpolation != Interpolation::REFERENCE {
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
            let image = gpu(vulkan, &pixels)?;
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
    let raw = simulate_raw_with(
        &scene.trajectory,
        &[target],
        receive,
        &config,
        options.timing,
    );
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
    let interpolation = options.interpolation;
    let interpolator = &interpolation.kernel();
    let params = RadarParams {
        range_bandwidth: options.bandwidth,
        ..RadarParams::default()
    };
    let scene = options.scene(&params);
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
        interpolation.taps().max(Interpolation::REFERENCE.taps()) + 16,
    );
    let config = SimConfig {
        window: options.window.unwrap_or_default(),
        ..SimConfig::new(&params)
    };
    let target = PointTarget::unit(scene.ground.point(0.0, 0.0));
    let trajectory = &scene.trajectory;
    let data = simulate_with(trajectory, &[target], axis, &config, options.timing);
    let data = upsample(&data, interpolation);
    let pixels = grid.pixels();
    println!(
        "{n} x {n} pixels at {} m, {} pulses of {} samples",
        options.spacing,
        data.n_pulses(),
        axis.len
    );
    println!("{}", options.describe_processing());
    print_kernel(&options, &params);

    let processing = &options.processing;
    let throughput = |work: f64, seconds: f64| format!("{:.3e} pixel pulses/s", work / seconds);
    let gpu_image = match &vulkan {
        None => None,
        Some(vulkan) => {
            // The first run compiles the shader and finds the dispatch size.
            let run =
                || vulkan.backproject_with(&data, trajectory, &pixels, interpolator, processing);
            run()?;
            let start = Instant::now();
            let (image, stats) = run()?;
            let elapsed = start.elapsed().as_secs_f64();
            let work = stats.pixel_pulses as f64;
            println!(
                "Vulkan: {}, {elapsed:.3} s ({:.3} s in dispatches: {})",
                throughput(work, elapsed),
                stats.dispatch_time.as_secs_f64(),
                throughput(work, stats.dispatch_time.as_secs_f64()),
            );
            println!(
                "        {} tiles, {} pixel chunks x {} pulse batches, {} dispatches of up to {:.0} ms",
                stats.tiles,
                stats.pixel_chunks,
                stats.pulse_batches,
                stats.dispatches,
                1e3 * stats.longest_dispatch.as_secs_f64(),
            );
            if processing.beam.is_some() {
                println!(
                    "        {:.1} % of all pixels times pulses",
                    100.0 * work / (pixels.len() as f64 * data.n_pulses() as f64)
                );
            }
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
    let reference = bp_cpu::backproject_with(
        &data,
        trajectory,
        &pixels[part.clone()],
        interpolator,
        processing,
    );
    let elapsed = start.elapsed().as_secs_f64();
    // Pulses used, about the same for all these pixels.
    let used = processing.beam.map_or(data.n_pulses(), |beam| {
        let weights = beam.weights(trajectory, scene.ground.point(0.0, 0.0));
        weights.iter().filter(|&&w| w > 0.0).count()
    });
    println!(
        "CPU:    {}, {elapsed:.3} s for {rows} of {n} rows, f64, {} threads",
        throughput((reference.len() * used) as f64, elapsed),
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
