//! Command-line front end: list Vulkan devices, or analyse a simulated target.

use std::{error::Error, process::ExitCode};

use ash::{Entry, khr, vk};
use nisar_bp::{
    analysis::{
        AxisResponse, CutSpec, IdealResponse, ImpulseResponse, ResolutionCells,
        measure_point_target,
    },
    data::RangeAxis,
    geometry::Vec3,
    interp::SincInterpolator,
    params::RadarParams,
    scene::Scene,
    sim::{PointTarget, RangeWindow, SimConfig, simulate},
};

const USAGE: &str = "\
usage: nisar-bp [devices]
       nisar-bp simulate [options]

simulate options:
  --trajectory line|orbit     platform path (default: line)
  --bandwidth <MHz>           range bandwidth (default: 20)
  --window rect|hamming|hann  range spectrum weighting (default: rect)
  --pulses <n>                pulses (default: full aperture, at least 100)";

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
        ["help" | "--help" | "-h"] => {
            println!("{USAGE}");
            Ok(())
        }
        _ => Err(format!("unknown command\n{USAGE}").into()),
    }
}

struct Options {
    orbit: bool,
    bandwidth: f64,
    window: (&'static str, RangeWindow),
    pulses: Option<usize>,
}

fn parse(mut args: &[&str]) -> Result<Options, String> {
    let mut options = Options {
        orbit: false,
        bandwidth: 20e6,
        window: ("rect", RangeWindow::Rectangular),
        pulses: None,
    };
    while let [name, rest @ ..] = args {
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
                options.window = match *value {
                    "rect" => ("rect", RangeWindow::Rectangular),
                    "hamming" => ("hamming", RangeWindow::RaisedCosine { alpha: 0.54 }),
                    "hann" => ("hann", RangeWindow::RaisedCosine { alpha: 0.5 }),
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
            _ => return Err(format!("unknown option {name}")),
        }
        args = rest;
    }
    Ok(options)
}

/// Simulates a unit target at the scene centre and prints its impulse response.
fn run_simulation(args: &[&str]) -> Result<(), Box<dyn Error>> {
    let options = parse(args).map_err(|e| format!("{e}\n{USAGE}"))?;
    let params = RadarParams {
        range_bandwidth: options.bandwidth,
        ..RadarParams::default()
    };
    let scene = if options.orbit {
        Scene::circular_orbit(&params, options.pulses)
    } else {
        Scene::straight_line(&params, options.pulses)
    };
    let (window_name, window) = options.window;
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
        SincInterpolator::default().taps() + 16,
    );
    let config = SimConfig {
        window,
        ..SimConfig::new(&params)
    };
    let target = PointTarget::unit(scene.ground.point(0.0, 0.0));
    let data = simulate(&scene.trajectory, &[target], axis, &config);
    let measured = measure_point_target(&data, positions, &scene.ground, (0.0, 0.0), along, cross)?;

    println!(
        "{}, {} MHz, {window_name} window, {} pulses, incidence {:.2} deg",
        if options.orbit {
            "circular orbit"
        } else {
            "straight line"
        },
        options.bandwidth / 1e6,
        data.n_pulses(),
        cells.sin_incidence.asin().to_degrees(),
    );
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
    Ok(())
}

/// Lists the available Vulkan devices.
fn devices() -> Result<(), Box<dyn Error>> {
    let entry = unsafe { Entry::load()? };
    let app_info = vk::ApplicationInfo::default().api_version(vk::API_VERSION_1_2);

    // MoltenVK is only enumerated when portability drivers are requested.
    let available = unsafe { entry.enumerate_instance_extension_properties(None)? };
    let portability = khr::portability_enumeration::NAME;
    let mut extensions = Vec::new();
    let mut flags = vk::InstanceCreateFlags::empty();
    if available
        .iter()
        .any(|e| e.extension_name_as_c_str() == Ok(portability))
    {
        extensions.push(portability.as_ptr());
        flags |= vk::InstanceCreateFlags::ENUMERATE_PORTABILITY_KHR;
    }

    let create_info = vk::InstanceCreateInfo::default()
        .application_info(&app_info)
        .enabled_extension_names(&extensions)
        .flags(flags);
    let instance = unsafe { entry.create_instance(&create_info, None)? };

    for device in unsafe { instance.enumerate_physical_devices()? } {
        let props = unsafe { instance.get_physical_device_properties(device) };
        let features = unsafe { instance.get_physical_device_features(device) };
        println!(
            "{} ({:?}), Vulkan {}.{}, shaderFloat64={}",
            props.device_name_as_c_str()?.to_string_lossy(),
            props.device_type,
            vk::api_version_major(props.api_version),
            vk::api_version_minor(props.api_version),
            features.shader_float64 == vk::TRUE,
        );
    }

    unsafe { instance.destroy_instance(None) };
    Ok(())
}
