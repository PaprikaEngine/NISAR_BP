//! `nisar-bp bench`: a report on how well a device does, to be pasted into an issue or
//! sent to somebody. It needs no data: all echoes are simulated.

use std::{
    error::Error,
    fmt::Write as _,
    io::Write as _,
    path::PathBuf,
    time::{Duration, Instant},
};

use nisar_bp::{
    analysis::ImageDifference,
    aperture::{BackprojectionConfig, Beam},
    bp_cpu,
    bp_vulkan::{DEFAULT_WORKGROUP_SIZE, Precision, Stats, VulkanBackprojector, VulkanConfig},
    data::{RangeAxis, RangeCompressedData},
    geometry::{Timing, Vec3},
    grid::GroundGrid,
    interp::Interpolation,
    params::RadarParams,
    rangecomp::upsample,
    scene::Scene,
    sim::{PointTarget, SimConfig, simulate_with},
    vulkan::{DeviceSelector, VulkanError, list_devices},
};
use num_complex::Complex64;

pub const USAGE: &str = "\
bench options:
  --quick                     takes no value; less accurate timings, for slow devices
  --output <file>             also write the report to this file
  --device <index|name>";

type Result<T> = std::result::Result<T, Box<dyn Error>>;

/// Prints, and keeps what it printed.
#[derive(Default)]
struct Report(String);

impl Report {
    fn line(&mut self, text: impl AsRef<str>) {
        println!("{}", text.as_ref());
        let _ = std::io::stdout().flush();
        let _ = writeln!(self.0, "{}", text.as_ref());
    }

    fn title(&mut self, text: &str) {
        self.line(format!("\n== {text}"));
    }
}

/// How long to measure.
struct Effort {
    /// Duration of one run to aim for, s.
    run: f64,
    repeats: usize,
    /// Largest grid, pixels a side.
    most: usize,
}

/// Dispatches may not take much longer than the default of 100 ms: Windows resets a
/// device that is busy for 2 s.
const DISPATCH_TIMES: [u64; 3] = [10, 30, 100];
const WORKGROUP_SIZES: [u32; 5] = [16, 32, 64, 128, 256];

/// Pixels of a NISAR RSLC of 20 MHz, and pulses per pixel.
const RSLC_PIXELS: f64 = 25_840.0 * 26_375.0;
const RSLC_PULSES: f64 = 6000.0;

/// Like a NISAR acquisition: exact timing, uneven weights at the ends of a beam that is
/// 1.16 degrees wide for a resolution of 6 m, pixels 5 m apart.
struct Bench {
    params: RadarParams,
    scene: Scene,
    config: BackprojectionConfig,
}

impl Bench {
    fn new() -> Self {
        let params = RadarParams::default();
        let width = params.wavelength() / 12.0;
        let beam = Beam::from_angles(0.0, width);
        Self {
            // The beam of a pixel at the edge of the largest grid may be cut off.
            scene: Scene::earth_fixed_orbit(&params, 98.4, 45.0, Some(8000)),
            config: BackprojectionConfig {
                timing: Timing::LightTime,
                ..BackprojectionConfig::for_beam(beam)
            },
            params,
        }
    }

    fn grid(&self, n: usize, spacing: f64) -> Vec<Vec3> {
        let grid = GroundGrid {
            patch: self.scene.ground,
            centre: (0.0, 0.0),
            n_along: n,
            n_cross: n,
            along_spacing: spacing,
            cross_spacing: spacing,
        };
        grid.pixels()
    }

    /// Echoes of a few targets, for pixels within `half` m of the centre.
    fn echoes(&self, half: f64) -> RangeCompressedData {
        let at = |along: f64, cross: f64| self.scene.ground.point(along, cross);
        let border: Vec<Vec3> = [-1.0, 0.0, 1.0]
            .iter()
            .flat_map(|a| [-1.0, 1.0].map(|c| at(a * half, c * half)))
            .collect();
        let positions = self.scene.trajectory.positions();
        let axis = RangeAxis::covering(positions, &border, self.params.range_spacing(), 64);
        let targets = [(7.3, -4.1), (-80.0, 55.0)].map(|(a, c)| PointTarget::unit(at(a, c)));
        let config = SimConfig::new(&self.params);
        simulate_with(
            &self.scene.trajectory,
            &targets,
            axis,
            &config,
            Timing::LightTime,
        )
    }

    fn vulkan(
        &self,
        vulkan: &VulkanBackprojector,
        data: &RangeCompressedData,
        pixels: &[Vec3],
        interpolation: Interpolation,
    ) -> std::result::Result<(Vec<Complex64>, Stats), VulkanError> {
        let kernel = interpolation.kernel();
        vulkan.backproject_with(data, &self.scene.trajectory, pixels, &kernel, &self.config)
    }

    fn cpu(
        &self,
        data: &RangeCompressedData,
        pixels: &[Vec3],
        interpolation: Interpolation,
    ) -> Vec<Complex64> {
        let kernel = interpolation.kernel();
        bp_cpu::backproject_with(data, &self.scene.trajectory, pixels, &kernel, &self.config)
    }

    /// Runs `repeats` times, after once to compile the shader and to find the size of the
    /// dispatches. Returns pixels times pulses per second, sorted, and the last
    /// statistics.
    fn speeds(
        &self,
        vulkan: &VulkanBackprojector,
        data: &RangeCompressedData,
        pixels: &[Vec3],
        interpolation: Interpolation,
        repeats: usize,
    ) -> Result<(Vec<f64>, Stats, f64)> {
        self.vulkan(vulkan, data, pixels, interpolation)?;
        let mut runs = Vec::new();
        let mut last = (Stats::default(), 0.0);
        for _ in 0..repeats {
            let start = Instant::now();
            let (_, stats) = self.vulkan(vulkan, data, pixels, interpolation)?;
            let seconds = start.elapsed().as_secs_f64();
            runs.push(stats.pixel_pulses as f64 / seconds);
            last = (stats, seconds);
        }
        runs.sort_by(f64::total_cmp);
        Ok((runs, last.0, last.1))
    }
}

fn median(sorted: &[f64]) -> f64 {
    sorted[sorted.len() / 2]
}

/// Median, smallest and largest.
fn spread(sorted: &[f64]) -> String {
    format!(
        "{:.2e}  ({:.2e} to {:.2e})",
        median(sorted),
        sorted[0],
        sorted[sorted.len() - 1]
    )
}

/// Rate during dispatches alone.
fn dispatch_rate(stats: &Stats) -> f64 {
    stats.pixel_pulses as f64 / stats.dispatch_time.as_secs_f64()
}

pub fn run(mut args: &[&str]) -> Result<()> {
    let mut effort = Effort {
        run: 1.2,
        repeats: 3,
        most: 3072,
    };
    let mut output = None;
    let mut config = VulkanConfig::default();
    while let [name, rest @ ..] = args {
        args = match (*name, rest) {
            ("--quick", rest) => {
                effort = Effort {
                    run: 0.4,
                    repeats: 2,
                    most: 1024,
                };
                rest
            }
            ("--output", [value, rest @ ..]) => {
                output = Some(PathBuf::from(value));
                rest
            }
            ("--device", [value, rest @ ..]) => {
                config.device = match value.parse::<DeviceSelector>() {
                    Ok(device) => device,
                    Err(never) => match never {},
                };
                rest
            }
            ("--output" | "--device", []) => return Err(format!("{name} needs a value").into()),
            _ => {
                return Err(format!(
                    "unknown option {name}; for a scene of your own use `bench single`\n{USAGE}"
                )
                .into());
            }
        };
    }
    let mut report = Report::default();
    let result = measure(&mut report, &effort, &config);
    if let Err(error) = &result {
        // What was found before is worth keeping, and so is the error.
        report.line(format!("\nFAILED: {error}"));
    }
    if let Some(path) = output {
        std::fs::write(&path, &report.0)?;
        println!("wrote {}", path.display());
    }
    result
}

fn measure(report: &mut Report, effort: &Effort, config: &VulkanConfig) -> Result<()> {
    let started = Instant::now();
    report.line(format!(
        "nisar-bp {} on {} {}, {} CPU threads{}",
        env!("CARGO_PKG_VERSION"),
        std::env::consts::OS,
        std::env::consts::ARCH,
        std::thread::available_parallelism().map_or(0, usize::from),
        if cfg!(debug_assertions) {
            "; NOT A RELEASE BUILD, use cargo run --release"
        } else {
            ""
        }
    ));
    for (i, device) in list_devices()?.iter().enumerate() {
        report.line(format!("device {i}: {device}"));
    }
    let mut vulkan = VulkanBackprojector::new(config.clone())?;
    report.line(format!(
        "tested: {}\n{}",
        vulkan.device_info().name,
        vulkan.describe_device()
    ));

    let bench = Bench::new();
    let default = Interpolation::default();
    let reference = Interpolation::REFERENCE;
    report.title("accuracy, on point targets: largest differences above -20 dB of the peak");
    {
        // Coarse enough to reach over several tiles.
        let mut pixels = bench.grid(31, 13.0);
        pixels.extend(bench.grid(31, 1.9));
        let data = bench.echoes(250.0);
        let truth = bench.cpu(&data, &pixels, reference);
        let mut compare = |name: String, image: &[Complex64], other: &[Complex64]| {
            let d = ImageDifference::new(image, other);
            let sound = d.max_phase < 5e-3 && d.max_magnitude < 1e-3;
            report.line(format!(
                "{name:<44} phase {:.1e} rad, magnitude {:.1e}{}",
                d.max_phase,
                d.max_magnitude,
                if sound { "" } else { "  <-- TOO LARGE" }
            ));
        };
        let double = VulkanBackprojector::new(VulkanConfig {
            precision: Precision::F64,
            ..config.clone()
        });
        for text in ["32", "2x4", "2x6", "4x4"] {
            let interpolation: Interpolation = text.parse()?;
            let data = upsample(&data, interpolation);
            let (image, _) = bench.vulkan(&vulkan, &data, &pixels, interpolation)?;
            let cpu = bench.cpu(&data, &pixels, interpolation);
            compare(format!("{text:>3}: f32 shader - CPU"), &image, &cpu);
            if let Ok(double) = &double {
                let (exact, _) = bench.vulkan(double, &data, &pixels, interpolation)?;
                compare(
                    format!("{text:>3}: f32 shader - f64 shader"),
                    &image,
                    &exact,
                );
                compare(format!("{text:>3}: f64 shader - CPU"), &exact, &cpu);
            }
            if interpolation != reference {
                compare(format!("{text:>3}: CPU - CPU with 32 taps"), &cpu, &truth);
            }
        }
        if let Err(error) = double {
            report.line(format!("no f64 shader: {error}"));
        }
    }

    // A grid that takes about the time wanted.
    let mut n = 128;
    let mut data = bench.echoes(2.5 * n as f64);
    let mut pixels = bench.grid(n, 5.0);
    loop {
        let fine = upsample(&data, default);
        let (runs, _, _) = bench.speeds(&vulkan, &fine, &pixels, default, 1)?;
        let seconds = pixels.len() as f64 * RSLC_PULSES / runs[0];
        let wanted = n as f64 * (effort.run / seconds).sqrt().min(8.0);
        let wanted = (wanted as usize).clamp(64, effort.most);
        // Small grids measure overhead, so the first estimates are too low.
        let near = wanted.abs_diff(n) * 4 < n;
        n = wanted.next_multiple_of(32);
        data = bench.echoes(2.5 * n as f64);
        pixels = bench.grid(n, 5.0);
        if near {
            break;
        }
    }

    report.title("speed: pixels x pulses per second, median (range)");
    report.line(format!(
        "{n} x {n} pixels at 5 m, {} pulses, {} range samples; {} runs each",
        data.n_pulses(),
        data.range_axis().len,
        effort.repeats
    ));
    report.line(format!(
        "{:<22} {:<34} {}",
        "interpolation", "all included", "in dispatches (last run)"
    ));
    let mut best = 0.0f64;
    for (text, table) in [
        ("32", false),
        ("2x4", false),
        ("2x6", false),
        ("2x6", true),
        ("2x8", false),
        ("4x4", false),
    ] {
        let interpolation: Interpolation = text.parse()?;
        let fine = upsample(&data, interpolation);
        vulkan.set_kernel_table(table);
        let (runs, stats, _) =
            bench.speeds(&vulkan, &fine, &pixels, interpolation, effort.repeats)?;
        let name = format!("{text}{}", if table { ", kernel table" } else { "" });
        if interpolation == default && !table {
            best = median(&runs);
        }
        report.line(format!(
            "{name:<22} {:<34} {:.2e}",
            spread(&runs),
            dispatch_rate(&stats)
        ));
    }
    vulkan.set_kernel_table(false);

    let fine = upsample(&data, default);
    report.title(&format!("pixels per work group, interpolation {default}"));
    let mut sizes: Vec<(Vec<f64>, u32)> = Vec::new();
    for size in WORKGROUP_SIZES {
        if vulkan.set_workgroup_size(size) != size {
            report.line(format!("{size:>4}: not supported"));
            continue;
        }
        let (runs, stats, _) = bench.speeds(&vulkan, &fine, &pixels, default, effort.repeats)?;
        let rate = dispatch_rate(&stats);
        report.line(format!("{size:>4}: {:<34} {rate:.2e}", spread(&runs)));
        sizes.push((runs, size));
    }
    let usual = sizes.iter().find(|s| s.1 == DEFAULT_WORKGROUP_SIZE);
    let fastest = sizes
        .iter()
        .max_by(|a, b| median(&a.0).total_cmp(&median(&b.0)));
    if let (Some((usual, _)), Some((runs, size))) = (usual, fastest) {
        // Only if all of its runs were faster than all with the default.
        report.line(if runs[0] > usual[usual.len() - 1] {
            format!(
                "fastest: {size}, {:+.0} % over the default {DEFAULT_WORKGROUP_SIZE}; for \
                 focus: --workgroup {size}",
                100.0 * (median(runs) / median(usual) - 1.0)
            )
        } else {
            format!("none is clearly faster than the default {DEFAULT_WORKGROUP_SIZE}")
        });
    }
    vulkan.set_workgroup_size(DEFAULT_WORKGROUP_SIZE);

    report.title("duration of a dispatch to aim for");
    for milliseconds in DISPATCH_TIMES {
        vulkan.set_dispatch_time(Duration::from_millis(milliseconds));
        let (runs, stats, _) = bench.speeds(&vulkan, &fine, &pixels, default, effort.repeats)?;
        report.line(format!(
            "{milliseconds:>4} ms: {:<34} {} dispatches, longest {:.0} ms",
            spread(&runs),
            stats.dispatches,
            1e3 * stats.longest_dispatch.as_secs_f64()
        ));
    }
    vulkan.set_dispatch_time(config.dispatch_time);

    report.title("where the time goes, for one run");
    for overlap in [true, false] {
        vulkan.set_overlap(overlap);
        let (_, stats, seconds) = bench.speeds(&vulkan, &fine, &pixels, default, 1)?;
        report.line(format!(
            "{}: {seconds:.3} s, {:.0} % in dispatches; {} tiles, {:.0} MB written for the \
             device\n{}",
            if overlap {
                "CPU and device at the same time"
            } else {
                "one after the other"
            },
            100.0 * stats.dispatch_time.as_secs_f64() / seconds,
            stats.tiles,
            stats.uploaded as f64 / 1e6,
            stats.profile
        ));
    }
    vulkan.set_overlap(config.overlap);

    report.title("CPU back-projector, f64");
    let few = bench.grid(64, 5.0);
    for interpolation in [reference, default] {
        let fine = upsample(&data, interpolation);
        let start = Instant::now();
        bench.cpu(&fine, &few, interpolation);
        let seconds = start.elapsed().as_secs_f64();
        let used = bench.config.beam.map_or(0, |beam| {
            let weights = beam.weights(&bench.scene.trajectory, few[few.len() / 2]);
            weights.iter().filter(|&&w| w > 0.0).count()
        });
        report.line(format!(
            "{:>3}: {:.2e} pixels x pulses per second",
            interpolation.to_string(),
            (few.len() * used) as f64 / seconds
        ));
    }

    report.title("summary");
    report.line(format!(
        "{best:.2e} pixels x pulses per second with the defaults. Extrapolated to an RSLC of \
         20 MHz\n(25840 x 26375 pixels, 6000 pulses each), without reading and range \
         compression: {:.1} min",
        RSLC_PIXELS * RSLC_PULSES / best / 60.0
    ));
    report.line(format!(
        "report made in {:.0} s",
        started.elapsed().as_secs_f64()
    ));
    Ok(())
}
