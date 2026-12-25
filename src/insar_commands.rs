//! Commands for images of several passes: `interferogram` of two, and `sbas` for a time series
//! of many. Both read what `focus --box` wrote and need no HDF5.

use std::path::{Path, PathBuf};

use nisar_bp::{
    ancillary,
    insar::{
        Baseline, Interferogram, MapGrid, PassGeometry, Ramp, along_and_range, between_nodes,
        check_compatible, displacement, phase_statistics, sensing_time, tide_towards_radar,
    },
    maps::{Scale, brightness, write_f32, write_map},
    product::{Description, Product, file},
    sbas::{self, Options, Stack},
    unwrap::{Report, unwrap},
    utc::UtcTime,
};

use crate::arguments::{Arguments, Result, invalid, numbers};

pub const USAGE: &str = "\
interferogram options (two images of focus --box, on the same grid):
  --first <name>, --second <name>
                              the images, usually the earlier one first; the phase is
                              that of first times conjugate of second; required
  --output <name>             writes <name>.txt, <name>.<map>.f32 and <name>.<map>.png for
                              phase, coherence and amplitude, and <name>.ifg.c64; required
  --looks <rows>,<columns>    pixels averaged (default: 8,8)
  --filter <0..1>             adaptive filter of the phase (default: 0, none)
  --unwrap                    takes no value; also unwrap the phase, and write the
                              displacement towards the radar it stands for
  --deramp                    takes no value; take off the plane that fits the phase best
  --tide on|off               take off the tide of the solid Earth (default: off)
  --min-coherence <0..1>      for unwrapping and statistics (default: 0.3)
  --min-coverage <0..1>       leave out pixels seen for a smaller share of the beam
                              (default: 0.5)
  --offsets on|off            measure how well the images coincide (default: on)
  --allow-differences         takes no value; combine images that were processed differently.
                              The grid has to be the same in any case

sbas options (time series; all of the images on the same grid):
  --images <name>,<name>,...  at least three images, in any order; or ...
  --list <file>               ... a file with one name per line
  --output <name>             as above, for velocity, velocity_error, dem_error and
                              temporal_coherence, <name>.displacement.f32 with one map
                              for each date, and <name>.pairs.csv; required
  --reference <lat>,<lon>[,<radius, m>]
                              place that does not move (default radius: 100 m; without this
                              option, the most coherent cell)
  --max-days <n>, --max-baseline <m>
                              pairs to use (default: 48 days, 500 m)
  --looks, --filter, --deramp, --tide, --min-coherence, --min-coverage, --allow-differences
                              as above
  --dem-error on|off          estimate the error of the terrain model (default: on if there
                              are at least 5 dates)
  --repair on|off             correct whole cycles where most pairs agree (default: on)
  --min-temporal-coherence <0..1>
                              leave out worse cells in the maps (default: 0.7)
  --write-pairs               takes no value; also write each pair, unwrapped";

/// Options both commands have.
struct Common {
    looks: (usize, usize),
    filter: f64,
    deramp: bool,
    tide: bool,
    coherence: f32,
    coverage: f32,
    lenient: bool,
}

const COMMON: [&str; 5] = [
    "--looks",
    "--filter",
    "--tide",
    "--min-coherence",
    "--min-coverage",
];

fn share(args: &Arguments, name: &str, default: f64) -> Result<f64> {
    let value = args.number(name)?.unwrap_or(default);
    let sound = (0.0..=1.0).contains(&value);
    sound
        .then_some(value)
        .ok_or_else(|| invalid(name, &value.to_string()))
}

fn switch(args: &Arguments, name: &str, default: bool) -> Result<bool> {
    match args.get(name) {
        None => Ok(default),
        Some("on") => Ok(true),
        Some("off") => Ok(false),
        Some(other) => Err(invalid(name, other)),
    }
}

impl Common {
    fn new(args: &Arguments) -> Result<Self> {
        let looks = args.get("--looks").unwrap_or("8,8");
        let pair = looks.split_once(',');
        let pair = pair.and_then(|(a, b)| Some((a.parse().ok()?, b.parse().ok()?)));
        Ok(Self {
            looks: pair
                .filter(|&(a, b)| a > 0 && b > 0)
                .ok_or_else(|| invalid("--looks", looks))?,
            filter: share(args, "--filter", 0.0)?,
            deramp: args.get("--deramp").is_some(),
            tide: switch(args, "--tide", false)?,
            coherence: share(args, "--min-coherence", 0.3)? as f32,
            coverage: share(args, "--min-coverage", 0.5)? as f32,
            lenient: args.get("--allow-differences").is_some(),
        })
    }

    fn describe(&self, d: &mut Description) {
        d.set("looks", format!("{},{}", self.looks.0, self.looks.1));
        d.set("filter", self.filter);
        d.set("deramped", self.deramp);
        d.set("solid_earth_tide_removed", self.tide);
        d.set("min_coherence", self.coherence);
        d.set("min_coverage", self.coverage);
    }
}

/// An image, when it was taken and from where, if that is known.
struct Scene {
    product: Product,
    epoch: Option<UtcTime>,
    time: UtcTime,
    pass: Option<PassGeometry>,
}

/// Without the pixels, which are large.
fn read_scene(name: &str, pixels: bool) -> Result<Scene> {
    let path = Path::new(name);
    let named = |e: std::io::Error| format!("{name}: {e}");
    let description = Description::read(&file(path, ".txt"))?;
    let grid = MapGrid::of(&description).map_err(|e| format!("{name}: {e}"))?;
    let time = sensing_time(&description).map_err(|e| format!("{name}: {e}"))?;
    let epoch = description.get("epoch").and_then(|e| e.parse().ok());
    let recorded = PassGeometry::of(&description);
    let pass = recorded.or_else(|| pass_from_orbit(&description, &grid, epoch?, time));
    if pass.is_none() {
        println!("note: no antenna positions in {name}.txt, so there will be no baseline");
    }
    let product = if pixels {
        Product::read(path).map_err(named)?
    } else {
        Product {
            rows: grid.rows,
            columns: grid.columns,
            image: Vec::new(),
            coverage: Vec::new(),
            description,
        }
    };
    Ok(Scene {
        product,
        epoch,
        time,
        pass,
    })
}

/// For images without antenna positions, if the orbit file they name is still there.
fn pass_from_orbit(
    description: &Description,
    grid: &MapGrid,
    epoch: UtcTime,
    time: UtcTime,
) -> Option<PassGeometry> {
    let path = Path::new(description.get("orbit")?);
    if !path.is_file() {
        return None;
    }
    let orbit = ancillary::read(path, |xml| ancillary::parse_orbit(xml, epoch)).ok()?;
    let words = description.get("doppler_centroid")?.split_whitespace();
    let ends: Vec<f64> = words.filter_map(|w| w.parse().ok()).collect();
    let doppler = ends.iter().sum::<f64>() / ends.len().max(1) as f64;
    let wavelength: f64 = description.parse("wavelength").ok()?;
    let guess = time.seconds_since(epoch);
    let pass = PassGeometry::from_orbit(grid, &orbit, (doppler, wavelength), guess).ok()?;
    println!(
        "antenna positions from {} for a Doppler centroid of {doppler:.1} Hz",
        path.display()
    );
    Some(pass)
}

/// Phase of the tide in the interferogram, rad for each cell.
fn tide(
    grid: &MapGrid,
    scenes: [&Scene; 2],
    wavelength: f64,
    looks: (usize, usize),
) -> Result<Vec<f32>> {
    let [Some(a), Some(b)] = scenes.map(|s| {
        let pass = s.pass.as_ref()?;
        Some(tide_towards_radar(grid, pass, s.epoch?))
    }) else {
        return Err("--tide needs the antenna positions".into());
    };
    let per_metre = -4.0 * std::f64::consts::PI / wavelength;
    let phase = std::array::from_fn(|i| per_metre * (b[i] - a[i]));
    Ok(between_nodes(grid, &phase, looks))
}

/// Forms an interferogram and does to it what the options say.
fn form(
    first: &Scene,
    second: &Scene,
    wavelength: f64,
    common: &Common,
) -> Result<(Interferogram, Option<Ramp>)> {
    let grid = MapGrid::of(&first.product.description)?;
    let mut image = Interferogram::new(
        &first.product,
        &second.product,
        common.looks,
        common.coverage,
    )?;
    if common.tide {
        let phase = tide(&grid, [first, second], wavelength, common.looks)?;
        image.subtract(|i| phase[i].into());
    }
    let ramp = common.deramp.then(|| image.ramp(common.coherence));
    if let Some(ramp) = ramp {
        let columns = image.grid.columns;
        image.subtract(|i| ramp.at(i, columns));
    }
    image.filter(common.filter);
    Ok((image, ramp))
}

/// Writes one map of `name` as raw numbers and as picture.
fn write_both(
    name: &Path,
    map: &str,
    values: &[f32],
    columns: usize,
    scale: Scale,
    unit: &str,
) -> Result<()> {
    write_f32(&file(name, &format!(".{map}.f32")), values)?;
    write_map(
        &file(name, &format!(".{map}.png")),
        values,
        columns,
        scale,
        unit,
        &[],
    )?;
    Ok(())
}

fn describe_report(r: &Report) -> String {
    format!(
        "{} of {} cells above the least coherence in {} areas; residues {} positive, {} negative \
         in {} loops ({:.2} %); {} cycles added",
        r.unwrapped,
        r.valid,
        r.components,
        r.positive,
        r.negative,
        r.loops,
        100.0 * (r.positive + r.negative) as f64 / r.loops.max(1) as f64,
        r.cycles
    )
}

/// Areas of fewer cells are not unwrapped.
const SMALLEST: usize = 20;

pub fn interferogram(args: &[&str]) -> Result<()> {
    let known = [
        &COMMON[..],
        &["--first", "--second", "--output", "--offsets"],
    ]
    .concat();
    let args = Arguments::new(
        args,
        &known,
        &["--unwrap", "--deramp", "--allow-differences"],
    )?;
    let output = PathBuf::from(args.required("--output")?);
    let common = Common::new(&args)?;
    let names = [args.required("--first")?, args.required("--second")?];
    let measure = switch(&args, "--offsets", true)?;
    // The descriptions first, which is quick.
    let [a, b] = names.map(|n| Description::read(&file(Path::new(n), ".txt")));
    let differences = check_compatible(&a?, &b?, common.lenient)?;
    for d in &differences {
        println!("WARNING: processed differently, {d}");
    }
    let (first, second) = (read_scene(names[0], true)?, read_scene(names[1], true)?);
    let grid = MapGrid::of(&first.product.description)?;
    let wavelength: f64 = first.product.description.parse("wavelength")?;
    let days = second.time.seconds_since(first.time) / 86_400.0;
    println!(
        "{} and {}, {days:+.3} days; phase of the first times conjugate of the second",
        first.time, second.time
    );
    if days < 0.0 {
        println!("note: the first image is the later one, which turns the sign of any motion");
    }

    let mut d = Description::default();
    grid.multilooked(common.looks).describe(&mut d);
    d.set("first", names[0]);
    d.set("second", names[1]);
    d.set("first_time", first.time);
    d.set("second_time", second.time);
    d.set("days", format!("{days:.6}"));
    d.set("wavelength", wavelength);
    d.set(
        "channel",
        first
            .product
            .description
            .get("channel")
            .unwrap_or("unknown"),
    );
    if !differences.is_empty() {
        d.set("differences", differences.join("; "));
    }
    common.describe(&mut d);
    d.set(
        "phase",
        "of first times conjugate of second, rad; -4 pi / wavelength times the displacement \
         towards the radar from the first to the second",
    );

    if let (Some(p), Some(q)) = (&first.pass, &second.pass) {
        let baseline = Baseline::new(&grid, p, q, wavelength)?;
        let middle = baseline.middle();
        let perpendicular = baseline.nodes.map(|n| n.perpendicular);
        let (low, high) = ends(&perpendicular);
        println!(
            "baseline: perpendicular {:+.1} m ({low:+.1} to {high:+.1} m over the image), parallel \
             {:+.1} m; height of ambiguity {:.0} m; {:+.5} rad for each metre of error of the \
             terrain model",
            middle.perpendicular,
            middle.parallel,
            middle.height_of_ambiguity(),
            -middle.per_metre
        );
        d.set(
            "perpendicular_baseline",
            format!("{:.3}", middle.perpendicular),
        );
        d.set(
            "perpendicular_baseline_range",
            format!("{low:.3} to {high:.3}"),
        );
        d.set("parallel_baseline", format!("{:.3}", middle.parallel));
        d.set(
            "height_of_ambiguity",
            format!("{:.2}", middle.height_of_ambiguity()),
        );
        d.set(
            "radians_per_metre_of_height",
            format!("{:.6e}", -middle.per_metre),
        );
        let resolution: Option<f64> = first.product.description.parse("azimuth_resolution").ok();
        if let Some(resolution) = resolution {
            // A look has its part of the band.
            let look = first.product.description.get("look");
            let parts = look.and_then(|l| l.split_once('/')?.1.parse().ok());
            let band = wavelength / (2.0 * resolution) / parts.unwrap_or(1.0);
            let lost = middle.squint.abs() / band;
            println!("Doppler bands: {:.2} % not shared", 100.0 * lost.min(1.0));
            d.set("doppler_band_not_shared", format!("{:.5}", lost.min(1.0)));
        }
        if let Ok(bandwidth) = first.product.description.parse("range_bandwidth") {
            let lost = middle.spectral_shift(wavelength, bandwidth);
            println!(
                "range spectra: {:.2} % not shared on level ground",
                100.0 * lost
            );
            d.set("range_band_not_shared", format!("{lost:.5}"));
        }
        let per_metre: Vec<f32> = baseline
            .per_metre(&grid, common.looks)
            .iter()
            .map(|v| -v)
            .collect();
        write_f32(&file(&output, ".radians_per_metre.f32"), &per_metre)?;
    }
    if let (Ok(t), false) = (
        tide(&grid, [&first, &second], wavelength, common.looks),
        common.tide,
    ) {
        let t: Vec<f64> = t.iter().map(|&v| f64::from(v)).collect();
        let (low, high) = ends(&t);
        println!(
            "tide of the solid Earth: {:+.2} rad, and {:.3} rad of that change over the image; not \
             removed",
            0.5 * (low + high),
            high - low
        );
        d.set("solid_earth_tide", format!("{low:.4} to {high:.4} rad"));
    }

    if measure {
        // 128 pixels if they fit, for a sharp correlation.
        let n = 128.min(1 << grid.rows.min(grid.columns).max(8).ilog2());
        let found = (n >= 32).then(|| displacement(&first.product, &second.product, n, 200));
        match found.flatten() {
            None => println!("offsets: the magnitudes of the images are not correlated"),
            Some(o) => {
                let metres = grid.metres();
                let text = format!(
                    "rows {:+.3} ± {:.3}, columns {:+.3} ± {:.3} pixels ({:+.2} m south, {:+.2} m \
                     east; medians {:+.3}, {:+.3} pixels), correlation {:.2}, {} of {} chips of {n}",
                    o.rows.0,
                    o.rows.1,
                    o.columns.0,
                    o.columns.1,
                    o.rows.0 * metres.0,
                    o.columns.0 * metres.1,
                    o.median.0,
                    o.median.1,
                    o.correlation,
                    o.chips,
                    o.tried
                );
                println!("offset of the second image: {text}");
                d.set("offset", text);
                if let Some(pass) = &first.pass {
                    let (along, range) = along_and_range(&grid, pass, o.median.0, o.median.1);
                    println!(
                        "  median: {along:+.2} m along the track, {range:+.2} m in slant range"
                    );
                    d.set("offset_along_and_range", format!("{along:.3} {range:.3}"));
                }
            }
        }
    }

    let (image, ramp) = form(&first, &second, wavelength, &common)?;
    let columns = image.grid.columns;
    if let Some(r) = ramp {
        println!(
            "ramp taken off: {:+.4} rad per row, {:+.4} rad per column of the result",
            r.per_row, r.per_column
        );
        d.set(
            "ramp",
            format!("{} {} {}", r.constant, r.per_row, r.per_column),
        );
    }
    let phase = image.phase();
    let present: Vec<f64> = (image.coherence.iter().zip(&phase))
        .filter(|(_, p)| p.is_finite())
        .map(|(&c, _)| c.into())
        .collect();
    let mean = present.iter().sum::<f64>() / present.len().max(1) as f64;
    println!(
        "{} x {columns} cells; mean coherence {mean:.3}, {:.1} % at least {}",
        image.grid.rows,
        100.0
            * present
                .iter()
                .filter(|&&c| c >= common.coherence.into())
                .count() as f64
            / phase.len() as f64,
        common.coherence
    );
    d.set("mean_coherence", format!("{mean:.4}"));
    if let Some((mean, spread)) = phase_statistics(&phase, &image.coherence, common.coherence) {
        println!("phase of these: mean {mean:+.4} rad, standard deviation {spread:.4} rad");
        d.set("phase_mean", format!("{mean:.5}"));
        d.set("phase_deviation", format!("{spread:.5}"));
    }

    let interferogram = image.cross.iter().flat_map(|v| [v.re, v.im]);
    write_f32(
        &file(&output, ".ifg.c64"),
        &interferogram.collect::<Vec<f32>>(),
    )?;
    write_f32(&file(&output, ".phase.f32"), &phase)?;
    write_both(
        &output,
        "coherence",
        &image.coherence,
        columns,
        Scale::Grey(0.0, 1.0),
        "",
    )?;
    let light = brightness(&image.power);
    let over = file(&output, ".phase.png");
    write_map(&over, &phase, columns, Scale::Phase, "rad", &light)?;
    let amplitude: Vec<f32> = image.power.iter().map(|p| p.sqrt()).collect();
    let shown: Vec<f32> = light.iter().map(|v| (v - 0.35) / 0.65).collect();
    let picture = file(&output, ".amplitude.png");
    write_map(&picture, &shown, columns, Scale::Grey(0.0, 1.0), "", &[])?;
    write_f32(&file(&output, ".amplitude.f32"), &amplitude)?;
    if args.get("--unwrap").is_some() {
        let u = unwrap(
            &phase,
            &image.coherence,
            columns,
            common.coherence,
            SMALLEST,
        );
        println!("unwrapped: {}", describe_report(&u.report));
        d.set("unwrapped", describe_report(&u.report));
        write_both(
            &output,
            "unwrapped",
            &u.phase,
            columns,
            Scale::signed(&u.phase),
            "rad",
        )?;
        let areas: Vec<f32> = u.components.iter().map(|&c| c as f32).collect();
        write_f32(&file(&output, ".areas.f32"), &areas)?;
        let scale = -1e3 * wavelength / (4.0 * std::f64::consts::PI);
        let moved: Vec<f32> = u
            .phase
            .iter()
            .map(|&p| (scale * f64::from(p)) as f32)
            .collect();
        d.set(
            "displacement",
            "mm towards the radar, from the unwrapped phase, constant unknown",
        );
        write_both(
            &output,
            "displacement",
            &moved,
            columns,
            Scale::signed(&moved),
            "mm",
        )?;
    }
    d.set(
        "samples",
        "little-endian f32, row by row, NaN where there is no value",
    );
    d.write(&file(&output, ".txt"))?;
    println!("wrote {}.*", output.display());
    Ok(())
}

fn ends(values: &[f64]) -> (f64, f64) {
    let low = values.iter().copied().fold(f64::MAX, f64::min);
    (low, values.iter().copied().fold(f64::MIN, f64::max))
}

/// Cells within the radius of the reference, m.
fn reference_cells(grid: &MapGrid, [latitude, longitude, radius]: [f64; 3]) -> Vec<usize> {
    let (row, column) = grid.position(latitude, longitude);
    let (down, across) = grid.metres();
    let cells = (0..grid.rows * grid.columns).filter(|i| {
        let (r, c) = ((i / grid.columns) as f64, (i % grid.columns) as f64);
        ((r - row) * down).hypot((c - column) * across) <= radius
    });
    cells.collect()
}

pub fn sbas(args: &[&str]) -> Result<()> {
    let own = [
        "--images",
        "--list",
        "--output",
        "--reference",
        "--max-days",
        "--max-baseline",
        "--dem-error",
        "--repair",
        "--min-temporal-coherence",
    ];
    let flags = ["--deramp", "--allow-differences", "--write-pairs"];
    let args = Arguments::new(args, &[&COMMON[..], &own].concat(), &flags)?;
    let output = PathBuf::from(args.required("--output")?);
    let common = Common::new(&args)?;
    let limit = |name: &str, default: f64| -> Result<f64> {
        let value = args.number(name)?.unwrap_or(default);
        let sound = value > 0.0;
        sound
            .then_some(value)
            .ok_or_else(|| invalid(name, &value.to_string()))
    };
    let (most_days, most_metres) = (limit("--max-days", 48.0)?, limit("--max-baseline", 500.0)?);
    let least = share(&args, "--min-temporal-coherence", 0.7)? as f32;
    let place = match args.get("--reference") {
        None => None,
        Some(text) => {
            let two = numbers::<2>(text).map(|[a, b]| [a, b, 100.0]);
            let place = numbers::<3>(text).or(two);
            Some(place.ok_or_else(|| invalid("--reference", text))?)
        }
    };
    let list;
    let names: Vec<&str> = match (args.get("--images"), args.get("--list")) {
        (Some(names), None) => names.split(',').collect(),
        (None, Some(path)) => {
            list = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
            let lines = list.lines().map(str::trim);
            lines
                .filter(|l| !l.is_empty() && !l.starts_with('#'))
                .collect()
        }
        _ => return Err("one of --images and --list is required".into()),
    };
    if names.len() < 3 {
        return Err("a time series needs at least three images".into());
    }

    // Dates and orbits.
    let mut scenes: Vec<(&str, Scene)> = Vec::new();
    for name in names {
        scenes.push((name, read_scene(name, false)?));
    }
    scenes.sort_by(|a, b| a.1.time.seconds_since(b.1.time).total_cmp(&0.0));
    let first = &scenes[0].1;
    for (name, scene) in &scenes[1..] {
        let (a, b) = (&first.product.description, &scene.product.description);
        for d in check_compatible(a, b, common.lenient).map_err(|e| format!("{name}: {e}"))? {
            println!("WARNING: {name} was processed differently, {d}");
        }
    }
    let days: Vec<f64> = scenes
        .iter()
        .map(|(_, s)| s.time.seconds_since(first.time) / 86_400.0)
        .collect();
    if let Some(i) = days.windows(2).position(|w| w[1] - w[0] < 0.5) {
        let (a, b) = (scenes[i].0, scenes[i + 1].0);
        return Err(format!("{a} and {b} are of the same pass").into());
    }
    let grid = MapGrid::of(&first.product.description)?;
    let cells = grid.multilooked(common.looks);
    let wavelength: f64 = first.product.description.parse("wavelength")?;
    let mut baselines = Vec::new();
    for (name, scene) in &scenes {
        let (Some(a), Some(b)) = (&first.pass, &scene.pass) else {
            return Err(format!("{name}: there are no antenna positions for the baselines").into());
        };
        baselines.push(Baseline::new(&grid, a, b, wavelength)?);
    }
    let perpendicular: Vec<f64> = baselines.iter().map(|b| b.middle().perpendicular).collect();
    println!("{:>27} {:>9} {:>15}  image", "date", "days", "baseline, m");
    for (((name, scene), day), metres) in scenes.iter().zip(&days).zip(&perpendicular) {
        println!(
            "{:>27} {day:>9.3} {metres:>+15.1}  {name}",
            scene.time.to_string()
        );
    }
    let pairs = sbas::network(&days, &perpendicular, most_days, most_metres);
    let groups = sbas::groups(days.len(), pairs.iter().copied());
    if groups.iter().any(|&g| g != 0) {
        return Err(format!(
            "pairs of at most {most_days} days and {most_metres} m do not connect all dates; the \
             dates belong to these groups, by the first of each: {groups:?}"
        )
        .into());
    }
    println!("{} pairs of {} dates", pairs.len(), days.len());
    let sensitivity: Vec<f64> = baselines.iter().map(|b| b.middle().per_metre).collect();
    let heights = switch(&args, "--dem-error", days.len() >= 5)?;
    match sbas::precision(&days, &sensitivity, wavelength, heights) {
        Some((speed, metres)) => println!(
            "1 rad of noise at each date makes {speed:.1} mm/yr of velocity{}",
            if heights {
                format!(" and {metres:.1} m of height")
            } else {
                String::new()
            }
        ),
        None => {
            return Err(
                "these dates and baselines do not determine the error of the terrain model \
                        beside the velocity; use --dem-error off"
                    .into(),
            );
        }
    }

    // Interferograms, unwrapped.
    for (name, scene) in &mut scenes {
        let read = Product::read(Path::new(name)).map_err(|e| format!("{name}: {e}"))?;
        scene.product = read;
    }
    let (mut phase, mut coherence, mut reports) = (Vec::new(), Vec::new(), Vec::new());
    for &(a, b) in &pairs {
        let (image, _) = form(&scenes[a].1, &scenes[b].1, wavelength, &common)?;
        let wrapped = image.phase();
        let u = unwrap(
            &wrapped,
            &image.coherence,
            cells.columns,
            common.coherence,
            SMALLEST,
        );
        println!("pair {a}-{b}: {}", describe_report(&u.report));
        phase.push(u.phase);
        coherence.push(image.coherence);
        reports.push(u.report);
    }
    scenes
        .iter_mut()
        .for_each(|(_, s)| s.product.image = Vec::new());

    // All relative to one place.
    let (place, reference) = match place {
        Some(place) => (place, reference_cells(&cells, place)),
        None => {
            let worst = |i: usize| {
                let seen = phase.iter().all(|p| p[i].is_finite());
                let values = coherence.iter().map(|c| c[i]);
                if seen {
                    values.fold(1.0, f32::min)
                } else {
                    0.0
                }
            };
            let all = 0..cells.rows * cells.columns;
            let best = all.max_by(|&i, &j| worst(i).total_cmp(&worst(j)));
            let best = best.ok_or("the images have no cells")?;
            let latitude = cells.latitude + (best / cells.columns) as f64 * cells.latitude_step;
            let longitude = cells.longitude + (best % cells.columns) as f64 * cells.longitude_step;
            ([latitude, longitude, 0.0], vec![best])
        }
    };
    if reference.is_empty() {
        return Err("the reference area is not in the images, or smaller than a cell".into());
    }
    for ((values, weights), &(a, b)) in phase.iter_mut().zip(&coherence).zip(&pairs) {
        let (mut sum, mut total) = (0.0, 0.0);
        for &i in reference.iter().filter(|&&i| values[i].is_finite()) {
            sum += f64::from(values[i]) * f64::from(weights[i]);
            total += f64::from(weights[i]);
        }
        if total == 0.0 {
            return Err(format!(
                "nothing in the reference area is coherent in the pair {a}-{b}; choose another \
                 --reference, or fewer pairs"
            )
            .into());
        }
        let mean = (sum / total) as f32;
        values.iter_mut().for_each(|v| *v -= mean);
    }
    println!(
        "reference: {:.6}, {:.6}, {} cells within {} m",
        place[0],
        place[1],
        reference.len(),
        place[2]
    );

    // Do the pairs add up?
    let triplets = sbas::triplets(&pairs);
    let (mut looked, mut wrong, mut worst) = (0, 0, 0.0f64);
    let mut squares = 0.0;
    for t in &triplets {
        let c = sbas::closure(t.map(|i| &phase[i][..]));
        looked += c.pixels;
        wrong += c.wrong;
        squares += c.pixels as f64 * (c.deviation.powi(2) + c.mean.powi(2));
        let share = c.wrong as f64 / c.pixels.max(1) as f64;
        worst = worst.max(share);
        if share > 0.01 {
            let names = t.map(|i| format!("{}-{}", pairs[i].0, pairs[i].1));
            println!(
                "  {}: {:.1} % of the cells are off by whole cycles",
                names.join(", "),
                100.0 * share
            );
        }
    }
    let spread = (squares / looked.max(1) as f64).sqrt();
    let share_wrong = wrong as f64 / looked.max(1) as f64;
    let closure = format!(
        "{} triplets; rms {spread:.4} rad; {:.3} % of the cells off by whole cycles, {:.2} % in the \
         worst triplet",
        triplets.len(),
        100.0 * share_wrong,
        100.0 * worst
    );
    println!("closure: {closure}");

    let per_metre: Vec<Vec<f32>> = baselines
        .iter()
        .map(|b| b.per_metre(&grid, common.looks))
        .collect();
    let options = Options {
        heights,
        repair: switch(&args, "--repair", true)?,
    };
    let stack = Stack {
        days: &days,
        pairs: &pairs,
        phase: &phase,
        coherence: &coherence,
        per_metre: &per_metre,
        wavelength,
    };
    let mut solution = sbas::invert(&stack, options);
    let summary = format!(
        "{} of {} cells; {} more lack pairs that connect all dates; {} phases of {} corrected by \
         whole cycles",
        solution.solved,
        cells.rows * cells.columns,
        solution.unconnected,
        solution.repaired,
        phase.iter().flatten().filter(|v| v.is_finite()).count()
    );
    println!("solved: {summary}");
    let good: Vec<bool> = solution
        .temporal_coherence
        .iter()
        .map(|&c| c >= least)
        .collect();
    let kept = good.iter().filter(|&&g| g).count();
    println!("temporal coherence of at least {least}: {kept} cells");
    let maps = [
        &mut solution.velocity,
        &mut solution.velocity_error,
        &mut solution.height,
    ];
    for map in maps.into_iter().chain(&mut solution.displacement) {
        for (v, _) in map.iter_mut().zip(&good).filter(|(_, g)| !**g) {
            *v = f32::NAN;
        }
    }

    let mut d = Description::default();
    cells.describe(&mut d);
    let texts = |f: &dyn Fn(usize) -> String| (0..days.len()).map(f).collect::<Vec<_>>().join(" ");
    d.set("dates", texts(&|i| scenes[i].1.time.to_string()));
    d.set("days", texts(&|i| format!("{:.6}", days[i])));
    d.set(
        "perpendicular_baselines",
        texts(&|i| format!("{:.3}", perpendicular[i])),
    );
    let names: Vec<&str> = scenes.iter().map(|(n, _)| *n).collect();
    d.set("images", names.join(","));
    d.set("wavelength", wavelength);
    common.describe(&mut d);
    d.set("max_days", most_days);
    d.set("max_baseline", most_metres);
    d.set(
        "reference",
        format!("{},{},{}", place[0], place[1], place[2]),
    );
    d.set("min_temporal_coherence", least);
    d.set("closure", closure);
    d.set("solved", summary);
    d.set(
        "sign",
        "positive towards the radar, relative to the reference",
    );
    d.set(
        "velocity",
        "mm per year of 365.25 days; velocity_error is its standard error",
    );
    d.set(
        "displacement",
        "mm since the first date, one map for each date; what the error of the terrain model \
         makes is removed if that was estimated",
    );
    d.set(
        "dem_error",
        if heights {
            "m, ground minus terrain model"
        } else {
            "not estimated"
        },
    );
    d.set(
        "samples",
        "little-endian f32, row by row, NaN where there is no value",
    );
    let columns = cells.columns;
    let velocity = &solution.velocity;
    write_both(
        &output,
        "velocity",
        velocity,
        columns,
        Scale::signed(velocity),
        "mm/yr",
    )?;
    let errors = &solution.velocity_error;
    write_f32(&file(&output, ".velocity_error.f32"), errors)?;
    if heights {
        let map = &solution.height;
        write_both(&output, "dem_error", map, columns, Scale::signed(map), "m")?;
    }
    let quality = &solution.temporal_coherence;
    write_both(
        &output,
        "temporal_coherence",
        quality,
        columns,
        Scale::Grey(0.0, 1.0),
        "",
    )?;
    write_f32(
        &file(&output, ".displacement.f32"),
        &solution.displacement.concat(),
    )?;
    let last = solution.displacement.last().expect("there are dates");
    let picture = file(&output, ".displacement_last.png");
    write_map(&picture, last, columns, Scale::signed(last), "mm", &[])?;
    let mut table = String::from(
        "first,second,days,perpendicular_m,mean_coherence,unwrapped,areas,residues,cycles\n",
    );
    for (i, (&(a, b), r)) in pairs.iter().zip(&reports).enumerate() {
        let mean =
            coherence[i].iter().map(|&c| f64::from(c)).sum::<f64>() / coherence[i].len() as f64;
        table += &format!(
            "{},{},{:.3},{:.2},{mean:.4},{},{},{},{}\n",
            scenes[a].1.time,
            scenes[b].1.time,
            days[b] - days[a],
            perpendicular[b] - perpendicular[a],
            r.unwrapped,
            r.components,
            r.positive + r.negative,
            r.cycles
        );
        if args.get("--write-pairs").is_some() {
            let map = format!("pair_{a}_{b}");
            write_both(
                &output,
                &map,
                &phase[i],
                columns,
                Scale::signed(&phase[i]),
                "rad",
            )?;
        }
    }
    std::fs::write(file(&output, ".pairs.csv"), table)?;
    d.write(&file(&output, ".txt"))?;
    println!("wrote {}.*", output.display());
    Ok(())
}
