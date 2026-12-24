//! Commands for real data: `focus` an L0B product, and `compare` the result with an
//! RSLC product.

use std::{
    error::Error,
    io::Write as _,
    ops::Range,
    path::{Path, PathBuf},
    str::FromStr,
    time::Instant,
};

use nisar_bp::{
    analysis::AxisResponse,
    bp_vulkan::{VulkanBackprojector, VulkanConfig},
    compare::{
        Agreement, Correlate, OffsetStatistics, PhaseTrend, PointResponse, View, point_response,
        point_targets,
    },
    dem::{Raster, Terrain},
    focus::{
        Backend, Balance, Centroid, Focuser, GeographicGrid, Grid, NISAR_BORESIGHT, RangeFilter,
        Settings,
    },
    geometry::{SPEED_OF_LIGHT, Timing},
    l0b::{ChannelId, L0bFile},
    orbit::WGS84,
    product::{Description, Product},
    rslc::RslcFile,
    sim::RangeWindow,
    vulkan::DeviceSelector,
};
use num_complex::{Complex32, Complex64};

pub const USAGE: &str = "\
focus options (real data; needs the feature hdf5):
  --input <file>              NISAR L0B (RRSD) product; required
  --output <name>             writes <name>.c64, .coverage, .txt and .png; required
  --channel <f>/<tx><rx>      frequency and polarisation (default: A/HH)
  --box <S,W,N,E>             geographic grid: limits in degrees ...
  --spacing <deg>[,<deg>]     ... and spacing in latitude and longitude
                              (default: 0.0001)
  --radar-grid <l0:l1,s0:s1>  instead, these lines and samples of the image in the
                              product given with --rslc, with its phase convention
  --rslc <file>               RSLC product of the same pass; range delay and Doppler
                              centroid are taken from it, and the radar grid
  --orbit l0b|rslc            source of the orbit (default: rslc if given)
  --dem <tif>[,<tif>...]      terrain heights above sea level, latitude/longitude
                              GeoTIFF (default: 0 everywhere)
  --geoid <tif>               height of the geoid, added to them
  --height <m>                added to all heights (default: 0)
  --doppler attitude|rslc|<Hz>  middle of the processed beam (default: rslc if
                              given, else from the attitude in the L0B product)
  --azimuth-resolution <m>    sets the processed beam (default: 6, as RSLC)
  --azimuth-window rect|hamming|hann   (default: rect, as RSLC)
  --range-window kaiser[:<beta>]|none|rect|hamming|hann
                              kaiser tapers the replica in time (default:
                              kaiser:1.6, as RSLC), the others the spectrum
  --equalise                  takes no value; divide the chirp spectrum out
  --range-delay <m>|none      correction of the range axis (default: from the RSLC)
  --troposphere on|off        delay of the dry atmosphere (default: on, as RSLC)
  --timing exact|stop-and-go  (default: exact)
  --balance gaps|intervals|none   weights for varying pulse intervals, and for
                              ranges missed while transmitting (default: gaps)
  --min-coverage <0..1>       set pixels seen for a smaller share of the beam to 0
                              (default: 0; the coverage is always written)
  --block <n>                 pixels per side of the blocks processed (default: 512)
  --backend cpu|vulkan, --device <index|name>

compare options (needs the feature hdf5):
  --image <name>              output of focus --radar-grid
  --rslc <file>               the product whose grid it is on
  --targets <n>               point-like targets to measure (default: 6)";

type Result<T> = std::result::Result<T, Box<dyn Error>>;

/// Options as given, `--name value`.
struct Arguments<'a>(Vec<(&'a str, &'a str)>);

impl<'a> Arguments<'a> {
    fn new(mut args: &[&'a str], known: &[&str], flags: &[&str]) -> Result<Self> {
        let mut options: Vec<(&str, &str)> = Vec::new();
        while let [name, rest @ ..] = args {
            if options.iter().any(|(n, _)| n == name) {
                return Err(format!("{name} is given twice").into());
            }
            if flags.contains(name) {
                options.push((name, ""));
                args = rest;
                continue;
            }
            if !known.contains(name) {
                return Err(format!("unknown option {name}").into());
            }
            let [value, rest @ ..] = rest else {
                return Err(format!("{name} needs a value").into());
            };
            options.push((name, value));
            args = rest;
        }
        Ok(Self(options))
    }

    fn get(&self, name: &str) -> Option<&'a str> {
        self.0.iter().find(|(n, _)| *n == name).map(|(_, v)| *v)
    }

    fn required(&self, name: &str) -> Result<&'a str> {
        self.get(name)
            .ok_or_else(|| format!("{name} is required").into())
    }

    fn parse<T: FromStr>(&self, name: &str) -> Result<Option<T>> {
        let parse = |v: &str| v.parse().map_err(|_| invalid(name, v));
        self.get(name).map(parse).transpose()
    }

    /// A finite number.
    fn number(&self, name: &str) -> Result<Option<f64>> {
        match self.parse::<f64>(name)? {
            Some(v) if !v.is_finite() => Err(invalid(name, &v.to_string())),
            v => Ok(v),
        }
    }
}

fn invalid(name: &str, value: &str) -> Box<dyn Error> {
    format!("invalid value for {name}: {value}").into()
}

fn channel_id(text: &str) -> Option<ChannelId> {
    let mut letters = text.chars();
    let id = ChannelId {
        frequency: letters.next()?,
        tx: letters.nth(1)?,
        rx: letters.next()?,
    };
    (id.to_string() == text).then_some(id)
}

fn window(name: &str) -> Option<RangeWindow> {
    Some(match name {
        "rect" => RangeWindow::Rectangular,
        "hamming" => RangeWindow::RaisedCosine { alpha: 0.54 },
        "hann" => RangeWindow::RaisedCosine { alpha: 0.5 },
        _ => return None,
    })
}

fn numbers<const N: usize>(text: &str) -> Option<[f64; N]> {
    let values: Option<Vec<f64>> = text.split(',').map(|v| v.parse().ok()).collect();
    let values: [f64; N] = values?.try_into().ok()?;
    values.iter().all(|v| v.is_finite()).then_some(values)
}

fn range(text: &str) -> Option<Range<usize>> {
    let (start, end) = text.split_once(':')?;
    let range = start.parse().ok()?..end.parse().ok()?;
    (!range.is_empty()).then_some(range)
}

/// Pixels held in memory.
const MOST_PIXELS: usize = 1 << 28;

fn geographic_grid(limits: [f64; 4], spacing: (f64, f64)) -> Option<GeographicGrid> {
    let [south, west, north, east] = limits;
    let (dy, dx) = spacing;
    let sound = -90.0 <= south && south < north && north <= 90.0 && west < east;
    if !(sound && east - west <= 360.0 && dy > 0.0 && dx > 0.0) {
        return None;
    }
    let count = |length: f64, d: f64| (length / d + 1e-6).floor() as usize + 1;
    Some(GeographicGrid {
        north,
        west,
        latitude_spacing: dy,
        longitude_spacing: dx,
        rows: count(north - south, dy),
        columns: count(east - west, dx),
    })
}

pub fn focus(args: &[&str]) -> Result<()> {
    let args = Arguments::new(
        args,
        &[
            "--input",
            "--output",
            "--channel",
            "--box",
            "--spacing",
            "--radar-grid",
            "--rslc",
            "--orbit",
            "--dem",
            "--geoid",
            "--height",
            "--doppler",
            "--azimuth-resolution",
            "--azimuth-window",
            "--range-window",
            "--range-delay",
            "--troposphere",
            "--timing",
            "--balance",
            "--min-coverage",
            "--block",
            "--backend",
            "--device",
        ],
        &["--equalise"],
    )?;
    let started = Instant::now();
    let output = PathBuf::from(args.required("--output")?);
    let input = Path::new(args.required("--input")?);
    let file = L0bFile::open(input)?;
    let id = args.get("--channel").unwrap_or("A/HH");
    let id = channel_id(id).ok_or_else(|| invalid("--channel", id))?;
    let polarisation = format!("{}{}", id.tx, id.rx);
    let channel = file.channel(id)?;
    let epoch = channel.epoch();
    let side = file.look_side()?;
    let rslc = args.get("--rslc").map(|p| RslcFile::open(p.as_ref()));
    let rslc = rslc.transpose()?;
    let needs_rslc = |what: &str| format!("{what} needs --rslc");

    let orbit_source = args
        .get("--orbit")
        .unwrap_or(if rslc.is_some() { "rslc" } else { "l0b" });
    let orbit = match (orbit_source, &rslc) {
        ("l0b", _) => file.orbit(epoch)?,
        ("rslc", Some(rslc)) => rslc.orbit(epoch)?,
        ("rslc", None) => return Err(needs_rslc("--orbit rslc").into()),
        (other, _) => return Err(invalid("--orbit", other)),
    };

    let doppler_source =
        args.get("--doppler")
            .unwrap_or(if rslc.is_some() { "rslc" } else { "attitude" });
    let centroid = match (doppler_source, &rslc) {
        ("rslc", Some(rslc)) => Centroid::Table(rslc.doppler(id.frequency, epoch)?),
        ("rslc", None) => return Err(needs_rslc("--doppler rslc").into()),
        ("attitude", _) => Centroid::Attitude {
            attitude: file.attitude(epoch)?,
            boresight: NISAR_BORESIGHT,
        },
        _ => Centroid::Doppler(args.number("--doppler")?.expect("is given")),
    };

    let mut settings = Settings::nisar(centroid);
    if let Some(resolution) = args.number("--azimuth-resolution")? {
        // At 3 m the beam would be twice that of the antenna.
        if !(2.0..=1000.0).contains(&resolution) {
            return Err(invalid("--azimuth-resolution", &resolution.to_string()));
        }
        settings.azimuth_resolution = resolution;
    }
    if let Some(name) = args.get("--azimuth-window") {
        settings.azimuth_window = window(name).ok_or_else(|| invalid("--azimuth-window", name))?;
    }
    let range_window = args.get("--range-window").unwrap_or("kaiser");
    let equalise = args.get("--equalise").is_some();
    settings.range_filter = match (range_window, window(range_window)) {
        (_, Some(shape)) if equalise => RangeFilter::Equalised(shape),
        (_, Some(shape)) => RangeFilter::Window(shape),
        _ if equalise => return Err("--equalise needs --range-window rect|hamming|hann".into()),
        ("none", _) => RangeFilter::Kaiser(0.0),
        ("kaiser", _) => settings.range_filter,
        (other, _) => {
            let beta = other.strip_prefix("kaiser:").and_then(|b| b.parse().ok());
            let beta = beta.filter(|b| (0.0..=20.0).contains(b));
            RangeFilter::Kaiser(beta.ok_or_else(|| invalid("--range-window", other))?)
        }
    };
    settings.range_delay = match (args.get("--range-delay"), &rslc) {
        (None, Some(rslc)) => Some(rslc.range_delay(id.frequency, &polarisation)?),
        (None | Some("none"), _) => None,
        _ => args.number("--range-delay")?,
    };
    let switch = |name: &str, default: bool| match args.get(name) {
        None => Ok(default),
        Some("on") => Ok(true),
        Some("off") => Ok(false),
        Some(other) => Err(invalid(name, other)),
    };
    settings.troposphere = switch("--troposphere", true)?;
    settings.timing = match args.get("--timing") {
        None | Some("exact") => Timing::LightTime,
        Some("stop-and-go") => Timing::StopAndGo,
        Some(other) => return Err(invalid("--timing", other)),
    };
    settings.balance = match args.get("--balance") {
        None | Some("gaps") => Balance::Gaps,
        Some("intervals") => Balance::Intervals,
        Some("none") => Balance::None,
        Some(other) => return Err(invalid("--balance", other)),
    };
    let least = args.number("--min-coverage")?.unwrap_or(0.0);
    let block: usize = args.parse("--block")?.unwrap_or(512);
    if block == 0 {
        return Err(invalid("--block", "0"));
    }

    let rasters = args.get("--dem").into_iter().flat_map(|v| v.split(','));
    let terrain = Terrain {
        elevation: rasters
            .map(|p| Raster::open(p.as_ref()))
            .collect::<std::result::Result<_, _>>()?,
        geoid: args
            .get("--geoid")
            .map(|p| Raster::open(p.as_ref()))
            .transpose()?,
        offset: args.number("--height")?.unwrap_or(0.0),
    };

    let mut description = Description::default();
    // The deramping of the RSLC, as wavelength, for radar grids.
    let mut deramp = None;
    let grid = match (args.get("--box"), args.get("--radar-grid")) {
        (Some(limits), None) => {
            let spacing = args.get("--spacing").unwrap_or("0.0001");
            let bad = || invalid("--spacing", spacing);
            let pair = numbers::<1>(spacing).map(|[d]| (d, d));
            let pair = pair.or_else(|| numbers::<2>(spacing).map(|[a, b]| (a, b)));
            let pair = pair.ok_or_else(bad)?;
            let limits_given = numbers(limits).ok_or_else(|| invalid("--box", limits))?;
            let g = geographic_grid(limits_given, pair).ok_or_else(|| invalid("--box", limits))?;
            description.set("grid", "geographic, EPSG:4326, rows from north to south");
            description.set("first_latitude", g.north);
            description.set("first_longitude", g.west);
            description.set("latitude_spacing", -g.latitude_spacing);
            description.set("longitude_spacing", g.longitude_spacing);
            description.set("phase", "of the scatterer; that of the range is removed");
            Grid::Geographic(g)
        }
        (None, Some(text)) => {
            let rslc = rslc.as_ref().ok_or_else(|| needs_rslc("--radar-grid"))?;
            let whole = rslc.grid(id.frequency, epoch)?;
            let parts = text.split_once(',');
            let parts = parts.and_then(|(l, s)| Some((range(l)?, range(s)?)));
            let (lines, samples) = parts
                .filter(|(l, s)| l.end <= whole.lines && s.end <= whole.samples)
                .ok_or_else(|| invalid("--radar-grid", text))?;
            let (raw, image) = (
                channel.centre_frequency(),
                rslc.centre_frequency(id.frequency)?,
            );
            if (raw / image - 1.0).abs() > 1e-9 {
                return Err(format!("the RSLC is centred on {image} Hz, not {raw} Hz").into());
            }
            let g = whole.window(lines.clone(), samples.clone());
            description.set(
                "grid",
                "radar, zero-Doppler time by slant range, as the RSLC",
            );
            description.set("first_line", lines.start);
            description.set("first_sample", samples.start);
            description.set("first_time", format!("{:.9}", g.first_time));
            description.set("line_interval", g.line_interval);
            description.set("near_range", format!("{:.6}", g.near_range));
            description.set("range_spacing", g.range_spacing);
            description.set(
                "phase",
                "as in RSLC: -4 pi r / wavelength, r that of the grid",
            );
            deramp = Some((g, SPEED_OF_LIGHT / image));
            Grid::Radar(g)
        }
        _ => return Err("either --box or --radar-grid is required".into()),
    };
    let (rows, columns) = grid.shape();
    if rows.checked_mul(columns).is_none_or(|n| n > MOST_PIXELS) {
        return Err(format!("{rows} x {columns} pixels are more than {MOST_PIXELS}").into());
    }

    let backend = match args.get("--backend") {
        None | Some("cpu") => {
            if args.get("--device").is_some() {
                return Err("--device needs --backend vulkan".into());
            }
            Backend::Cpu
        }
        Some("vulkan") => {
            let device =
                args.get("--device").map_or(DeviceSelector::Best, |d| {
                    match d.parse::<DeviceSelector>() {
                        Ok(device) => device,
                        Err(never) => match never {},
                    }
                });
            let vulkan = VulkanBackprojector::new(VulkanConfig {
                device,
                ..VulkanConfig::default()
            })?;
            println!("device: {}", vulkan.device_info());
            Backend::Vulkan(Box::new(vulkan))
        }
        Some(other) => return Err(invalid("--backend", other)),
    };

    let name = |p: &Path| p.file_name().map(|n| n.to_string_lossy().into_owned());
    description.set("input", name(input).unwrap_or_default());
    description.set("channel", id);
    description.set("epoch", epoch);
    description.set("wavelength", SPEED_OF_LIGHT / channel.centre_frequency());
    description.set("orbit", orbit_source);
    description.set("doppler", doppler_source);
    description.set("azimuth_resolution", settings.azimuth_resolution);
    description.set("azimuth_window", format!("{:?}", settings.azimuth_window));
    description.set("range_filter", format!("{:?}", settings.range_filter));
    let delay = settings.range_delay;
    description.set(
        "range_delay",
        delay.map_or("none".into(), |d| d.to_string()),
    );
    description.set("troposphere", settings.troposphere);
    description.set("timing", format!("{:?}", settings.timing));
    description.set("balance", format!("{:?}", settings.balance));
    let heights = [args.get("--dem"), args.get("--geoid")];
    let heights: Vec<&str> = heights.into_iter().flatten().collect();
    description.set(
        "heights",
        format!("{} + {} m", heights.join(" + "), terrain.offset),
    );
    if delay.is_none() {
        println!("note: without --rslc or --range-delay, ranges contain the electronic delay");
    }

    let focuser = Focuser::new(&channel, &orbit, settings)?;
    let recorded = focuser.recorded();
    println!(
        "{rows} x {columns} pixels; echoes from {} to {}",
        epoch.plus(recorded.0),
        epoch.plus(recorded.1)
    );
    let mut image = vec![Complex32::ZERO; rows * columns];
    let mut coverage = vec![0.0; rows * columns];
    let tiles: Vec<(usize, usize)> = (0..rows)
        .step_by(block)
        .flat_map(|r| (0..columns).step_by(block).map(move |c| (r, c)))
        .collect();
    let mut updates = 0.0;
    let mut projecting = 0.0;
    let mut dopplers = (f64::MAX, f64::MIN);
    for (i, &(row, column)) in tiles.iter().enumerate() {
        let part = (
            row..(row + block).min(rows),
            column..(column + block).min(columns),
        );
        let pixels = grid.pixels(part.clone(), &orbit, side, &terrain)?;
        let clock = Instant::now();
        let result = focuser.focus(&backend, &pixels)?;
        projecting += clock.elapsed().as_secs_f64();
        dopplers = (
            dopplers.0.min(result.doppler),
            dopplers.1.max(result.doppler),
        );
        let width = part.1.len();
        for (k, (v, &c)) in result.image.iter().zip(&result.coverage).enumerate() {
            let (y, x) = (row + k / width, column + k % width);
            let mut v = *v;
            if let Some((g, wavelength)) = &deramp {
                let phase = -4.0 * std::f64::consts::PI / wavelength * g.range(x);
                v *= Complex64::cis(phase);
            }
            if f64::from(c) >= least {
                image[y * columns + x] = Complex32::new(v.re as f32, v.im as f32);
            }
            coverage[y * columns + x] = c;
        }
        updates += pixels.len() as f64 * result.used_pulses as f64;
        println!(
            "block {}/{}: pulses {:?} ({} with echoes), samples {:?}, Doppler {:.1} Hz; {:.0} s",
            i + 1,
            tiles.len(),
            result.pulses,
            result.used_pulses,
            result.samples,
            result.doppler,
            started.elapsed().as_secs_f64()
        );
        let _ = std::io::stdout().flush();
    }
    println!(
        "{:.1} s for {:.2e} pixels x pulses read, {:.2e} per second, all steps included",
        projecting,
        updates,
        updates / projecting
    );
    description.set(
        "doppler_centroid",
        format!("{:.2} to {:.2} Hz", dopplers.0, dopplers.1),
    );

    // The part that is fully focused.
    let full: Vec<usize> = (0..coverage.len())
        .filter(|&i| coverage[i] >= 1.0)
        .collect();
    let share = full.len() as f64 / coverage.len() as f64;
    let mut summary = format!("{:.1} % of the pixels", 100.0 * share);
    if let (Some(first), Some(last)) = (full.first(), full.last()) {
        let of = |f: fn(usize, usize) -> usize| full.iter().map(move |&i| f(i, columns));
        summary += &format!(
            ", within rows {}..{} and columns {}..{}",
            first / columns,
            last / columns + 1,
            of(|i, c| i % c).min().unwrap_or(0),
            of(|i, c| i % c).max().unwrap_or(0) + 1
        );
    }
    println!("fully focused: {summary}");
    description.set("fully_focused", summary);

    let product = Product {
        rows,
        columns,
        image,
        coverage,
        description,
    };
    product.write(&output)?;
    let (looks, flip) = quicklook_shape(&grid);
    product.write_quicklook(&output, looks, flip)?;
    println!("wrote {}.*", output.display());
    Ok(())
}

/// Looks for roughly square pixels in a picture of at most about 2000 pixels a side,
/// and the flips that put north up for an ascending, left-looking pass.
fn quicklook_shape(grid: &Grid) -> ((usize, usize), (bool, bool)) {
    let ((rows, columns), size, flip) = match grid {
        Grid::Geographic(g) => {
            let middle = g.north - 0.5 * g.rows as f64 * g.latitude_spacing;
            let shrink = middle.to_radians().cos();
            let size = (g.latitude_spacing, g.longitude_spacing * shrink);
            (grid.shape(), size, (false, false))
        }
        // Metres on the ground, roughly: 6.8 km/s, and 40 degrees of incidence.
        Grid::Radar(g) => {
            let size = (6800.0 * g.line_interval, g.range_spacing / 0.64);
            (grid.shape(), size, (true, true))
        }
    };
    let side = size.0.max(size.1);
    let whole = (rows as f64 * size.0).max(columns as f64 * size.1);
    let side = side.max(whole / 2000.0).max(size.0.max(size.1));
    let looks = |d: f64, n: usize| ((side / d).round() as usize).clamp(1, n);
    ((looks(size.0, rows), looks(size.1, columns)), flip)
}

pub fn compare(args: &[&str]) -> Result<()> {
    let args = Arguments::new(args, &["--image", "--rslc", "--targets"], &[])?;
    let product = Product::read(Path::new(args.required("--image")?))?;
    let rslc = RslcFile::open(Path::new(args.required("--rslc")?))?;
    let text = |key: &str| {
        let value = product.description.get(key);
        value.ok_or_else(|| format!("no {key} in the description of the image"))
    };
    let id = text("channel")?;
    let id = channel_id(id).ok_or_else(|| invalid("channel", id))?;
    let polarisation = format!("{}{}", id.tx, id.rx);
    let first_line: usize = product.description.parse("first_line")?;
    let first_sample: usize = product.description.parse("first_sample")?;
    let (rows, columns) = (product.rows, product.columns);
    let lines = first_line..first_line + rows;
    let samples = first_sample..first_sample + columns;
    let reference = rslc.read(id.frequency, &polarisation, lines.clone(), samples.clone())?;
    let epoch = text("epoch")?.parse()?;
    let grid = rslc.grid(id.frequency, epoch)?;
    let grid = grid.window(lines.clone(), samples.clone());
    let (ours, theirs) = (
        View::new(&product.image, columns),
        View::new(&reference, columns),
    );
    let middle = (grid.time(rows / 2), grid.range(columns / 2));
    let doppler = rslc.doppler(id.frequency, epoch)?.value(middle.0, middle.1);
    let centre = doppler * grid.line_interval;
    let wavelength = rslc.wavelength(id.frequency)?;
    let state = rslc.orbit(epoch)?.state(middle.0)?;
    // Speed of the beam over the ground.
    let radius = WGS84.semi_major * (1.0 - WGS84.flattening / 4.0);
    let speed = state.velocity.norm() * radius / state.position.norm();
    let metres = (speed * grid.line_interval, grid.range_spacing);
    println!(
        "lines {lines:?}, samples {samples:?}: {} at a slant range of {:.3} km",
        epoch.plus(middle.0),
        middle.1 / 1e3
    );
    println!(
        "pixels of {:.3} m along the track on the ground, {:.3} m in slant range; Doppler {:.1} Hz",
        metres.0, metres.1, doppler
    );
    let valid = rslc.fully_focused(id.frequency, &polarisation, lines, samples)?;
    let share = |n: usize| 100.0 * n as f64 / (rows * columns) as f64;
    let ours_full = product.coverage.iter().filter(|&&c| c >= 1.0).count();
    let theirs_full = valid.map_or(0, |v| v.iter().filter(|&&v| v).count());
    println!(
        "fully focused: {:.1} % of this image, {:.1} % of the RSLC",
        share(ours_full),
        share(theirs_full)
    );

    println!("\noffset of this image from the RSLC, mean ± standard deviation over chips:");
    for (name, what, least) in [
        ("pixels", Correlate::Pixels, 0.2),
        ("magnitudes", Correlate::Magnitudes, 0.2),
    ] {
        let n = 128.min(1 << rows.min(columns).max(8).ilog2());
        match OffsetStatistics::of(ours, theirs, n, centre, what, least) {
            None => println!("  {name:<10} no correlation above {least}"),
            Some(o) => println!(
                "  {name:<10} along {:+.4} ± {:.4} px ({:+.3} m), range {:+.4} ± {:.4} px ({:+.3} \
                 m); correlation {:.3}, {} chips of {n}",
                o.rows.0,
                o.rows.1,
                o.rows.0 * metres.0,
                o.columns.0,
                o.columns.1,
                o.columns.0 * metres.1,
                o.correlation,
                o.chips
            ),
        }
    }

    println!(
        "\nwhole image: {}",
        Agreement::of(ours, theirs, 0..rows, 0..columns)
    );
    for cell in [16, 32, 64] {
        if let Some(t) = PhaseTrend::of(ours, theirs, cell) {
            println!(
                "  phase in cells of {cell:>2}: mean {:+.4} rad, along {:+.4} rad and range {:+.4} \
                 rad over the image, residual {:.4} rad ({} cells)",
                t.mean, t.along, t.range, t.residual, t.cells
            );
        }
    }
    println!(
        "  1 rad is {:.2} mm of range",
        wavelength / (4.0 * std::f64::consts::PI) * 1e3
    );
    println!("\nby range:");
    let strips = 8.min(columns);
    for i in 0..strips {
        let part = i * columns / strips..(i + 1) * columns / strips;
        let range = grid.range(part.start + part.len() / 2);
        let agreement = Agreement::of(ours, theirs, 0..rows, part);
        println!("  {:.3} km: {agreement}", range / 1e3);
    }
    println!("by line:");
    let strips = 8.min(rows);
    for i in 0..strips {
        let part = i * rows / strips..(i + 1) * rows / strips;
        let agreement = Agreement::of(ours, theirs, part.clone(), 0..columns);
        println!("  {:>5}: {agreement}", first_line + part.start);
    }

    let count = args.parse("--targets")?.unwrap_or(6);
    println!("\npoint-like targets (this image / RSLC), widths and offsets in m:");
    println!(
        "  {:>6} {:>6} {:>13} {:>13} {:>15} {:>15} {:>15} {:>7} {:>5}",
        "line",
        "sample",
        "along -3 dB",
        "range -3 dB",
        "along PSLR",
        "range PSLR",
        "offset",
        "phase",
        "dB"
    );
    for (row, column) in point_targets(theirs, count, 300.0) {
        let measure = |view| point_response(view, (row, column), centre);
        let (Ok(a), Ok(b)) = (measure(ours), measure(theirs)) else {
            println!(
                "  {:>6} {:>6} cannot be measured",
                first_line + row,
                first_sample + column
            );
            continue;
        };
        let pair = |f: fn(&PointResponse) -> AxisResponse, g: fn(&AxisResponse) -> f64, m: f64| {
            format!("{:.2} / {:.2}", g(&f(&a)) * m, g(&f(&b)) * m)
        };
        println!(
            "  {:>6} {:>6} {:>13} {:>13} {:>15} {:>15} {:>15} {:>+7.3} {:>+5.2}",
            first_line + row,
            first_sample + column,
            pair(|r| r.along, |r| r.width, metres.0),
            pair(|r| r.range, |r| r.width, metres.1),
            pair(|r| r.along, |r| r.pslr_db, 1.0),
            pair(|r| r.range, |r| r.pslr_db, 1.0),
            format!(
                "{:+.3}, {:+.3}",
                (a.position.0 - b.position.0) * metres.0,
                (a.position.1 - b.position.1) * metres.1
            ),
            (a.peak * b.peak.conj()).arg(),
            20.0 * (a.peak.norm() / b.peak.norm()).log10()
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_are_parsed() {
        let id = channel_id("B/HV").unwrap();
        assert_eq!((id.frequency, id.tx, id.rx), ('B', 'H', 'V'));
        assert!(
            ["A", "A/H", "A-HV", "A/HVV", ""]
                .iter()
                .all(|t| channel_id(t).is_none())
        );
        assert_eq!(range("3:10"), Some(3..10));
        assert_eq!(range("10:3"), None);
        assert_eq!(numbers::<2>("1,-2.5"), Some([1.0, -2.5]));
        assert_eq!(numbers::<2>("1,nan"), None);
        let g = geographic_grid([30.0, 131.0, 30.5, 131.2], (0.1, 0.1)).unwrap();
        assert_eq!((g.rows, g.columns), (6, 3));
        assert!(geographic_grid([30.0, 131.0, 29.0, 132.0], (0.1, 0.1)).is_none());
    }

    #[test]
    fn options_need_values_and_must_be_known() {
        let parse = |args| Arguments::new(args, &["--a", "--b"], &["--flag"]);
        let args = parse(&["--a", "1", "--flag"]).unwrap();
        assert_eq!(args.number("--a").unwrap(), Some(1.0));
        assert_eq!(args.get("--flag"), Some(""));
        assert!(args.required("--b").is_err());
        assert!(parse(&["--a"]).is_err());
        assert!(parse(&["--c", "1"]).is_err());
        assert!(parse(&["--a", "1", "--a", "2"]).is_err());
        let nan = parse(&["--a", "nan"]).unwrap();
        assert!(nan.number("--a").is_err());
    }
}
