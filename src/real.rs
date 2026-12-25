//! Commands for real data: `focus` an L0B product, and `compare` the result with an
//! RSLC product.

use std::{
    error::Error,
    io::Write as _,
    ops::Range,
    path::{Path, PathBuf},
    str::FromStr,
    sync::{Arc, mpsc},
    time::{Duration, Instant},
};

use nisar_bp::{
    analysis::{AxisResponse, ImageDifference},
    ancillary::{self, ExternalCalibration},
    antenna::{AntennaPattern, calibration_tone},
    bp_vulkan::{DEFAULT_WORKGROUP_SIZE, VulkanBackprojector, VulkanConfig},
    compare::{
        Agreement, Correlate, OffsetStatistics, PhaseTrend, PointResponse, TARGET_CHIP, View,
        point_response, point_targets,
    },
    dem::{Raster, Terrain},
    focus::{
        Backend, Balance, Centroid, EchoCache, FocusError, Focuser, GeographicGrid, Grid,
        NISAR_BORESIGHT, NISAR_LINE_FREQUENCY, Prepared, RangeFilter, Settings,
        aligned_band_b_delay,
    },
    geolocation::{Attitude, ConstantHeight, LookSide, locate_zero_doppler},
    geometry::{SPEED_OF_LIGHT, Timing},
    ionosphere::{Ionex, Ionosphere, Profile as Content, Share, TecFile},
    l0b::{Channel, ChannelId, L0bFile},
    orbit::{Orbit, WGS84},
    pointing::Geometry,
    product::{Description, Product, ProductWriter},
    profile::Profile,
    reflectors::{Reflector, Sighting, find, in_service, parse_reflectors},
    rfi::{Cleaning, ToneRank},
    rslc::{DopplerTable, RadarGrid, RslcFile},
    sim::RangeWindow,
    survey::{Options, survey_with_tide},
    utc::UtcTime,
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
  --orbit l0b|rslc|<xml>      source of the orbit, or an ephemeris file such as MOE
                              (default: rslc if given)
  --attitude l0b|rslc|<xml>   source of the attitude, or a radar pointing file such
                              as NRP; for --doppler attitude and --antenna-pattern
                              (default: rslc if given)
  --ext-cal <yaml>            external calibration file: range delay, and with
                              --antenna-pattern also the phase of the channel and the
                              radiometric scale, for an image in beta nought
  --antenna-pattern <h5>      antenna pattern file (ANTPAT) ...
  --int-cal <h5>              ... and internal calibration file (INT_CAL); the
                              elevation pattern is divided out
  --rfi on|off                remove interference (default: off)
  --caltone on|off            remove the calibration tone (default: as --rfi)
  --dem <tif>[,<tif>...]      terrain heights above sea level, latitude/longitude
                              GeoTIFF (default: 0 everywhere)
  --geoid <tif>               height of the geoid, added to them
  --height <m>                added to all heights (default: 0)
  --doppler attitude|rslc|<Hz>  middle of the processed beam (default: rslc if
                              given, else from the attitude in the L0B product)
  --azimuth-resolution <m>    sets the processed beam (default: 6, as RSLC)
  --azimuth-window rect|hamming|hann   (default: rect, as RSLC)
  --look <i>/<n>              only this one, from 1, of n equal parts of the beam, in
                              the order they see a target (default: 1/1)
  --range-window kaiser[:<beta>]|none|rect|hamming|hann
                              kaiser tapers the replica in time (default:
                              kaiser:1.6, as RSLC), the others the spectrum
  --equalise                  takes no value; divide the chirp spectrum out
  --range-delay <m>|none      correction of the range axis (default: from the RSLC)
  --band-b-alignment off|empirical
                              band B only: instead of the range delay of the
                              calibration file, one inferred from the telemetry and
                              fitted on one product. B was then 0 to 2 m from A in
                              four, and 5 m in one, instead of 0 to 18 m. The image no longer
                              lies on the RSLC; see docs/band-b.md (default: off)
  --troposphere on|off        delay of the dry atmosphere (default: on, as RSLC)
  --tec <json>                correct for the ionosphere with a TEC file of NISAR that
                              covers the pass (default: no correction, as RSLC) ...
  --ionex <file>              ... or with global maps, not compressed, and ...
  --tec-below <0..1>          ... the share of their content below the satellite
  --iono-azimuth on|off       also its shift along the track (default: on)
  --timing exact|stop-and-go  (default: exact)
  --balance resampled|gaps|intervals|none
                              for varying pulse intervals, and for ranges missed
                              while transmitting: estimate regular pulses without
                              gaps, as RSLC products do, or only weights
                              (default: resampled)
  --min-coverage <0..1>       set pixels seen for a smaller share of the beam to 0
                              (default: 0; the coverage is always written)
  --interpolation <taps>|<factor>x<taps>
                              between range samples: a sinc of so many taps, or
                              samples made finer by the factor and a short kernel
                              (default: 2x6; the reference is 32)
  --block <n>                 pixels per side of the blocks processed (default: 512)
  --memory <GiB>              for the compressed pulses that blocks share (default:
                              2); wide images are processed in strips that fit
  --resume                    takes no value; go on with an image that was not
                              finished, given the same options
  --profile                   takes no value; show where the time went
  --backend cpu|vulkan, --device <index|name>
  --workgroup <n>             pixels per work group on the device (default: 64;
                              see bench)

compare options (needs the feature hdf5):
  --image <name>              output of focus --radar-grid
  --with <name>               another output of focus, of the same pixels, to compare
                              with instead of an RSLC product; any grid
  --rslc <file>               the product whose grid it is on
  --targets <n>               point-like targets to measure (default: 6)

reflectors options (surveyed corner reflectors; needs the feature hdf5):
  --csv <file>                NISAR CORNER_REFLECTORS file; required
  --input <file>              L0B product: predict which reflectors it shows, focus a
                              patch around each, and measure these. Takes all options of
                              focus, except those for the grid, blocks and --resume, and
      --output <name>         writes <name>.csv and <name>.txt
      --search <m>            distance from the expected place (default: 30)
      --min-rcs <dB m2>       leave out weaker ones (default: 20)
      --breakdown             takes no value; also with each correction left out
      --tide on|off           predict with the tide of the solid Earth (default: off)
                              Without --input, measures them in an image:
  --image <name>              output of focus --radar-grid to look for them in ...
  --rslc <file>               ... or an RSLC product, with --channel (default: A/HH)
  --orbit rslc|<xml>          orbit to place them with (default: rslc)
  --search <m>                distance from the expected place (default: 30)

ionosphere options (delays during a pass; needs the feature hdf5):
  --input <file>              L0B product, for its time and frequencies
  --orbit l0b|<xml>           as for focus
  --tec, --ionex, --tec-below as for focus; both sources can be given, to compare";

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

/// More would take over 100 GB of disk space, probably by mistake.
const MOST_PIXELS: usize = 1 << 34;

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

/// The grid `<UTC>,<slant range>,<lines>,<samples>`, with the line interval of RSLC
/// products and the given spacing in range.
fn radar_box(text: &str, epoch: UtcTime, range_spacing: f64) -> Option<RadarGrid> {
    let parts: Vec<&str> = text.split(',').collect();
    let &[start, range, lines, samples] = &parts[..] else {
        return None;
    };
    let near_range: f64 = range.parse().ok()?;
    let (lines, samples): (usize, usize) = (lines.parse().ok()?, samples.parse().ok()?);
    let sound = near_range.is_finite() && near_range > 0.0 && lines > 0 && samples > 0;
    sound.then_some(RadarGrid {
        first_time: start.parse::<UtcTime>().ok()?.seconds_since(epoch),
        line_interval: 1.0 / NISAR_LINE_FREQUENCY,
        lines,
        near_range,
        range_spacing,
        samples,
    })
}

fn describe_radar_grid(description: &mut Description, g: &RadarGrid) {
    description.set(
        "grid",
        "radar, zero-Doppler time by slant range, as the RSLC",
    );
    description.set("first_time", format!("{:.9}", g.first_time));
    description.set("line_interval", g.line_interval);
    description.set("near_range", format!("{:.6}", g.near_range));
    description.set("range_spacing", g.range_spacing);
    description.set(
        "phase",
        "as in RSLC: -4 pi r / wavelength, r that of the grid",
    );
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
            "--radar-box",
            "--look",
            "--radar-grid",
            "--rslc",
            "--orbit",
            "--attitude",
            "--ext-cal",
            "--antenna-pattern",
            "--int-cal",
            "--rfi",
            "--caltone",
            "--dem",
            "--geoid",
            "--height",
            "--doppler",
            "--azimuth-resolution",
            "--azimuth-window",
            "--range-window",
            "--range-delay",
            "--band-b-alignment",
            "--troposphere",
            "--tec",
            "--ionex",
            "--tec-below",
            "--iono-azimuth",
            "--timing",
            "--balance",
            "--min-coverage",
            "--interpolation",
            "--block",
            "--memory",
            "--backend",
            "--device",
            "--workgroup",
        ],
        &["--equalise", "--resume", "--profile"],
    )?;
    focus_grid(&args)
}

/// A channel of an L0B product and how to focus it, as the options of `focus` say.
struct Setup<'a> {
    id: ChannelId,
    channel: Channel,
    side: LookSide,
    orbit: Orbit,
    terrain: Terrain,
    settings: Settings,
    rslc: Option<RslcFile>,
    orbit_source: &'a str,
    attitude_source: &'a str,
    doppler_source: &'a str,
}

/// Follows the options that do not concern the grid, the blocks or the backend.
fn setup<'a>(args: &Arguments<'a>) -> Result<Setup<'a>> {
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
        (path, _) => ancillary::read(path.as_ref(), |xml| ancillary::parse_orbit(xml, epoch))?,
    };
    let attitude_source =
        args.get("--attitude")
            .unwrap_or(if rslc.is_some() { "rslc" } else { "l0b" });
    let read_attitude = || -> Result<Attitude> {
        Ok(match (attitude_source, &rslc) {
            ("l0b", _) => file.attitude(epoch)?,
            ("rslc", Some(rslc)) => rslc.attitude(epoch)?,
            ("rslc", None) => return Err(needs_rslc("--attitude rslc").into()),
            (path, _) => {
                ancillary::read(path.as_ref(), |xml| ancillary::parse_attitude(xml, epoch))?
            }
        })
    };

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
    // Extent of the tables of Doppler frequency and elevation.
    let times = channel.times();
    let (Some(&first), Some(&last)) = (times.first(), times.last()) else {
        return Err("the product has no pulses".into());
    };
    let times = (first, last);
    let ranges = (
        channel.slant_range(0) - 1e3,
        channel.slant_range(channel.n_samples() - 1) + 1e3,
    );
    let geometry = |attitude| Geometry {
        orbit: &orbit,
        attitude,
        side,
        ground: &terrain,
        wavelength: SPEED_OF_LIGHT / channel.centre_frequency(),
    };

    let doppler_source =
        args.get("--doppler")
            .unwrap_or(if rslc.is_some() { "rslc" } else { "attitude" });
    let needed = doppler_source == "attitude" || args.get("--antenna-pattern").is_some();
    let attitude = needed.then(read_attitude).transpose()?;
    let doppler = match (doppler_source, &rslc) {
        ("rslc", Some(rslc)) => rslc.doppler(id.frequency, epoch)?,
        ("rslc", None) => return Err(needs_rslc("--doppler rslc").into()),
        ("attitude", _) => geometry(attitude.as_ref().expect("is needed")).doppler_centroid(
            times,
            ranges,
            NISAR_BORESIGHT,
        )?,
        _ => {
            let hertz = args.number("--doppler")?.expect("is given");
            let axes = (vec![times.0, times.1], vec![ranges.0, ranges.1]);
            DopplerTable::new(axes.0, axes.1, vec![hertz; 4]).ok_or("too few pulses")?
        }
    };

    let mut settings = Settings::nisar(Centroid::Table(doppler.clone()));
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
    if let Some(text) = args.get("--look") {
        let parts = text.split_once('/');
        let parts = parts.and_then(|(i, n)| Some((i.parse().ok()?, n.parse().ok()?)));
        let (look, looks): (usize, usize) = parts.ok_or_else(|| invalid("--look", text))?;
        if !(1..=looks).contains(&look) || looks > 16 {
            return Err(invalid("--look", text));
        }
        settings.look = (look - 1, looks);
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
    let calibration = match args.get("--ext-cal") {
        None => None,
        Some(path) => Some(ancillary::read(path.as_ref(), |yaml| {
            let file = ExternalCalibration::parse(yaml)?;
            file.check_validity(epoch.plus(times.0))?;
            file.channel(channel.bandwidth(), &polarisation)
        })?),
    };
    settings.range_delay = match (args.get("--range-delay"), &rslc) {
        (None, _) if calibration.is_some() => calibration.map(|c| c.range_delay),
        (None, Some(rslc)) => Some(rslc.range_delay(id.frequency, &polarisation)?),
        (None | Some("none"), _) => None,
        _ => args.number("--range-delay")?,
    };
    match args.get("--band-b-alignment") {
        None | Some("off") => {}
        Some("empirical") if args.get("--range-delay").is_some() => {
            return Err("--band-b-alignment and --range-delay exclude each other".into());
        }
        Some("empirical") => settings.range_delay = Some(aligned_band_b_delay(&channel)?),
        Some(other) => return Err(invalid("--band-b-alignment", other)),
    }
    let switch = |name: &str, default: bool| match args.get(name) {
        None => Ok(default),
        Some("on") => Ok(true),
        Some("off") => Ok(false),
        Some(other) => Err(invalid(name, other)),
    };
    settings.troposphere = switch("--troposphere", true)?;
    settings.ionosphere = match profiles(args, epoch, times, (&orbit, side))? {
        (Some(_), Some(_)) => return Err("--tec and --ionex exclude each other".into()),
        (Some(profile), None) | (None, Some(profile)) => {
            let azimuth = switch("--iono-azimuth", true)?;
            Some(Arc::new(Ionosphere { profile, azimuth }))
        }
        (None, None) if args.get("--iono-azimuth").is_some() => {
            return Err("--iono-azimuth needs --tec or --ionex".into());
        }
        (None, None) => None,
    };
    settings.timing = match args.get("--timing") {
        None | Some("exact") => Timing::LightTime,
        Some("stop-and-go") => Timing::StopAndGo,
        Some(other) => return Err(invalid("--timing", other)),
    };
    settings.balance = match args.get("--balance") {
        None | Some("resampled") => Balance::Resampled,
        Some("gaps") => Balance::Gaps,
        Some("intervals") => Balance::Intervals,
        Some("none") => Balance::None,
        Some(other) => return Err(invalid("--balance", other)),
    };
    if let Some(text) = args.get("--interpolation") {
        settings.interpolation = text
            .parse()
            .map_err(|e| format!("invalid value for --interpolation: {e}"))?;
    }
    let rfi = switch("--rfi", false)?;
    let tone = switch("--caltone", rfi)?;
    if rfi || tone {
        settings.cleaning = Some(Cleaning {
            tone: tone.then(|| calibration_tone(&file, id)).transpose()?,
            interference: rfi.then(ToneRank::default),
            doppler: doppler.clone(),
        });
    }
    settings.pattern = match (args.get("--antenna-pattern"), args.get("--int-cal")) {
        (None, None) => None,
        (Some(antenna), Some(instrument)) => {
            let elevation = geometry(attitude.as_ref().expect("is needed"))
                .elevation(times, ranges, &doppler)?;
            let (antenna, instrument) = (antenna.as_ref(), instrument.as_ref());
            let pattern = AntennaPattern::open(&file, id, antenna, instrument, elevation)?;
            Some(Arc::new(pattern))
        }
        _ => return Err("--antenna-pattern and --int-cal need each other".into()),
    };
    if settings.pattern.is_some() {
        settings.calibration = calibration;
    }
    Ok(Setup {
        id,
        channel,
        side,
        orbit,
        terrain,
        settings,
        rslc,
        orbit_source,
        attitude_source,
        doppler_source,
    })
}

/// The ionosphere during a pass, `times` after `epoch`, by `--tec` and by `--ionex`.
fn profiles(
    args: &Arguments,
    epoch: UtcTime,
    times: (f64, f64),
    (orbit, side): (&Orbit, LookSide),
) -> Result<(Option<Content>, Option<Content>)> {
    let name = |path: &str| Path::new(path).file_name().map(|n| n.display().to_string());
    let named = |path: &str, mut profile: Content| {
        profile.source += &format!(" ({})", name(path).unwrap_or_default());
        profile
    };
    let official = args.get("--tec").map(|path| {
        let profile = ancillary::read(path.as_ref(), |json| {
            TecFile::parse(json)?.profile(epoch, times, orbit, side)
        });
        profile.map(|p| named(path, p))
    });
    let below = args.number("--tec-below")?;
    let maps = match (args.get("--ionex"), below) {
        (None, None) => None,
        (None, Some(_)) => return Err("--tec-below needs --ionex".into()),
        (Some(_), None) => {
            return Err(
                "--ionex needs --tec-below, as maps include what is above the \
                        satellite; see docs/ionosphere.md"
                    .into(),
            );
        }
        (Some(path), Some(below)) => {
            let share =
                Share::new(below).ok_or_else(|| invalid("--tec-below", &below.to_string()))?;
            let profile = ancillary::read(path.as_ref(), |text| {
                let maps = Ionex::parse(text)?;
                if let Some(note) = &maps.offset_note {
                    println!("note: {path} says \"{note}\"; it is NOT removed");
                }
                maps.profile(epoch, times, orbit, side, share)
            })?;
            Some(named(path, profile))
        }
    };
    Ok((official.transpose()?, maps))
}

/// Prints the delays in the ionosphere during the pass of an L0B product.
pub fn ionosphere(args: &[&str]) -> Result<()> {
    let known = ["--input", "--orbit", "--tec", "--ionex", "--tec-below"];
    let args = Arguments::new(args, &known, &[])?;
    let file = L0bFile::open(Path::new(args.required("--input")?))?;
    let side = file.look_side()?;
    let mut channels: Vec<Channel> = Vec::new();
    for id in file.channels()? {
        if !channels.iter().any(|c| c.id().frequency == id.frequency) {
            channels.push(file.channel(id)?);
        }
    }
    let channel = channels.first().ok_or("no channels")?;
    let epoch = channel.epoch();
    let (Some(&first), Some(&last)) = (channel.times().first(), channel.times().last()) else {
        return Err("the product has no pulses".into());
    };
    let orbit = match args.get("--orbit").unwrap_or("l0b") {
        "l0b" => file.orbit(epoch)?,
        path => ancillary::read(path.as_ref(), |xml| ancillary::parse_orbit(xml, epoch))?,
    };
    let (official, maps) = profiles(&args, epoch, (first, last), (&orbit, side))?;
    if official.is_none() && maps.is_none() {
        return Err("--tec or --ionex is required".into());
    }
    let end = channel.n_samples() - 1;
    let ranges = [0, end / 2, end].map(|i| channel.slant_range(i));
    println!(
        "from {} to {}\nat slant ranges of {:.1}, {:.1} and {:.1} km: vertical content below the \
         satellite, TECU,\nand for each band the delay, m one way, and the shift along the track, \
         m on the ground",
        epoch.plus(first),
        epoch.plus(last),
        ranges[0] / 1e3,
        ranges[1] / 1e3,
        ranges[2] / 1e3
    );
    for profile in [&official, &maps].into_iter().flatten() {
        println!("\n{}", profile.source);
        print!("  {:>27} {:>20}", "time", "TECU");
        for c in &channels {
            let title = format!(
                "{} at {:.1} MHz",
                c.id().frequency,
                c.centre_frequency() * 1e-6
            );
            print!(" {title:>20} {:>20}", "along");
        }
        println!();
        let steps = ((last - first) / 10.0).ceil().max(1.0) as usize;
        for i in 0..=steps {
            let time = first + (last - first) * i as f64 / steps as f64;
            let state = orbit.state(time)?;
            let speed = state.velocity.norm();
            let three = |f: &dyn Fn(f64) -> Result<f64>| -> Result<String> {
                let values: Vec<f64> = ranges.iter().map(|&r| f(r)).collect::<Result<_>>()?;
                Ok(values.iter().map(|v| format!(" {v:>6.3}")).collect())
            };
            print!(
                "  {:>27}{}",
                epoch.plus(time).to_string(),
                three(&|range| Ok(profile.vertical(time, range)))?
            );
            for c in &channels {
                let frequency = c.centre_frequency();
                let ground = |range| -> Result<_> {
                    let x = locate_zero_doppler(&orbit, time, range, side, &ConstantHeight(0.0))?;
                    x.ok_or_else(|| "a range does not reach the ground".into())
                };
                let delay = three(&|range| {
                    Ok(profile.delay(time, state.position, ground(range)?, frequency))
                })?;
                let shift = three(&|range| {
                    let on_ground = speed * ground(range)?.norm() / state.position.norm();
                    Ok(profile.azimuth_shift(time, range, speed, frequency) * on_ground)
                })?;
                print!("{delay}{shift}");
            }
            println!();
        }
    }
    Ok(())
}

fn focus_grid(args: &Arguments) -> Result<()> {
    let output = PathBuf::from(args.required("--output")?);
    let input = Path::new(args.required("--input")?);
    let least = args.number("--min-coverage")?.unwrap_or(0.0);
    let block: usize = args.parse("--block")?.unwrap_or(512);
    if block == 0 {
        return Err(invalid("--block", "0"));
    }
    let memory = args.number("--memory")?.unwrap_or(2.0);
    if !(0.0..=1024.0).contains(&memory) {
        return Err(invalid("--memory", &memory.to_string()));
    }
    let memory = (memory * f64::from(1 << 30)) as usize;

    let Setup {
        id,
        channel,
        side,
        orbit,
        terrain,
        settings,
        rslc,
        orbit_source,
        attitude_source,
        doppler_source,
    } = setup(args)?;
    let epoch = channel.epoch();
    let needs_rslc = |what: &str| format!("{what} needs --rslc");
    let (rfi, tone) = (settings.cleaning.as_ref()).map_or((false, false), |c| {
        (c.interference.is_some(), c.tone.is_some())
    });

    let mut description = Description::default();
    // The deramping of the RSLC, as wavelength, for radar grids.
    let mut deramp = None;
    let grids = ["--box", "--radar-grid", "--radar-box"];
    let grid = match grids.map(|name| args.get(name)) {
        [Some(limits), None, None] => {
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
        [None, Some(text), None] => {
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
            description.set("first_line", lines.start);
            description.set("first_sample", samples.start);
            describe_radar_grid(&mut description, &g);
            deramp = Some((g, SPEED_OF_LIGHT / image));
            Grid::Radar(g)
        }
        [None, None, Some(text)] => {
            let g = radar_box(text, epoch, SPEED_OF_LIGHT / (2.0 * channel.sample_rate()))
                .ok_or_else(|| invalid("--radar-box", text))?;
            describe_radar_grid(&mut description, &g);
            deramp = Some((g, SPEED_OF_LIGHT / channel.centre_frequency()));
            Grid::Radar(g)
        }
        _ => return Err("one of --box, --radar-grid and --radar-box is required".into()),
    };
    let (rows, columns) = grid.shape();
    if rows.checked_mul(columns).is_none_or(|n| n > MOST_PIXELS) {
        return Err(format!("{rows} x {columns} pixels are more than {MOST_PIXELS}").into());
    }

    let backend = backend(args)?;

    let name = |p: &Path| p.file_name().map(|n| n.to_string_lossy().into_owned());
    description.set("input", name(input).unwrap_or_default());
    description.set("channel", id);
    description.set("epoch", epoch);
    description.set("look_side", format!("{side:?}"));
    description.set("wavelength", SPEED_OF_LIGHT / channel.centre_frequency());
    description.set("orbit", orbit_source);
    description.set("doppler", doppler_source);
    description.set("azimuth_resolution", settings.azimuth_resolution);
    let (look, looks) = settings.look;
    description.set("look", format!("{}/{looks}", look + 1));
    description.set("azimuth_window", format!("{:?}", settings.azimuth_window));
    description.set("range_filter", format!("{:?}", settings.range_filter));
    let delay = settings.range_delay;
    description.set(
        "range_delay",
        delay.map_or("none".into(), |d| d.to_string()),
    );
    if args.get("--band-b-alignment") == Some("empirical") {
        description.set("band_b_alignment", "empirical, see docs/band-b.md");
    }
    description.set("attitude", attitude_source);
    for option in ["--ext-cal", "--antenna-pattern", "--int-cal"] {
        description.set(&option[2..], args.get(option).unwrap_or("none"));
    }
    description.set("interference_removed", rfi);
    description.set("calibration_tone_removed", tone);
    description.set(
        "amplitude",
        match settings.calibration {
            Some(_) => "square root of beta nought",
            None => "of the raw data",
        },
    );
    description.set("troposphere", settings.troposphere);
    // Not mentioned otherwise, so that descriptions stay as they were.
    if let Some(ionosphere) = &settings.ionosphere {
        description.set("ionosphere", &ionosphere.profile.source);
        description.set("ionosphere_azimuth", ionosphere.azimuth);
    }
    description.set("timing", format!("{:?}", settings.timing));
    description.set("balance", format!("{:?}", settings.balance));
    description.set("interpolation", settings.interpolation);
    description.set("min_coverage", least);
    let heights = [args.get("--dem"), args.get("--geoid")];
    let heights: Vec<&str> = heights.into_iter().flatten().collect();
    description.set(
        "heights",
        format!("{} + {} m", heights.join(" + "), terrain.offset),
    );
    if delay.is_none() {
        println!(
            "note: without --rslc, --ext-cal or --range-delay, ranges contain the electronic delay"
        );
    }

    let focuser = Focuser::new(&channel, &orbit, settings)?;
    let recorded = focuser.recorded();
    println!(
        "{rows} x {columns} pixels; echoes from {} to {}",
        epoch.plus(recorded.0),
        epoch.plus(recorded.1)
    );
    // Everything that determines the image; with that alone it can be resumed. The
    // beam depends on the blocks, and the backends differ in rounding.
    let mut task = description.clone();
    task.set("block", block);
    task.set("backend", args.get("--backend").unwrap_or("cpu"));
    let limits = args.get("--box").or(args.get("--radar-box"));
    task.set("limits", limits.unwrap_or_default());
    let mut writer = ProductWriter::new(
        &output,
        (rows, columns),
        &task,
        args.get("--resume").is_some(),
    )?;

    // Strip by strip, and in each row by row, so that blocks share their pulses.
    let strips = focuser.strips(&grid, block, side, &terrain, memory)?;
    let blocks_across = columns.div_ceil(block);
    let mut jobs: Vec<Vec<Job>> = Vec::new();
    let mut remaining = 0;
    for strip in &strips {
        let rows_and_columns = (0..rows)
            .step_by(block)
            .flat_map(|r| strip.columns.clone().step_by(block).map(move |c| (r, c)));
        let jobs_of_strip: Vec<Job> = rows_and_columns
            .map(|(row, column)| Job {
                index: row / block * blocks_across + column / block,
                rows: row..(row + block).min(rows),
                columns: column..(column + block).min(columns),
            })
            .filter(|job| !writer.done().contains_key(&job.index))
            .collect();
        remaining += jobs_of_strip.iter().map(Job::pixels).sum::<usize>();
        jobs.push(jobs_of_strip);
    }
    let n_jobs: usize = jobs.iter().map(Vec::len).sum();
    println!(
        "{n_jobs} blocks in {} strips{}",
        strips.len(),
        match writer.done().len() {
            0 => String::new(),
            n => format!("; {n} blocks were finished before"),
        }
    );

    let clock = Instant::now();
    let mut profile = Profile::default();
    let mut pixel_pulses = 0;
    let (mut finished, total) = (0, remaining);
    // One thread prepares the next block, or waits with it, while this one works.
    std::thread::scope(|scope| {
        let (send, receive) = mpsc::sync_channel(1);
        let (focuser, strips, jobs) = (&focuser, &strips, &jobs);
        let (grid, orbit, terrain) = (&grid, &orbit, &terrain);
        scope.spawn(move || {
            for (strip, jobs) in strips.iter().zip(jobs) {
                let mut cache = EchoCache::new(strip.window.clone());
                for job in jobs {
                    let prepared = prepare(focuser, &mut cache, job, (grid, orbit, side, terrain));
                    let failed = prepared.is_err();
                    if send.send((job, prepared)).is_err() || failed {
                        return;
                    }
                }
            }
        });
        for i in 0..n_jobs {
            let next = profile.time("wait for block", || receive.recv());
            let (job, prepared) = next.map_err(|_| "the preparing thread has ended")?;
            let (prepared, locating) = prepared?;
            profile.add("pixels", locating);
            let result = focuser.project(&backend, prepared)?;
            profile.merge(&result.profile);
            pixel_pulses += result.pixel_pulses;

            let start = Instant::now();
            let ramp: Option<Vec<Complex64>> = deramp.map(|(g, wavelength)| {
                let per_metre = -4.0 * std::f64::consts::PI / wavelength;
                let phase = |x| Complex64::cis(per_metre * g.range(x));
                job.columns.clone().map(phase).collect()
            });
            let width = job.columns.len();
            let mut image = vec![Complex32::ZERO; result.image.len()];
            for (k, (v, &c)) in result.image.iter().zip(&result.coverage).enumerate() {
                if f64::from(c) >= least {
                    let v = v * ramp.as_ref().map_or(Complex64::ONE, |r| r[k % width]);
                    image[k] = Complex32::new(v.re as f32, v.im as f32);
                }
            }
            let note = Note::of(job, &result.coverage, result.doppler);
            let place = (job.rows.clone(), job.columns.clone());
            writer.write(job.index, place, &image, &result.coverage, note.to_string())?;
            profile.add("write", start.elapsed());

            finished += job.pixels();
            let elapsed = clock.elapsed();
            let left = elapsed.mul_f64((total - finished) as f64 / finished as f64);
            println!(
                "block {}/{n_jobs}: rows {:?}, columns {:?}, pulses {:?} ({} with echoes), samples \
                 {:?}, Doppler {:.1} Hz; {} elapsed, {} left",
                i + 1,
                job.rows,
                job.columns,
                result.pulses,
                result.used_pulses,
                result.samples,
                result.doppler,
                minutes(elapsed),
                minutes(left),
            );
            let _ = std::io::stdout().flush();
        }
        Ok::<_, Box<dyn Error>>(())
    })?;
    let seconds = clock.elapsed().as_secs_f64();
    println!(
        "{seconds:.1} s for {total} pixels and {:.3e} pixels x pulses: {:.3e} per second, all steps \
         included",
        pixel_pulses as f64,
        pixel_pulses as f64 / seconds
    );
    if args.get("--profile").is_some() {
        println!("time per stage; most overlap with the back-projection:\n{profile}");
    }

    // Of all blocks, those of earlier runs included.
    let notes: Vec<Note> = writer
        .done()
        .values()
        .map(|note| note.parse())
        .collect::<Result<_>>()?;
    let all = notes.into_iter().reduce(Note::join).ok_or("no blocks")?;
    description.set(
        "doppler_centroid",
        format!("{:.2} to {:.2} Hz", all.doppler.0, all.doppler.1),
    );
    // The part that is fully focused.
    let share = all.full as f64 / (rows * columns) as f64;
    let mut summary = format!("{:.1} % of the pixels", 100.0 * share);
    if all.full > 0 {
        summary += &format!(
            ", within rows {:?} and columns {:?}",
            all.full_rows, all.full_columns
        );
    }
    println!("fully focused: {summary}");
    description.set("fully_focused", summary);

    let (looks, flip) = quicklook_shape(&grid);
    writer.finish(&description, looks, flip)?;
    println!("wrote {}.*", output.display());
    Ok(())
}

/// The back-projector the options ask for.
fn backend(args: &Arguments) -> Result<Backend> {
    Ok(match args.get("--backend") {
        None | Some("cpu") => {
            for name in ["--device", "--workgroup"] {
                if args.get(name).is_some() {
                    return Err(format!("{name} needs --backend vulkan").into());
                }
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
            let workgroup_size = args.parse("--workgroup")?.unwrap_or(DEFAULT_WORKGROUP_SIZE);
            let vulkan = VulkanBackprojector::new(VulkanConfig {
                device,
                workgroup_size,
                ..VulkanConfig::default()
            })?;
            println!("device: {}", vulkan.device_info());
            Backend::Vulkan(Box::new(vulkan))
        }
        Some(other) => return Err(invalid("--backend", other)),
    })
}

/// A block of pixels.
struct Job {
    index: usize,
    rows: Range<usize>,
    columns: Range<usize>,
}

impl Job {
    fn pixels(&self) -> usize {
        self.rows.len() * self.columns.len()
    }
}

/// Also returns the time it took to find the pixels on the ground.
fn prepare(
    focuser: &Focuser,
    cache: &mut EchoCache,
    job: &Job,
    (grid, orbit, side, terrain): (&Grid, &Orbit, LookSide, &Terrain),
) -> std::result::Result<(Prepared, Duration), FocusError> {
    let start = Instant::now();
    let part = (job.rows.clone(), job.columns.clone());
    let pixels = grid.pixels(part, orbit, side, terrain)?;
    let locating = start.elapsed();
    Ok((focuser.prepare(cache, pixels)?, locating))
}

/// What the summary needs to know of a block, as kept in the progress file.
#[derive(Debug, Clone, PartialEq)]
struct Note {
    doppler: (f64, f64),
    /// Fully focused pixels, and the rows and columns that contain them.
    full: usize,
    full_rows: Range<usize>,
    full_columns: Range<usize>,
}

impl Note {
    fn of(job: &Job, coverage: &[f32], doppler: f64) -> Self {
        let width = job.columns.len();
        let mut note = Self {
            doppler: (doppler, doppler),
            full: 0,
            full_rows: NOTHING,
            full_columns: NOTHING,
        };
        for (k, _) in coverage.iter().enumerate().filter(|&(_, &c)| c >= 1.0) {
            let (row, column) = (job.rows.start + k / width, job.columns.start + k % width);
            note.full += 1;
            note.full_rows = hull(&note.full_rows, &(row..row + 1));
            note.full_columns = hull(&note.full_columns, &(column..column + 1));
        }
        note
    }

    fn join(self, other: Self) -> Self {
        let (a, b) = (self.doppler, other.doppler);
        Self {
            doppler: (a.0.min(b.0), a.1.max(b.1)),
            full: self.full + other.full,
            full_rows: hull(&self.full_rows, &other.full_rows),
            full_columns: hull(&self.full_columns, &other.full_columns),
        }
    }
}

/// No rows or columns, for [`hull`].
const NOTHING: Range<usize> = Range {
    start: usize::MAX,
    end: 0,
};

/// The smallest range that contains both.
fn hull(a: &Range<usize>, b: &Range<usize>) -> Range<usize> {
    a.start.min(b.start)..a.end.max(b.end)
}

impl std::fmt::Display for Note {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (rows, columns) = (&self.full_rows, &self.full_columns);
        write!(
            f,
            "{} {} {} {} {} {} {}",
            self.doppler.0,
            self.doppler.1,
            self.full,
            rows.start,
            rows.end,
            columns.start,
            columns.end
        )
    }
}

impl FromStr for Note {
    type Err = Box<dyn Error>;

    fn from_str(text: &str) -> Result<Self> {
        let fields: Vec<&str> = text.split(' ').collect();
        let &[low, high, full, r0, r1, c0, c1] = &fields[..] else {
            return Err(format!("damaged progress file: {text:?}").into());
        };
        Ok(Self {
            doppler: (low.parse()?, high.parse()?),
            full: full.parse()?,
            full_rows: r0.parse()?..r1.parse()?,
            full_columns: c0.parse()?..c1.parse()?,
        })
    }
}

/// `1:02:03`, or `2:03`.
fn minutes(time: Duration) -> String {
    let s = time.as_secs_f64().round() as u64;
    match s / 3600 {
        0 => format!("{}:{:02}", s / 60, s % 60),
        h => format!("{h}:{:02}:{:02}", s / 60 % 60, s % 60),
    }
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
    let known = ["--image", "--with", "--rslc", "--targets"];
    let args = Arguments::new(args, &known, &[])?;
    let product = Product::read(Path::new(args.required("--image")?))?;
    if let Some(other) = args.get("--with") {
        if args.get("--rslc").is_some() {
            return Err("compare takes --with or --rslc, not both".into());
        }
        return compare_images(&product, &Product::read(Path::new(other))?);
    }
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

/// Difference of two images of the same pixels.
fn compare_images(image: &Product, reference: &Product) -> Result<()> {
    for key in [
        "rows",
        "columns",
        "grid",
        "first_line",
        "first_sample",
        "first_latitude",
        "first_longitude",
        "first_time",
        "near_range",
    ] {
        let (a, b) = (image.description.get(key), reference.description.get(key));
        if a != b {
            return Err(format!("the images differ in {key}: {a:?} and {b:?}").into());
        }
    }
    let differing = [
        "channel",
        "look",
        "interpolation",
        "backend",
        "block",
        "balance",
        "orbit",
        "attitude",
        "doppler",
        "range_delay",
        "ionosphere",
        "ionosphere_azimuth",
        "ext-cal",
        "antenna-pattern",
        "int-cal",
        "interference_removed",
        "calibration_tone_removed",
        "amplitude",
    ];
    for key in differing {
        let (a, b) = (image.description.get(key), reference.description.get(key));
        if a != b {
            println!("{key}: {} / {}", a.unwrap_or("?"), b.unwrap_or("?"));
        }
    }
    let view = |p| View::new(p, image.columns);
    let (rows, columns) = (0..image.rows, 0..image.columns);
    println!(
        "{}",
        Agreement::of(view(&image.image), view(&reference.image), rows, columns)
    );
    let wide = |p: &Product| -> Vec<Complex64> {
        let wide = |v: &Complex32| Complex64::new(v.re.into(), v.im.into());
        p.image.iter().map(wide).collect()
    };
    let (a, b) = (wide(image), wide(reference));
    println!("{}", ImageDifference::new(&a, &b));
    let peak = b.iter().map(|v| v.norm()).fold(0.0, f64::max);
    println!("pixels brighter than, relative to the peak: phase difference, magnitude difference");
    for level in [-20.0, -30.0, -40.0, -50.0] {
        let bright = 10f64.powf(level / 20.0) * peak;
        let pairs = a.iter().zip(&b).filter(|(_, b)| b.norm() > bright);
        let (mut n, mut phase, mut magnitude, mut squares) = (0, 0.0f64, 0.0f64, 0.0);
        for (a, b) in pairs {
            let ratio = a / b;
            n += 1;
            phase = phase.max(ratio.arg().abs());
            magnitude = magnitude.max((ratio.norm() - 1.0).abs());
            squares += (ratio - 1.0).norm_sqr();
        }
        println!(
            "  {level:>5} dB: at most {phase:.1e} rad, {magnitude:.1e}; rms {:.1e} ({n} pixels)",
            (squares / f64::from(n)).sqrt()
        );
    }
    let coverage = image.coverage.iter().zip(&reference.coverage);
    let differ = coverage.filter(|(a, b)| a != b).count();
    println!("coverage differs at {differ} pixels");
    Ok(())
}

/// What the pixels of a radar image are, and the image.
struct RadarImage {
    grid: RadarGrid,
    epoch: UtcTime,
    side: LookSide,
    source: RadarSource,
}

enum RadarSource {
    /// With the Doppler centroid, Hz.
    Focused(Box<Product>, f64),
    Rslc(Box<RslcFile>, ChannelId),
}

impl RadarImage {
    fn focused(name: &str) -> Result<Self> {
        let product = Product::read(Path::new(name))?;
        let d = &product.description;
        let text = |key: &str| {
            d.get(key)
                .ok_or_else(|| format!("no {key} in the description of {name}"))
        };
        let doppler = text("doppler_centroid")?.split(' ').next();
        let doppler = doppler.and_then(|v| v.parse().ok());
        Ok(Self {
            grid: RadarGrid {
                first_time: d.parse("first_time")?,
                line_interval: d.parse("line_interval")?,
                lines: product.rows,
                near_range: d.parse("near_range")?,
                range_spacing: d.parse("range_spacing")?,
                samples: product.columns,
            },
            epoch: text("epoch")?.parse()?,
            side: match text("look_side")? {
                "Left" => LookSide::Left,
                "Right" => LookSide::Right,
                other => return Err(invalid("look_side", other)),
            },
            source: RadarSource::Focused(
                Box::new(product),
                doppler.ok_or("no number in doppler_centroid")?,
            ),
        })
    }

    fn rslc(file: RslcFile, id: ChannelId) -> Result<Self> {
        // Any epoch will do; this one makes the numbers small.
        let epoch = file.epoch()?;
        Ok(Self {
            grid: file.grid(id.frequency, epoch)?,
            epoch,
            side: file.look_side()?,
            source: RadarSource::Rslc(Box::new(file), id),
        })
    }

    /// Looks for a target at `place`, in lines and samples, in the image.
    fn find(&self, place: (f64, f64), reach: (usize, usize)) -> Result<Option<Sighting>> {
        let part = |v: f64, reach: usize, len: usize| {
            let (middle, half) = (v.round() as usize, TARGET_CHIP / 2 + reach);
            middle.saturating_sub(half)..(middle + half + 1).min(len)
        };
        let lines = part(place.0, reach.0, self.grid.lines);
        let samples = part(place.1, reach.1, self.grid.samples);
        let expected = (place.0 - lines.start as f64, place.1 - samples.start as f64);
        let columns = samples.len();
        let (data, doppler) = match &self.source {
            RadarSource::Focused(product, doppler) => {
                let row = |l: usize| &product.image[l * product.columns..][samples.clone()];
                (lines.flat_map(row).copied().collect(), *doppler)
            }
            RadarSource::Rslc(file, id) => {
                let polarisation = format!("{}{}", id.tx, id.rx);
                let (time, range) = (
                    self.grid.time(place.0 as usize),
                    self.grid.range(place.1 as usize),
                );
                let doppler = file.doppler(id.frequency, self.epoch)?.value(time, range);
                let data = file.read(id.frequency, &polarisation, lines, samples)?;
                (data, doppler)
            }
        };
        let centre = doppler * self.grid.line_interval;
        Ok(find(View::new(&data, columns), expected, reach, centre))
    }
}

/// Predicts and measures surveyed reflectors in an L0B product.
pub fn reflectors_in_echoes(args: &[&str]) -> Result<()> {
    let known = [
        "--csv",
        "--input",
        "--output",
        "--search",
        "--min-rcs",
        "--channel",
        "--rslc",
        "--orbit",
        "--attitude",
        "--ext-cal",
        "--antenna-pattern",
        "--int-cal",
        "--rfi",
        "--caltone",
        "--dem",
        "--geoid",
        "--height",
        "--doppler",
        "--azimuth-resolution",
        "--azimuth-window",
        "--look",
        "--range-window",
        "--range-delay",
        "--band-b-alignment",
        "--troposphere",
        "--tec",
        "--ionex",
        "--tec-below",
        "--iono-azimuth",
        "--tide",
        "--timing",
        "--balance",
        "--interpolation",
        "--backend",
        "--device",
        "--workgroup",
    ];
    let args = Arguments::new(args, &known, &["--equalise", "--breakdown"])?;
    let search = args.number("--search")?.unwrap_or(30.0);
    if !(0.0..=1000.0).contains(&search) {
        return Err(invalid("--search", &search.to_string()));
    }
    let least = 10f64.powf(0.1 * args.number("--min-rcs")?.unwrap_or(20.0));
    let csv = args.required("--csv")?;
    let (surveys, left_out) = ancillary::read(csv.as_ref(), parse_reflectors)?;
    let output = args.get("--output");
    let backend = backend(&args)?;
    let Setup {
        channel,
        side,
        orbit,
        settings,
        ..
    } = setup(&args)?;
    let mut report = String::new();
    let mut tell = |line: &str| {
        println!("{line}");
        report.push_str(line);
        report.push('\n');
    };
    for line in left_out {
        tell(&format!("left out, as the position is impossible: {line}"));
    }
    let options = Options {
        search,
        least,
        breakdown: args.get("--breakdown").is_some(),
    };
    let tide = match args.get("--tide") {
        None | Some("off") => false,
        Some("on") => true,
        Some(other) => return Err(invalid("--tide", other)),
    };
    let channel = (&channel, side);
    let outcome = survey_with_tide(
        channel, &orbit, &settings, &backend, &surveys, options, tide, &mut tell,
    )?;
    if let Some(name) = output {
        std::fs::write(format!("{name}.csv"), outcome.csv)?;
        std::fs::write(format!("{name}.txt"), report)?;
        println!("wrote {name}.csv and .txt");
    }
    Ok(())
}

/// Position errors and responses of surveyed reflectors.
pub fn reflectors(args: &[&str]) -> Result<()> {
    let known = [
        "--csv",
        "--image",
        "--rslc",
        "--channel",
        "--orbit",
        "--search",
    ];
    let args = Arguments::new(args, &known, &[])?;
    let csv = args.required("--csv")?.as_ref();
    let (surveys, left_out) = ancillary::read(csv, parse_reflectors)?;
    for line in left_out {
        println!("left out, as the position is impossible: {line}");
    }
    let id = args.get("--channel").unwrap_or("A/HH");
    let id = channel_id(id).ok_or_else(|| invalid("--channel", id))?;
    let rslc = args.get("--rslc").map(|p| RslcFile::open(p.as_ref()));
    let rslc = rslc.transpose()?;
    let image = match args.get("--image") {
        Some(name) => RadarImage::focused(name)?,
        None => {
            let file = rslc.clone().ok_or("--image or --rslc is required")?;
            RadarImage::rslc(file, id)?
        }
    };
    let epoch = image.epoch;
    let orbit = match (args.get("--orbit").unwrap_or("rslc"), &rslc) {
        ("rslc", Some(rslc)) => rslc.orbit(epoch)?,
        ("rslc", None) => return Err("--orbit rslc needs --rslc".into()),
        (path, _) => ancillary::read(path.as_ref(), |xml| ancillary::parse_orbit(xml, epoch))?,
    };
    let search = args.number("--search")?.unwrap_or(30.0);
    if !(0.0..=1000.0).contains(&search) {
        return Err(invalid("--search", &search.to_string()));
    }

    let grid = image.grid;
    let middle = grid.time(grid.lines / 2);
    let time = epoch.plus(middle);
    let state = orbit.state(middle)?;
    let radius = WGS84.semi_major * (1.0 - WGS84.flattening / 4.0);
    let speed = state.velocity.norm() * radius / state.position.norm();
    let metres = (speed * grid.line_interval, grid.range_spacing);
    let reach = (
        (search / metres.0).ceil() as usize,
        (search / metres.1).ceil() as usize,
    );
    let present = in_service(&surveys, time);
    println!(
        "{} surveys; {} reflectors in service at {time}",
        surveys.len(),
        present.len()
    );
    let scene = locate_zero_doppler(
        &orbit,
        middle,
        grid.range(grid.samples / 2),
        image.side,
        &ConstantHeight(0.0),
    )?
    .ok_or("the image is not on the ground")?;

    let mut inside = Vec::new();
    for reflector in &present {
        let position = reflector.position(time);
        // Those that the orbit does not pass, or on the other side, are not in view.
        let Ok((t, range)) = Reflector::radar_coordinates(position, &orbit, middle) else {
            continue;
        };
        let at = orbit.state(t)?;
        let left = at.velocity.cross(-at.position).dot(position - at.position) > 0.0;
        let line = (t - grid.first_time) / grid.line_interval;
        let sample = (range - grid.near_range) / grid.range_spacing;
        let within = |v: f64, n: usize| v >= 0.0 && v <= (n - 1) as f64;
        if left == (image.side == LookSide::Left)
            && within(line, grid.lines)
            && within(sample, grid.samples)
        {
            inside.push((reflector, line, sample));
        }
    }
    if inside.is_empty() {
        let distance = |r: &Reflector| r.position(time).distance(scene);
        let nearest = present
            .iter()
            .min_by(|a, b| distance(a).total_cmp(&distance(b)));
        println!("none of them is in the image");
        if let Some(r) = nearest {
            println!("the nearest, {}, is {:.0} km away", r.id, distance(r) / 1e3);
        }
        return Ok(());
    }
    println!(
        "\nerrors are measured minus expected position, along the track on the ground and in\n\
         slant range; tides and ionosphere are not allowed for\n"
    );
    println!(
        "  {:>8} {:>10} {:>10} {:>8} {:>8} {:>8} {:>8} {:>8} {:>8} {:>9} {:>4}",
        "id",
        "line",
        "sample",
        "along",
        "range",
        "-3 dB",
        "-3 dB",
        "PSLR",
        "PSLR",
        "contrast",
        "use"
    );
    for (reflector, line, sample) in inside {
        print!("  {:>8} {line:>10.2} {sample:>10.2}", reflector.id);
        match image.find((line, sample), reach)? {
            None => println!(" cannot be measured, for example at the edge"),
            Some(s) => println!(
                " {:>+8.3} {:>+8.3} {:>8.2} {:>8.2} {:>8.1} {:>8.1} {:>6.1} dB {:>4}",
                s.offset.0 * metres.0,
                s.offset.1 * metres.1,
                s.response.along.width * metres.0,
                s.response.range.width * metres.1,
                s.response.along.pslr_db,
                s.response.range.pslr_db,
                s.contrast_db,
                reflector.validity
            ),
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn radar_boxes() {
        let epoch: UtcTime = "2026-12-08T00:00:00".parse().unwrap();
        let grid = radar_box("2026-12-08T19:56:47.5,904500,1536,3072", epoch, 3.0).unwrap();
        assert!((grid.first_time - 71_807.5).abs() < 1e-9);
        assert_eq!((grid.near_range, grid.range_spacing), (904_500.0, 3.0));
        assert_eq!((grid.lines, grid.samples), (1536, 3072));
        assert_eq!(grid.line_interval, 1.0 / 1520.0);
        for bad in [
            "",
            "2026-12-08T19:56:47.5,904500,1536",
            "2026-12-08T19:56:47.5,904500,1536,3072,1",
            "yesterday,904500,1536,3072",
            "2026-12-08T19:56:47.5,-904500,1536,3072",
            "2026-12-08T19:56:47.5,NaN,1536,3072",
            "2026-12-08T19:56:47.5,904500,0,3072",
        ] {
            assert!(radar_box(bad, epoch, 3.0).is_none(), "{bad}");
        }
    }

    #[test]
    fn notes_survive_the_progress_file() {
        let job = |index, rows: Range<usize>, columns: Range<usize>| Job {
            index,
            rows,
            columns,
        };
        let a = Note::of(&job(0, 2..4, 5..8), &[0.0, 1.0, 1.0, 0.9, 0.0, 1.0], 12.5);
        assert_eq!(
            (a.full, a.full_rows.clone(), a.full_columns.clone()),
            (3, 2..4, 6..8)
        );
        let b = Note::of(&job(1, 0..1, 0..2), &[0.5, 0.5], -0.1);
        assert_eq!(b.to_string().parse::<Note>().unwrap(), b);
        let both = a.clone().join(b);
        assert_eq!(
            (both.doppler, both.full, both.full_rows),
            ((-0.1, 12.5), 3, 2..4)
        );
        assert!("1 2 3".parse::<Note>().is_err());
        assert_eq!(minutes(Duration::from_secs(3723)), "1:02:03");
        assert_eq!(minutes(Duration::from_secs(62)), "1:02");
    }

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
