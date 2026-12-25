//! From an L0B product and a survey to the position errors of the corner reflectors in it.
//!
//! [`survey`] predicts which reflectors the radar can see, focuses a patch around each of
//! those, and only these, and compares where they are with where they should be. This is
//! what the command `reflectors --input` does. `docs/reflectors.md` tells about the results.

use std::fmt::Write as _;

use num_complex::{Complex32, Complex64};

use crate::{
    compare::{TARGET_CHIP, View},
    focus::{
        Backend, Balance, EchoCache, FocusError, Focuser, Grid, NISAR_LINE_FREQUENCY, Pass,
        Settings,
    },
    geolocation::{ConstantHeight, LookSide},
    geometry::{SPEED_OF_LIGHT, Timing, Vec3},
    l0b::{Channel, ReadOptions},
    orbit::Orbit,
    reflectors::{
        Ensemble, Reflector, Sighting, Visibility, find, in_service, is_left, position_noise, slope,
    },
    rfi::{Cleaning, ToneRank},
    rslc::RadarGrid,
    tides,
    utc::UtcTime,
};

type Result<T> = std::result::Result<T, FocusError>;

/// Where and how a reflector should appear.
pub struct Prediction {
    pub reflector: Reflector,
    pub visibility: Visibility,
    /// The rest is only known if the orbit passes it.
    pub view: Option<Seen>,
}

#[derive(Clone, Copy)]
pub struct Seen {
    /// Zero-Doppler time and slant range.
    pub time: f64,
    pub range: f64,
    pub pass: Pass,
    /// Angle between the vertical and the line of sight in the middle of the beam, and
    /// between the latter and the direction the reflector looks to, rad.
    pub incidence: f64,
    pub off_boresight: f64,
    /// m²
    pub cross_section: Option<f64>,
    /// Of the beam over the ground, m/s.
    pub ground_speed: f64,
    /// Displacement along the track and in slant range by the tide of the solid Earth,
    /// and since the survey, m. The latter is in the prediction, the former only if asked for.
    pub tide: (f64, f64),
    pub drift: (f64, f64),
    /// From the middle of the beam to the closest move of the receive window, s.
    pub window_move: Option<f64>,
}

/// What the image shows.
pub struct Measurement {
    pub sighting: Sighting,
    /// Measured minus predicted, along the track on the ground and in slant range, m.
    pub along: f64,
    pub range: f64,
    /// Standard deviations of these due to clutter, m.
    pub noise: (f64, f64),
    /// Radar cross-section, m², if the image is calibrated: peak power times the -3 dB
    /// widths along the track and in slant range, the method `box` of isce3.
    pub cross_section: Option<f64>,
    /// Phase of the peak with that of the *predicted* range removed, rad.
    pub phase: f64,
    /// Complex value at the predicted place, for comparing polarisations.
    pub value: Complex64,
}

#[derive(Clone, Copy)]
struct Scene<'a> {
    channel: &'a Channel,
    orbit: &'a Orbit,
    side: LookSide,
    /// Largest distance from the predicted place, m.
    search: f64,
    /// The prediction includes the tide of the solid Earth.
    tide: bool,
}

impl Measurement {
    /// Whether it stands out from the clutter by [`LEAST_SCR`].
    pub fn found(&self) -> bool {
        self.sighting.clutter_db >= LEAST_SCR
    }
}

/// When the first or the last recorded sample changes for good. Within some hundred pulses
/// they are taken together, as pulses differ in where the gaps are.
fn window_moves(channel: &Channel) -> Result<Vec<f64>> {
    const GROUP: usize = 512;
    let samples = channel.echo_samples(0..channel.n_pulses(), ReadOptions::default())?;
    let ends: Vec<(usize, usize)> = samples
        .chunks(GROUP)
        .map(|group| {
            let first = group.iter().filter_map(|r| Some(r.first()?.start)).min();
            let last = group.iter().filter_map(|r| Some(r.last()?.end)).max();
            (first.unwrap_or(0), last.unwrap_or(0))
        })
        .collect();
    let differ = |i: &usize| ends[*i] != ends[i - 1];
    let moves = (1..ends.len()).filter(differ);
    Ok(moves.map(|i| channel.times()[i * GROUP]).collect())
}

impl Scene<'_> {
    fn predict(
        &self,
        reflector: &Reflector,
        focuser: &Focuser,
        moves: &[f64],
        least: f64,
    ) -> Prediction {
        let epoch = self.channel.epoch();
        let (start, end) = focuser.recorded();
        let now = epoch.plus(0.5 * (start + end));
        let mut position = reflector.position(now);
        if self.tide {
            position = position + tides::displacement(position, now);
        }
        let view = self.view(reflector, position, focuser, moves);
        let right_side = view.is_some_and(|seen| {
            self.orbit.state(seen.time).is_ok_and(|s| {
                is_left(s.position, s.velocity, position) == (self.side == LookSide::Left)
            })
        });
        let visibility = match view {
            None => Visibility::WrongSide,
            Some(v) => Visibility::of(right_side, v.pass.coverage, v.cross_section, least),
        };
        Prediction {
            reflector: reflector.clone(),
            visibility,
            view,
        }
    }

    /// `None` if the orbit does not pass it.
    fn view(
        &self,
        reflector: &Reflector,
        x: Vec3,
        focuser: &Focuser,
        moves: &[f64],
    ) -> Option<Seen> {
        let (start, end) = focuser.recorded();
        let middle = 0.5 * (start + end);
        let place = |x: Vec3| Reflector::radar_coordinates(x, self.orbit, middle).ok();
        let (time, range) = place(x)?;
        let state = self.orbit.state(time).ok()?;
        // On the other side of the Earth the beam finds nothing.
        let antenna = state.position;
        if (antenna - x).dot(x) <= 0.0 {
            return None;
        }
        let pass = focuser.pass(x).ok()?;
        let antenna = self.orbit.state(pass.time).ok()?.position;
        let towards = (antenna - x).normalized();
        let ground_speed = state.velocity.norm() * x.norm() / state.position.norm();
        let moved = |d: Vec3| {
            let (t, r) = place(x + d)?;
            Some(((t - time) * ground_speed, r - range))
        };
        let now = self.channel.epoch().plus(time);
        let surveyed = reflector.position(reflector.survey);
        let distance = |t: &f64| t - pass.time;
        Some(Seen {
            time,
            range,
            pass,
            incidence: towards.dot(reflector.place.up()).acos(),
            off_boresight: towards.dot(reflector.boresight()).min(1.0).acos(),
            cross_section: reflector.cross_section(towards, self.wavelength()),
            ground_speed,
            tide: moved(tides::displacement(x, now))?,
            drift: moved(surveyed - reflector.position(now)).map(|(a, r)| (-a, -r))?,
            window_move: (moves.iter().map(distance)).min_by(|a, b| a.abs().total_cmp(&b.abs())),
        })
    }

    fn wavelength(&self) -> f64 {
        SPEED_OF_LIGHT / self.channel.centre_frequency()
    }

    /// Focuses a patch around the predicted place and looks for the reflector in it.
    fn measure(
        &self,
        focuser: &Focuser,
        backend: &Backend,
        cache: &mut EchoCache,
        (prediction, seen): (&Prediction, &Seen),
    ) -> Result<Option<Measurement>> {
        let line_interval = 1.0 / NISAR_LINE_FREQUENCY;
        let range_spacing = SPEED_OF_LIGHT / (2.0 * self.channel.sample_rate());
        let metres = (seen.ground_speed * line_interval, range_spacing);
        let reach = [metres.0, metres.1].map(|m| (self.search / m).ceil() as usize);
        // The predicted place is a pixel, with enough around it wherever the peak is.
        let half = reach.map(|r| r + TARGET_CHIP / 2 + 1);
        let grid = RadarGrid {
            first_time: seen.time - half[0] as f64 * line_interval,
            line_interval,
            lines: 2 * half[0] + 1,
            near_range: seen.range - half[1] as f64 * range_spacing,
            range_spacing,
            samples: 2 * half[1] + 1,
        };
        // On the level of the reflector. (On a radar grid heights hardly matter.)
        let ground = ConstantHeight(prediction.reflector.place.height);
        let whole = (0..grid.lines, 0..grid.samples);
        let pixels = Grid::Radar(grid).pixels(whole, self.orbit, self.side, &ground)?;
        let block = focuser.project(backend, focuser.prepare(cache, pixels)?)?;
        // As in RSLC products, so that the phase varies slowly.
        let per_metre = 4.0 * std::f64::consts::PI / self.wavelength();
        let ramp = |i: usize| Complex64::cis(-per_metre * grid.range(i % grid.samples));
        let image: Vec<Complex32> = (block.image.iter().enumerate())
            .map(|(i, v)| v * ramp(i))
            .map(|v| Complex32::new(v.re as f32, v.im as f32))
            .collect();
        let expected = (half[0] as f64, half[1] as f64);
        let view = View::new(&image, grid.samples);
        let centre = block.doppler * line_interval;
        let back = Complex64::cis(per_metre * seen.range);
        let Some(sighting) = find(view, expected, (reach[0], reach[1]), centre) else {
            return Ok(None);
        };
        let settings = focuser.settings();
        let response = &sighting.response;
        let scr = 10f64.powf(0.1 * sighting.clutter_db);
        let scale = seen.ground_speed / self.orbit.state(seen.time)?.velocity.norm();
        let cells = (
            settings.azimuth_resolution * scale,
            SPEED_OF_LIGHT / (2.0 * self.channel.bandwidth()),
        );
        let area = response.along.width * metres.0 * response.range.width * metres.1;
        Ok(Some(Measurement {
            along: sighting.offset.0 * metres.0,
            range: sighting.offset.1 * metres.1,
            noise: (position_noise(cells.0, scr), position_noise(cells.1, scr)),
            cross_section: (settings.calibration).map(|_| response.peak.norm_sqr() * area),
            phase: (response.peak * back).arg(),
            value: view.at(half[0], half[1]) * back,
            sighting,
        }))
    }
}

/// Takes the report, piece by piece.
struct Report<'a>(&'a mut dyn FnMut(&str));

impl Report<'_> {
    fn line(&mut self, text: impl AsRef<str>) {
        (self.0)(text.as_ref());
    }
}

/// What to look for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Options {
    /// Largest distance from the predicted place, m.
    pub search: f64,
    /// Least cross-section worth looking for, m².
    pub least: f64,
    /// Measure everything again with each correction left out.
    pub breakdown: bool,
}

/// All that was predicted, in the order of time, and what was measured of it.
pub struct Outcome {
    pub reflectors: Vec<(Prediction, Option<Measurement>)>,
    /// The same as a table, with a header.
    pub csv: String,
}

fn db(area: f64) -> f64 {
    10.0 * area.log10()
}

/// Mean, scatter, and standard error of the mean.
fn summary(values: &[f64]) -> String {
    match Ensemble::of(values) {
        None => "none".into(),
        Some(e) if e.count == 1 => format!("{:+.3} (one only)", e.mean),
        Some(e) => format!(
            "{:+.3} ± {:.3} (of the mean: {:.3})",
            e.mean,
            e.deviation,
            e.error()
        ),
    }
}

/// The settings with one correction changed, and what that is.
fn variants(settings: &Settings) -> Vec<(&'static str, Settings)> {
    let mut variants = Vec::new();
    let mut with = |name, change: &dyn Fn(&mut Settings)| {
        let mut changed = settings.clone();
        change(&mut changed);
        variants.push((name, changed));
    };
    if settings.troposphere {
        with("without troposphere", &|s| s.troposphere = false);
    }
    if settings.ionosphere.is_some() {
        with("without ionosphere", &|s| s.ionosphere = None);
    }
    if settings.range_delay.is_some_and(|d| d != 0.0) {
        with("with a range delay of 0", &|s| s.range_delay = Some(0.0));
    }
    if settings.timing == Timing::LightTime {
        with("stop-and-go", &|s| s.timing = Timing::StopAndGo);
    }
    if settings.pattern.is_some() {
        with("without antenna pattern and calibration", &|s| {
            (s.pattern, s.calibration) = (None, None);
        });
    }
    if settings.balance != Balance::None {
        with("without weights for gaps and intervals", &|s| {
            s.balance = Balance::None;
        });
    }
    match &settings.cleaning {
        Some(cleaning) if cleaning.interference.is_some() => {
            with("with interference left in", &|s| {
                s.cleaning = Some(Cleaning {
                    interference: None,
                    ..cleaning.clone()
                });
            });
        }
        Some(cleaning) => with("with interference removed", &|s| {
            s.cleaning = Some(Cleaning {
                interference: Some(ToneRank::default()),
                ..cleaning.clone()
            });
        }),
        None => {}
    }
    with("first half of the beam only", &|s| s.look = (0, 2));
    with("second half of the beam only", &|s| s.look = (1, 2));
    variants
}

/// What is measured where nothing stands out is in the file as well, with `found` 0:
/// `value` then still tells how weak a reflector is, for example in the other polarisation.
const CSV_HEADER: &str = "id,latitude_deg,longitude_deg,height_m,azimuth_deg,tilt_deg,side_m,\
validity,survey,visibility,zero_doppler_utc,slant_range_m,beam_centre_utc,coverage,incidence_deg,\
off_boresight_deg,predicted_rcs_dbsm,window_move_s,tide_along_m,tide_range_m,drift_along_m,\
drift_range_m,found,along_error_m,range_error_m,along_noise_m,range_noise_m,scr_db,width_along_m,\
width_range_m,pslr_along_db,pslr_range_db,islr_along_db,islr_range_db,rcs_dbsm,phase_rad,\
value_re,value_im\n";

fn csv_line(p: &Prediction, m: Option<&Measurement>, epoch: UtcTime, spacing: f64) -> String {
    let r = &p.reflector;
    let place = r.place;
    let mut line = format!(
        "{},{:.8},{:.7},{:.4},{:.2},{:.2},{},{},{},{}",
        r.id,
        place.latitude.to_degrees(),
        place.longitude.to_degrees(),
        place.height,
        r.azimuth.to_degrees(),
        r.elevation.to_degrees(),
        r.side_length,
        r.validity,
        r.survey,
        p.visibility
    );
    let optional = |v: Option<f64>| v.map_or(String::new(), |v| format!("{v:.3}"));
    match &p.view {
        None => line.push_str(&",".repeat(12)),
        Some(v) => {
            let _ = write!(
                line,
                ",{},{:.4},{},{:.3},{:.3},{:.3},{},{},{:.4},{:.4},{:.4},{:.4}",
                epoch.plus(v.time),
                v.range,
                epoch.plus(v.pass.time),
                v.pass.coverage,
                v.incidence.to_degrees(),
                v.off_boresight.to_degrees(),
                optional(v.cross_section.map(db)),
                optional(v.window_move),
                v.tide.0,
                v.tide.1,
                v.drift.0,
                v.drift.1
            );
        }
    }
    match (m, &p.view) {
        (Some(m), Some(v)) => {
            let (a, r) = (&m.sighting.response.along, &m.sighting.response.range);
            let _ = write!(
                line,
                ",{},{:.4},{:.4},{:.4},{:.4},{:.2},{:.3},{:.3},{:.2},{:.2},{:.2},{:.2},{},{:.4},{:e},{:e}",
                u8::from(m.found()),
                m.along,
                m.range,
                m.noise.0,
                m.noise.1,
                m.sighting.clutter_db,
                a.width * v.ground_speed / NISAR_LINE_FREQUENCY,
                r.width * spacing,
                a.pslr_db,
                r.pslr_db,
                a.islr_db,
                r.islr_db,
                optional(m.cross_section.map(db)),
                m.phase,
                m.value.re,
                m.value.im
            );
        }
        _ => line.push_str(&",".repeat(16)),
    }
    line.push('\n');
    line
}

/// Least signal-to-clutter ratio, dB, for a peak to be taken for the reflector. The brightest
/// of some hundred pixels of speckle is up to 10 dB above their mean.
pub const LEAST_SCR: f64 = 15.0;

/// Predicts and measures the reflectors of `surveys` in an image focused with the
/// settings `asked`, and reports to `report` line by line.
pub fn survey(
    scene: (&Channel, LookSide),
    orbit: &Orbit,
    asked: &Settings,
    backend: &Backend,
    surveys: &[Reflector],
    options: Options,
    report: &mut dyn FnMut(&str),
) -> Result<Outcome> {
    survey_with_tide(
        scene, orbit, asked, backend, surveys, options, false, report,
    )
}

/// [`survey`], with the tide of the solid Earth in the prediction if `tide`.
#[allow(clippy::too_many_arguments)]
pub fn survey_with_tide(
    (channel, side): (&Channel, LookSide),
    orbit: &Orbit,
    asked: &Settings,
    backend: &Backend,
    surveys: &[Reflector],
    options: Options,
    tide: bool,
    report: &mut dyn FnMut(&str),
) -> Result<Outcome> {
    let scene = Scene {
        channel,
        orbit,
        side,
        search: options.search,
        tide,
    };
    let epoch = channel.epoch();
    let focuser = Focuser::new(channel, orbit, asked.clone())?;
    let (start, end) = focuser.recorded();
    let now = epoch.plus(0.5 * (start + end));

    let mut report = Report(report);
    let present = in_service(surveys, now);
    report.line(format!(
        "{} from {} to {}, looking {side:?}\n{} surveys; {} reflectors in service",
        channel.id(),
        epoch.plus(start),
        epoch.plus(end),
        surveys.len(),
        present.len()
    ));
    let moves = window_moves(channel)?;
    let mut predictions: Vec<Prediction> = (present.iter())
        .map(|r| scene.predict(r, &focuser, &moves, options.least))
        .collect();
    // In the order in which their echoes are needed.
    let time = |p: &Prediction| p.view.map_or(f64::MAX, |v| v.pass.time);
    predictions.sort_by(|a, b| time(a).total_cmp(&time(b)));

    use Visibility::*;
    for kind in [Visible, Weak, FacesAway, NotRecorded, WrongSide] {
        let those = predictions.iter().filter(|p| p.visibility == kind);
        let names: Vec<&str> = those.map(|p| p.reflector.id.as_str()).collect();
        report.line(format!("  {kind}: {} {}", names.len(), names.join(" ")));
    }
    report.line(format!(
        "\npredicted for those that are recorded:\n  {:>6} {:>27} {:>12} {:>6} {:>6} {:>6} {:>6} \
         {:>6} {:>7} {}",
        "id",
        "zero-Doppler time",
        "slant range",
        "share",
        "incid.",
        "off",
        "RCS",
        "use",
        "window",
        ""
    ));
    for p in &predictions {
        let Some(v) = p
            .view
            .filter(|_| !matches!(p.visibility, WrongSide | NotRecorded))
        else {
            continue;
        };
        report.line(format!(
            "  {:>6} {:>27} {:>12.3} {:>6.3} {:>6.2} {:>6.2} {:>6} {:>6} {:>7} {}",
            p.reflector.id,
            epoch.plus(v.time).to_string(),
            v.range,
            v.pass.coverage,
            v.incidence.to_degrees(),
            v.off_boresight.to_degrees(),
            v.cross_section
                .map_or("-".into(), |a| format!("{:.1}", db(a))),
            p.reflector.validity,
            v.window_move.map_or("-".into(), |t| format!("{t:+.1} s")),
            p.visibility
        ));
    }

    let measure = |scene: &Scene, focuser: &Focuser| -> Result<Vec<Option<Measurement>>> {
        let mut cache = EchoCache::default();
        (predictions.iter())
            .map(|p| match &p.view {
                Some(v) if p.visibility == Visible => {
                    scene.measure(focuser, backend, &mut cache, (p, v))
                }
                _ => Ok(None),
            })
            .collect()
    };
    let measured = measure(&scene, &focuser)?;
    let spacing = SPEED_OF_LIGHT / (2.0 * channel.sample_rate());
    let mut csv = CSV_HEADER.to_string();
    for (p, m) in predictions.iter().zip(&measured) {
        csv += &csv_line(p, m.as_ref(), epoch, spacing);
    }

    let ionosphere = asked.ionosphere.as_deref();
    report.line(format!(
        "\nmeasured minus predicted position in m, along the track on the ground and in slant\n\
         range. The prediction has the drift since the survey, {}.\n\
         ± is the standard deviation expected from clutter.",
        match (tide, ionosphere) {
            (false, None) => "but neither tide nor ionosphere",
            (true, None) => "and the tide, but not the ionosphere",
            (false, Some(_)) => "but not the tide; the image is corrected for the ionosphere",
            (true, Some(_)) => "and the tide; the image is corrected for the ionosphere",
        }
    ));
    if let Some(ionosphere) = ionosphere {
        report.line(format!("ionosphere: {}", ionosphere.profile.source));
    }
    report.line(format!(
        "  {:>6} {:>7} {:>5} {:>7} {:>5} {:>5} {:>6} {:>6} {:>6} {:>6} {:>6} {:>6} {:>6} {:>7}",
        "id",
        "along",
        "±",
        "range",
        "±",
        "SCR",
        "-3 dB",
        "-3 dB",
        "PSLR",
        "PSLR",
        "ISLR",
        "ISLR",
        "RCS",
        "phase"
    ));
    let mut good: Vec<(&Seen, &Reflector, &Measurement)> = Vec::new();
    for (p, m) in predictions.iter().zip(&measured) {
        let (Some(v), Visible) = (&p.view, p.visibility) else {
            continue;
        };
        let Some(m) = m.as_ref().filter(|m| m.found()) else {
            report.line(format!("  {:>6} not found", p.reflector.id));
            continue;
        };
        let (a, r) = (&m.sighting.response.along, &m.sighting.response.range);
        report.line(format!(
            "  {:>6} {:>+7.3} {:>5.3} {:>+7.3} {:>5.3} {:>5.1} {:>6.2} {:>6.2} {:>6.1} {:>6.1} \
             {:>6.1} {:>6.1} {:>6} {:>+7.2}",
            p.reflector.id,
            m.along,
            m.noise.0,
            m.range,
            m.noise.1,
            m.sighting.clutter_db,
            a.width * v.ground_speed / NISAR_LINE_FREQUENCY,
            r.width * spacing,
            a.pslr_db,
            r.pslr_db,
            a.islr_db,
            r.islr_db,
            (m.cross_section).map_or("-".into(), |a| format!("{:.1}", db(a))),
            m.phase
        ));
        if p.reflector.validity & Reflector::GEOMETRY != 0 {
            good.push((v, &p.reflector, m));
        }
    }

    type Row<'a> = (&'a Seen, &'a Reflector, &'a Measurement);
    let column = |f: &dyn Fn(&Row) -> f64| -> Vec<f64> { good.iter().map(f).collect() };
    let (along, range) = (column(&|g| g.2.along), column(&|g| g.2.range));
    report.line(format!(
        "\nensemble of the {} found whose position is valid, mean ± standard deviation, m:",
        good.len()
    ));
    report.line(format!("  along {}", summary(&along)));
    report.line(format!("  range {}", summary(&range)));
    report.line("what the prediction contains or lacks, on average:");
    let removed = |place: fn(&(f64, f64), &Seen) -> f64| -> Result<Vec<f64>> {
        let values = good.iter().map(|(seen, reflector, _)| {
            let effect = focuser.ionosphere(reflector.position(now))?;
            Ok(effect.map(|e| place(&e, seen)))
        });
        values.filter_map(Result::transpose).collect()
    };
    let effects = [
        (
            "ionosphere (removed from the image), along",
            removed(|e, seen| e.1 * seen.ground_speed)?,
        ),
        (
            "ionosphere (removed from the image), range",
            removed(|e, _| e.0)?,
        ),
    ];
    let has_tide = if tide { "in it" } else { "not in it" };
    let tide_names =
        ["along", "range"].map(|axis| format!("solid Earth tide ({has_tide}), {axis}"));
    for (name, values) in [
        ("drift since the survey, along", column(&|g| g.0.drift.0)),
        ("drift since the survey, range", column(&|g| g.0.drift.1)),
        (tide_names[0].as_str(), column(&|g| g.0.tide.0)),
        (tide_names[1].as_str(), column(&|g| g.0.tide.1)),
    ]
    .into_iter()
    .chain(effects.into_iter().filter(|_| ionosphere.is_some()))
    {
        report.line(format!("  {name}: {}", summary(&values)));
    }
    report.line("slopes, with standard errors:");
    for (name, unit, x) in [
        ("slant range", "m per km", column(&|g| g.0.range * 1e-3)),
        ("time", "m per s", column(&|g| g.0.time)),
        ("height", "m per m", column(&|g| g.1.place.height)),
    ] {
        for (what, y) in [("along", &along), ("range", &range)] {
            if let Some((slope, error)) = slope(&x, y) {
                report.line(format!(
                    "  {what} over {name}: {slope:+.4} ± {error:.4} {unit}"
                ));
            }
        }
    }
    let ratio = |g: &Row| Some(db(g.2.cross_section?) - db(g.0.cross_section?));
    let ratios: Vec<f64> = good.iter().filter_map(ratio).collect();
    if !ratios.is_empty() {
        let text = summary(&ratios);
        report.line(format!(
            "measured over theoretical cross-section, dB: {text}"
        ));
    }

    if options.breakdown {
        report.line("\nwith one setting changed; mean ± standard deviation, m:");
        for (name, settings) in variants(asked) {
            let focuser = Focuser::new(channel, orbit, settings)?;
            // The range delay moves reflectors out of the search area. Others are over 100 m
            // away in range.
            let delay = |s: &Settings| s.range_delay.unwrap_or(0.0);
            let moved = (delay(focuser.settings()) - delay(asked)).abs();
            let scene = Scene {
                search: options.search + moved,
                ..scene
            };
            let changed = measure(&scene, &focuser)?;
            // The same reflectors as above.
            let pairs = predictions.iter().zip(&measured).zip(&changed);
            let pairs = pairs.filter_map(|((p, before), after)| {
                let valid = p.reflector.validity & Reflector::GEOMETRY != 0;
                let both = (before.as_ref()?, after.as_ref()?);
                (valid && both.0.found() && both.1.found()).then_some(both)
            });
            let pairs: Vec<_> = pairs.collect();
            let column = |f: &dyn Fn(&(&Measurement, &Measurement)) -> f64| -> Vec<f64> {
                pairs.iter().map(f).collect()
            };
            report.line(format!("  {name} ({} found)", pairs.len()));
            for (what, now, change) in [
                (
                    "along",
                    column(&|p| p.1.along),
                    column(&|p| p.1.along - p.0.along),
                ),
                (
                    "range",
                    column(&|p| p.1.range),
                    column(&|p| p.1.range - p.0.range),
                ),
            ] {
                let (now, change) = (summary(&now), summary(&change));
                report.line(format!("    {what} {now}; change {change}"));
            }
        }
    }
    Ok(Outcome {
        reflectors: predictions.into_iter().zip(measured).collect(),
        csv,
    })
}
