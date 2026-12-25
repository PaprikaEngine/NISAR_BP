//! Interferograms of images that `focus` made on one geographic grid.
//!
//! # Phase
//!
//! A pixel of a focused image `k` holds the echoes of its surroundings with the phase of the
//! range from the antenna to *the pixel on the terrain model* taken off, pulse by pulse
//! ([`crate::bp_cpu`]). A scatterer that is at the range `R_k + ΔR_k` when the pixel is at `R_k`
//! thus has the phase
//!
//! `ψ_k = arg(a) - 4π / λ · ΔR_k`,
//!
//! `a` being its own reflectivity. Images on the same grid need no resampling, no flattening
//! and no removal of topography. The interferogram `s₁ s₂*` has the phase
//! `-4π / λ (ΔR₁ - ΔR₂)`, where `ΔR` is what the model of the ranges does not know:
//!
//! - motion: `D` metres *towards* the radar since the first image give `-4π / λ · D`;
//! - an error `h` of the terrain model, times [`Sensitivity::per_metre`];
//! - atmosphere beyond the static model, errors of the orbits, and noise.
//!
//! So with the earlier image first, **the displacement towards the radar is
//! `-λ / 4π` times the phase**. `docs/insar.md` has the derivation and its checks.
//!
//! # Heights
//!
//! Ground that is `h` higher than the model is not seen in its own pixel but where the image
//! has the same range: displaced by `h δ'`, with `δ'` perpendicular to line of sight and path,
//! and 1 long in the vertical. Another image sees that displacement at the angle `B⊥ / R`, so
//! that its phase changes by `4π / λ · B⊥ / (R sin θ)` per metre. The height it stands for is
//! that of the ground at the displaced place over the model *at the pixel*. On slopes this is
//! not the error of the model at either: with 25 m of error and a slope of 10 % it is some 3 m
//! more or less.

use std::{
    f64::consts::{PI, TAU},
    fmt,
};

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;
use rustfft::FftPlanner;

use crate::{
    compare::{Correlate, View, offset},
    geolocation::time_at_sine,
    geometry::{SPEED_OF_LIGHT, Vec3},
    orbit::{Geodetic, Orbit, OrbitError, StateVector, WGS84},
    product::{Description, Product},
    unwrap::wrap,
    utc::UtcTime,
};

/// Images that cannot be combined, or descriptions that lack something.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InsarError(pub String);

impl fmt::Display for InsarError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for InsarError {}

type Result<T> = std::result::Result<T, InsarError>;

fn error(reason: impl Into<String>) -> InsarError {
    InsarError(reason.into())
}

// ---------------------------------------------------------------------------
// Grid

/// The value of `phase` in the descriptions of images on geographic grids.
pub const GEOGRAPHIC_PHASE: &str = "of the scatterer; that of the range is removed";

/// Geographic grid of an image or of a map made from it, degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MapGrid {
    /// Centre of the first pixel.
    pub latitude: f64,
    pub longitude: f64,
    /// Negative, as rows run from north to south.
    pub latitude_step: f64,
    pub longitude_step: f64,
    pub rows: usize,
    pub columns: usize,
}

impl MapGrid {
    /// An error for radar grids: their pixels, and the phase on them, depend on the orbit.
    pub fn of(description: &Description) -> Result<Self> {
        let grid = description.get("grid").unwrap_or("");
        if !grid.starts_with("geographic") {
            return Err(error(format!(
                "the image is not on a geographic grid (focus --box) but \"{grid}\"; pixels of \
                 radar grids differ from pass to pass"
            )));
        }
        let number = |key: &str| description.parse(key).map_err(|e| error(e.to_string()));
        let count = |key: &str| description.parse(key).map_err(|e| error(e.to_string()));
        Ok(Self {
            latitude: number("first_latitude")?,
            longitude: number("first_longitude")?,
            latitude_step: number("latitude_spacing")?,
            longitude_step: number("longitude_spacing")?,
            rows: count("rows")?,
            columns: count("columns")?,
        })
    }

    pub fn describe(&self, description: &mut Description) {
        description.set("grid", "geographic, EPSG:4326, rows from north to south");
        description.set("first_latitude", self.latitude);
        description.set("first_longitude", self.longitude);
        description.set("latitude_spacing", self.latitude_step);
        description.set("longitude_spacing", self.longitude_step);
        description.set("rows", self.rows);
        description.set("columns", self.columns);
    }

    /// The grid of cells of `looks` rows and columns. Rows and columns left over are dropped.
    pub fn multilooked(&self, (rows, columns): (usize, usize)) -> Self {
        let middle = |looks: usize| 0.5 * (looks as f64 - 1.0);
        Self {
            latitude: self.latitude + middle(rows) * self.latitude_step,
            longitude: self.longitude + middle(columns) * self.longitude_step,
            latitude_step: rows as f64 * self.latitude_step,
            longitude_step: columns as f64 * self.longitude_step,
            rows: self.rows / rows,
            columns: self.columns / columns,
        }
    }

    /// Size of a pixel, m, north and east.
    pub fn metres(&self) -> (f64, f64) {
        let middle = self.latitude + 0.5 * self.rows as f64 * self.latitude_step;
        let at = |latitude: f64, longitude: f64| {
            WGS84.to_ecef(Geodetic::from_degrees(latitude, longitude, 0.0))
        };
        let centre = at(middle, self.longitude);
        (
            centre.distance(at(middle + self.latitude_step, self.longitude)),
            centre.distance(at(middle, self.longitude + self.longitude_step)),
        )
    }

    /// Row and column of a place, as fractions.
    pub fn position(&self, latitude: f64, longitude: f64) -> (f64, f64) {
        (
            (latitude - self.latitude) / self.latitude_step,
            (longitude - self.longitude) / self.longitude_step,
        )
    }
}

/// Entries that have to be the same for images to be comparable at all.
const ESSENTIAL: [&str; 9] = [
    "grid",
    "first_latitude",
    "first_longitude",
    "latitude_spacing",
    "longitude_spacing",
    "rows",
    "columns",
    "wavelength",
    "phase",
];

/// Entries that change phase or resolution, so that images are to agree in them.
const PROCESSING: [&str; 19] = [
    "channel",
    "look_side",
    "look",
    "azimuth_resolution",
    "azimuth_window",
    "range_filter",
    "range_delay",
    "band_b_alignment",
    "ext-cal",
    "antenna-pattern",
    "int-cal",
    "interference_removed",
    "calibration_tone_removed",
    "troposphere",
    "ionosphere",
    "ionosphere_azimuth",
    "timing",
    "balance",
    "heights",
];

/// Checks that two images can form an interferogram. Different grids, wavelengths and phase
/// conventions are errors; so are other differences in processing, unless `lenient` is set.
/// Those are returned then.
pub fn check_compatible(
    first: &Description,
    second: &Description,
    lenient: bool,
) -> Result<Vec<String>> {
    MapGrid::of(first)?;
    MapGrid::of(second)?;
    let differences = |keys: &[&str]| -> Vec<String> {
        let text = |d: &Description, key: &str| match d.get(key) {
            // Its source is another file for each day.
            Some(_) if key == "ionosphere" => "corrected".to_string(),
            Some(v) => v.to_string(),
            None => "none".to_string(),
        };
        let pairs = keys.iter().map(|k| (k, text(first, k), text(second, k)));
        pairs
            .filter(|(_, a, b)| a != b)
            .map(|(k, a, b)| format!("{k}: \"{a}\" and \"{b}\""))
            .collect()
    };
    let essential = differences(&ESSENTIAL);
    if !essential.is_empty() {
        return Err(error(format!(
            "the images are not on the same grid with the same phase convention: {}; focus both \
             with the same --box, --spacing and --channel",
            essential.join("; ")
        )));
    }
    if first.get("phase") != Some(GEOGRAPHIC_PHASE) {
        return Err(error(
            "the phase of the range is not removed from the images",
        ));
    }
    let processing = differences(&PROCESSING);
    if !processing.is_empty() && !lenient {
        return Err(error(format!(
            "the images were not processed alike: {}; --allow-differences combines them \
             nevertheless",
            processing.join("; ")
        )));
    }
    Ok(processing)
}

/// When the image was taken: `sensing_time`, or for images made before that was recorded, the
/// start of the product as in its name.
pub fn sensing_time(description: &Description) -> Result<UtcTime> {
    if let Some(time) = description.get("sensing_time") {
        return time
            .parse()
            .map_err(|_| error("sensing_time is not a time"));
    }
    let name = description.get("input").unwrap_or("");
    let time = name.split('_').find_map(|part| {
        let digits = |s: &str| s.bytes().all(|b| b.is_ascii_digit());
        let (day, time) = part.split_once('T')?;
        let sound = day.len() == 8 && time.len() == 6 && digits(day) && digits(time);
        sound.then(|| {
            format!(
                "{}-{}-{}T{}:{}:{}",
                &day[..4],
                &day[4..6],
                &day[6..],
                &time[..2],
                &time[2..4],
                &time[4..]
            )
        })
    });
    let time = time.and_then(|t| t.parse().ok());
    time.ok_or_else(|| error("the description of the image does not tell when it was taken"))
}

// ---------------------------------------------------------------------------
// Geometry

/// The antenna when the middle of the processed beam saw a pixel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Node {
    pub row: usize,
    pub column: usize,
    /// Of the pixel, above the ellipsoid, m.
    pub height: f64,
    /// Time in s since the `epoch` of the image; Earth-fixed position and velocity.
    pub state: StateVector,
}

/// Where the antenna was for nine pixels: the first, middle and last of rows and columns.
#[derive(Debug, Clone, PartialEq)]
pub struct PassGeometry {
    pub nodes: [Node; 9],
}

/// Key of [`PassGeometry`] in descriptions.
pub const ANTENNA: &str = "antenna";

impl PassGeometry {
    /// Rows and columns of the nodes.
    pub fn places(rows: usize, columns: usize) -> [(usize, usize); 9] {
        let at = |i: usize, n: usize| i * n.saturating_sub(1) / 2;
        std::array::from_fn(|k| (at(k / 3, rows), at(k % 3, columns)))
    }

    /// For images made before the antenna was recorded: from the orbit, with times since the epoch
    /// of the image. `doppler` is that of the middle of the beam, Hz, `guess` a time near the
    /// pass. The pixels are taken to be on the ellipsoid, which changes baselines by 1e-4.
    pub fn from_orbit(
        grid: &MapGrid,
        orbit: &Orbit,
        (doppler, wavelength): (f64, f64),
        guess: f64,
    ) -> std::result::Result<Self, OrbitError> {
        let mut nodes = Vec::new();
        for (row, column) in Self::places(grid.rows, grid.columns) {
            let nowhere = Vec3::ZERO;
            let mut node = Node {
                row,
                column,
                height: 0.0,
                state: StateVector {
                    time: guess,
                    position: nowhere,
                    velocity: nowhere,
                },
            };
            let speed = orbit.state(guess)?.velocity.norm();
            let sine = doppler * wavelength / (2.0 * speed);
            node.state = orbit.state(time_at_sine(orbit, place(grid, &node), sine, guess)?)?;
            nodes.push(node);
        }
        let nodes = nodes.try_into().expect("nine places");
        Ok(Self { nodes })
    }

    /// For a description, under the key [`ANTENNA`].
    pub fn to_text(&self) -> String {
        let nodes = self.nodes.map(|n| {
            let (p, v) = (n.state.position, n.state.velocity);
            format!(
                "{} {} {:.3} {:.9} {:.5} {:.5} {:.5} {:.7} {:.7} {:.7}",
                n.row, n.column, n.height, n.state.time, p.x, p.y, p.z, v.x, v.y, v.z
            )
        });
        nodes.join(" ; ")
    }

    /// `None` if there is nothing in the description, or nothing sound.
    pub fn of(description: &Description) -> Option<Self> {
        let nodes: Option<Vec<Node>> = (description.get(ANTENNA)?.split(';'))
            .map(|text| {
                let mut words = text.split_whitespace();
                let (row, column) = (words.next()?.parse().ok()?, words.next()?.parse().ok()?);
                let values: Option<Vec<f64>> = words.map(|w| w.parse().ok()).collect();
                let &[height, time, x, y, z, vx, vy, vz] = &values?[..] else {
                    return None;
                };
                Some(Node {
                    row,
                    column,
                    height,
                    state: StateVector {
                        time,
                        position: Vec3::new(x, y, z),
                        velocity: Vec3::new(vx, vy, vz),
                    },
                })
            })
            .collect();
        let nodes: [Node; 9] = nodes?.try_into().ok()?;
        Some(Self { nodes })
    }
}

/// How the second of two passes sees the ground differently from the first, at one place.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Sensitivity {
    /// Distance of the second antenna from the first perpendicular to line of sight and path,
    /// m, positive if it is higher and further to the side the radar looks to.
    pub perpendicular: f64,
    /// ... and along the line of sight, m, positive towards the ground.
    pub parallel: f64,
    /// Phase of the *second minus the first image* for each metre by which the ground is
    /// higher than the terrain model, rad.
    pub per_metre: f64,
    /// Sine of the angle at which the middle of the beam looks ahead, second minus first.
    pub squint: f64,
    /// Slant range of the first pass, m, and the sine of its incidence on the ellipsoid.
    pub range: f64,
    pub sin_incidence: f64,
}

impl Sensitivity {
    fn at(x: Vec3, first: &StateVector, second: &StateVector, wavelength: f64) -> Self {
        let away = x - first.position;
        let (range, up) = (away.norm(), WGS84.to_geodetic(x).up());
        let u = away * (1.0 / range);
        let across = rise(x, first).normalized();
        let baseline = second.position - first.position;
        let w = (x - second.position).normalized();
        let ahead = |u: Vec3, s: &StateVector| u.dot(s.velocity.normalized());
        Self {
            perpendicular: baseline.dot(across),
            parallel: baseline.dot(u),
            per_metre: -4.0 * PI / wavelength * (w - u).dot(rise(x, first)),
            squint: ahead(w, second) - ahead(u, first),
            range,
            sin_incidence: u.cross(up).norm(),
        }
    }

    /// Height that changes the phase by a whole cycle, m; infinite without a baseline.
    pub fn height_of_ambiguity(&self) -> f64 {
        TAU / self.per_metre.abs()
    }

    /// Part of the range spectrum of `bandwidth` Hz that the two images do not share, as
    /// horizontal ground shows up at another wavenumber in each (Gatelli et al., 1994). With a
    /// flat spectrum the coherence of distributed targets is lower by this.
    pub fn spectral_shift(&self, wavelength: f64, bandwidth: f64) -> f64 {
        let cosine = (1.0 - self.sin_incidence.powi(2)).sqrt();
        let hertz = SPEED_OF_LIGHT / wavelength * self.perpendicular.abs() * cosine
            / (self.range * self.sin_incidence);
        (hertz / bandwidth).min(1.0)
    }
}

/// Where ground that is one metre higher than the pixel at `x` is if it has the same range and
/// Doppler frequency: `δ'` in the module docs, from `x`.
pub fn rise(x: Vec3, antenna: &StateVector) -> Vec3 {
    let up = WGS84.to_geodetic(x).up();
    let across = antenna.velocity.cross(x - antenna.position);
    across * (1.0 / across.dot(up))
}

/// [`Sensitivity`] at the nine nodes, and between them.
#[derive(Debug, Clone, PartialEq)]
pub struct Baseline {
    rows: [f64; 3],
    columns: [f64; 3],
    pub nodes: [Sensitivity; 9],
}

impl Baseline {
    /// Between two images on `grid`.
    pub fn new(
        grid: &MapGrid,
        first: &PassGeometry,
        second: &PassGeometry,
        wavelength: f64,
    ) -> Result<Self> {
        let expected = PassGeometry::places(grid.rows, grid.columns);
        for pass in [first, second] {
            if pass.nodes.map(|n| (n.row, n.column)) != expected {
                return Err(error("the antenna positions do not belong to this grid"));
            }
        }
        if grid.rows < 3 || grid.columns < 3 {
            return Err(error("the images are too small for a baseline"));
        }
        let nodes = std::array::from_fn(|k| {
            let (a, b) = (&first.nodes[k], &second.nodes[k]);
            Sensitivity::at(place(grid, a), &a.state, &b.state, wavelength)
        });
        Ok(Self {
            rows: std::array::from_fn(|i| expected[3 * i].0 as f64),
            columns: std::array::from_fn(|i| expected[i].1 as f64),
            nodes,
        })
    }

    pub fn middle(&self) -> Sensitivity {
        self.nodes[4]
    }

    /// A quantity at `row`, `column` of the images, by parabolas through the nodes.
    pub fn at(&self, row: f64, column: f64, quantity: impl Fn(&Sensitivity) -> f64) -> f64 {
        let (down, across) = (weights(&self.rows, row), weights(&self.columns, column));
        let terms = (0..9).map(|k| down[k / 3] * across[k % 3] * quantity(&self.nodes[k]));
        terms.sum()
    }

    /// [`Sensitivity::per_metre`] for each of the cells of `looks` pixels.
    pub fn per_metre(&self, grid: &MapGrid, looks: (usize, usize)) -> Vec<f32> {
        let cells = grid.multilooked(looks);
        let middle = |i: usize, n: usize| i as f64 * n as f64 + 0.5 * (n as f64 - 1.0);
        (0..cells.rows * cells.columns)
            .into_par_iter()
            .map(|i| {
                let (row, column) = (i / cells.columns, i % cells.columns);
                let (y, x) = (middle(row, looks.0), middle(column, looks.1));
                self.at(y, x, |s| s.per_metre) as f32
            })
            .collect()
    }
}

/// Position of the pixel of a node.
fn place(grid: &MapGrid, node: &Node) -> Vec3 {
    WGS84.to_ecef(Geodetic::from_degrees(
        grid.latitude + node.row as f64 * grid.latitude_step,
        grid.longitude + node.column as f64 * grid.longitude_step,
        node.height,
    ))
}

/// Of the values at `nodes`, for the parabola through them at `x`.
fn weights(nodes: &[f64; 3], x: f64) -> [f64; 3] {
    std::array::from_fn(|i| {
        let others = (0..3).filter(|&j| j != i);
        others
            .map(|j| (x - nodes[j]) / (nodes[i] - nodes[j]))
            .product()
    })
}

/// Displacement of the ground towards the radar by the tide of the solid Earth, m, at the
/// nodes of an image on `grid` with this `epoch`.
pub fn tide_towards_radar(grid: &MapGrid, pass: &PassGeometry, epoch: UtcTime) -> [f64; 9] {
    pass.nodes.map(|node| {
        let x = place(grid, &node);
        let towards = (node.state.position - x).normalized();
        crate::tides::displacement(x, epoch.plus(node.state.time)).dot(towards)
    })
}

/// Values at the nodes, for each of the cells of `looks` pixels.
pub fn between_nodes(grid: &MapGrid, values: &[f64; 9], looks: (usize, usize)) -> Vec<f32> {
    let places = PassGeometry::places(grid.rows, grid.columns);
    let rows = std::array::from_fn(|i| places[3 * i].0 as f64);
    let columns = std::array::from_fn(|i| places[i].1 as f64);
    let cells = grid.multilooked(looks);
    let middle = |i: usize, n: usize| i as f64 * n as f64 + 0.5 * (n as f64 - 1.0);
    (0..cells.rows * cells.columns)
        .map(|i| {
            let down = weights(&rows, middle(i / cells.columns, looks.0));
            let across = weights(&columns, middle(i % cells.columns, looks.1));
            let terms = (0..9).map(|k| down[k / 3] * across[k % 3] * values[k]);
            terms.sum::<f64>() as f32
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Interferogram

/// `Σ s₁ s₂*` over cells of pixels.
#[derive(Debug, Clone, PartialEq)]
pub struct Interferogram {
    pub grid: MapGrid,
    /// Zero where fewer than half of the pixels of the cell are in both images.
    pub cross: Vec<Complex32>,
    /// `|Σ s₁ s₂*| / √(Σ|s₁|² Σ|s₂|²)`. With few looks it is too high where the images do not
    /// agree: about `√(π / 4N)` for `N` independent looks and no coherence at all.
    pub coherence: Vec<f32>,
    /// `√(Σ|s₁|² Σ|s₂|²)` per pixel: a power, the geometric mean of both.
    pub power: Vec<f32>,
}

impl Interferogram {
    /// From two images of the same size, in cells of `looks` rows and columns. Pixels are
    /// left out where either image is zero or was seen for less than `least` of the beam.
    ///
    /// # Panics
    /// If the images differ in size, or `looks` is zero.
    pub fn new(
        first: &Product,
        second: &Product,
        looks: (usize, usize),
        least: f32,
    ) -> Result<Self> {
        assert_eq!((first.rows, first.columns), (second.rows, second.columns));
        assert!(looks.0 > 0 && looks.1 > 0);
        let whole = MapGrid::of(&first.description)?;
        let grid = whole.multilooked(looks);
        if grid.rows == 0 || grid.columns == 0 {
            return Err(error("the images are smaller than one cell of looks"));
        }
        let cells: Vec<(Complex32, f32, f32)> = (0..grid.rows * grid.columns)
            .into_par_iter()
            .map(|cell| {
                let (row, column) = (cell / grid.columns * looks.0, cell % grid.columns * looks.1);
                let mut cross = Complex64::ZERO;
                let (mut p, mut q, mut n) = (0.0, 0.0, 0);
                for r in row..row + looks.0 {
                    let start = r * whole.columns + column;
                    for i in start..start + looks.1 {
                        let (a, b) = (first.image[i], second.image[i]);
                        let covered = first.coverage[i].min(second.coverage[i]) >= least;
                        let (x, y) = (f64::from(a.norm_sqr()), f64::from(b.norm_sqr()));
                        if covered && x > 0.0 && y > 0.0 {
                            let (a, b) = (
                                Complex64::new(a.re.into(), a.im.into()),
                                Complex64::new(b.re.into(), b.im.into()),
                            );
                            cross += a * b.conj();
                            p += x;
                            q += y;
                            n += 1;
                        }
                    }
                }
                if 2 * n < looks.0 * looks.1 {
                    return (Complex32::ZERO, 0.0, 0.0);
                }
                let power = (p * q).sqrt();
                let n = n as f64;
                (
                    Complex32::new((cross.re / n) as f32, (cross.im / n) as f32),
                    (cross.norm() / power) as f32,
                    (power / n) as f32,
                )
            })
            .collect();
        Ok(Self {
            grid,
            cross: cells.iter().map(|c| c.0).collect(),
            coherence: cells.iter().map(|c| c.1).collect(),
            power: cells.iter().map(|c| c.2).collect(),
        })
    }

    /// Rad; NaN where there is no data.
    pub fn phase(&self) -> Vec<f32> {
        let phase = |v: &Complex32| {
            if v.norm_sqr() > 0.0 {
                v.arg()
            } else {
                f32::NAN
            }
        };
        self.cross.iter().map(phase).collect()
    }

    /// Takes `phase`, rad for each cell, off.
    pub fn subtract(&mut self, phase: impl Fn(usize) -> f64 + Sync) {
        self.cross.par_iter_mut().enumerate().for_each(|(i, v)| {
            let turn = Complex64::cis(-phase(i));
            *v *= Complex32::new(turn.re as f32, turn.im as f32);
        });
    }

    /// The phase weighted by the coherence, for ramps and filters. Weighted by the power, few
    /// bright cells would decide.
    fn phasors(&self) -> Vec<Complex64> {
        let pairs = self.cross.iter().zip(&self.coherence);
        pairs
            .map(|(v, &c)| match v.norm() {
                0.0 => Complex64::ZERO,
                n => Complex64::new(v.re.into(), v.im.into()) * f64::from(c / n),
            })
            .collect()
    }

    /// The plane that fits the phase best: where the sum of all phasors, weighted by their
    /// coherence above `least`, is largest once it is taken off. Deformation and errors of
    /// heights in a smaller part of the image hardly change it, but an extended signal goes
    /// into it as well: whatever looks like a ramp is one.
    pub fn ramp(&self, least: f32) -> Ramp {
        let (rows, columns) = (self.grid.rows, self.grid.columns);
        let mut phasors = self.phasors();
        for (v, &c) in phasors.iter_mut().zip(&self.coherence) {
            if c < least {
                *v = Complex64::ZERO;
            }
        }
        let n = (2 * rows.max(columns)).next_power_of_two().clamp(64, 2048);
        // Cells further than that from the start are left out of the first guess.
        let mut spectrum = vec![Complex64::ZERO; n * n];
        for row in 0..rows.min(n) {
            for column in 0..columns.min(n) {
                spectrum[row * n + column] = phasors[row * columns + column];
            }
        }
        let fft = FftPlanner::new().plan_fft_forward(n);
        spectrum.par_chunks_mut(n).for_each(|r| fft.process(r));
        let mut turned: Vec<Complex64> = (0..n * n)
            .into_par_iter()
            .map(|i| spectrum[i % n * n + i / n])
            .collect();
        turned.par_chunks_mut(n).for_each(|r| fft.process(r));
        let best = (0..n * n)
            .max_by(|&i, &j| turned[i].norm_sqr().total_cmp(&turned[j].norm_sqr()))
            .expect("is not empty");
        let signed = |i: usize| {
            if i < n / 2 {
                i as f64
            } else {
                i as f64 - n as f64
            }
        };
        let step = TAU / n as f64;
        let (mut y, mut x) = (signed(best % n) * step, signed(best / n) * step);
        let sum = |y: f64, x: f64| -> Complex64 {
            let across: Vec<Complex64> = (0..columns)
                .map(|c| Complex64::cis(-x * c as f64))
                .collect();
            (0..rows)
                .into_par_iter()
                .map(|r| {
                    let row = &phasors[r * columns..][..columns];
                    let sum: Complex64 = row.iter().zip(&across).map(|(v, a)| v * a).sum();
                    sum * Complex64::cis(-y * r as f64)
                })
                .sum()
        };
        // Parabolas along both axes, on ever finer scales.
        let mut width = 0.5 * step;
        let mut top = sum(y, x).norm();
        for _ in 0..12 {
            let vertex = |before: f64, after: f64| {
                let curvature = before - 2.0 * top + after;
                if curvature < 0.0 {
                    (0.5 * (before - after) / curvature).clamp(-1.0, 1.0) * width
                } else {
                    0.0
                }
            };
            let dy = vertex(sum(y - width, x).norm(), sum(y + width, x).norm());
            let dx = vertex(sum(y, x - width).norm(), sum(y, x + width).norm());
            let moved = sum(y + dy, x + dx).norm();
            if moved >= top {
                (y, x, top) = (y + dy, x + dx, moved);
            }
            width *= 0.6;
        }
        Ramp {
            constant: sum(y, x).arg(),
            per_row: y,
            per_column: x,
        }
    }

    /// Smooths the phase by the filter of Goldstein and Werner (Geophys. Res. Lett. 25, 1998):
    /// spectra of overlapping patches of 32 x 32 cells are multiplied by their own smoothed
    /// magnitude to the power of `alpha`, from 0 for no filter to 1. The coherence stays that
    /// before the filter, which no longer describes the noise left. Detail smaller than the
    /// fringes of a patch is lost, and noise can turn into false fringes.
    pub fn filter(&mut self, alpha: f64) {
        const N: usize = 32;
        const STEP: usize = 8;
        if alpha <= 0.0 {
            return;
        }
        let (rows, columns) = (self.grid.rows as i64, self.grid.columns as i64);
        let phasors = self.phasors();
        let mut planner = FftPlanner::new();
        let (forward, inverse) = (planner.plan_fft_forward(N), planner.plan_fft_inverse(N));
        let transform = |patch: &mut Vec<Complex64>, fft: &dyn rustfft::Fft<f64>| {
            for _ in 0..2 {
                fft.process(patch);
                *patch = (0..N * N).map(|i| patch[i % N * N + i / N]).collect();
            }
        };
        let starts = |n: i64| {
            let first = STEP as i64 - N as i64;
            (first..n).step_by(STEP).collect::<Vec<i64>>()
        };
        let tent = |i: usize| 1.0 - ((i as f64 + 0.5) / N as f64 * 2.0 - 1.0).abs();
        let bands: Vec<(i64, Vec<Complex64>)> = starts(rows)
            .into_par_iter()
            .map(|top| {
                let mut band = vec![Complex64::ZERO; N * columns as usize];
                for left in starts(columns) {
                    let inside = |i: usize| {
                        let (r, c) = (top + (i / N) as i64, left + (i % N) as i64);
                        let within = (0..rows).contains(&r) && (0..columns).contains(&c);
                        within.then_some((r * columns + c) as usize)
                    };
                    let mut patch: Vec<Complex64> = (0..N * N)
                        .map(|i| inside(i).map_or(Complex64::ZERO, |k| phasors[k]))
                        .collect();
                    transform(&mut patch, &*forward);
                    let size: Vec<f64> = patch.iter().map(|v| v.norm()).collect();
                    let smooth = |i: usize| -> f64 {
                        let near = |k: usize, d: usize| (k + N + d - 1) % N;
                        let cells = (0..9).map(|d| near(i / N, d / 3) * N + near(i % N, d % 3));
                        cells.map(|k| size[k]).sum::<f64>() / 9.0
                    };
                    let smoothed: Vec<f64> = (0..N * N).map(smooth).collect();
                    let top = smoothed.iter().copied().fold(0.0, f64::max);
                    if top == 0.0 {
                        continue;
                    }
                    for (v, s) in patch.iter_mut().zip(&smoothed) {
                        *v *= (s / top).powf(alpha);
                    }
                    transform(&mut patch, &*inverse);
                    for (i, v) in patch.iter().enumerate() {
                        let c = left + (i % N) as i64;
                        if (0..columns).contains(&c) {
                            band[i / N * columns as usize + c as usize] +=
                                v * tent(i / N) * tent(i % N);
                        }
                    }
                }
                (top, band)
            })
            .collect();
        let mut sum = vec![Complex64::ZERO; phasors.len()];
        for (top, band) in bands {
            for (i, v) in band.iter().enumerate() {
                let row = top + i as i64 / columns;
                if (0..rows).contains(&row) {
                    sum[(row * columns) as usize + i % columns as usize] += v;
                }
            }
        }
        for (v, filtered) in self.cross.iter_mut().zip(sum) {
            // Magnitudes stay.
            let (size, new) = (v.norm(), filtered.norm());
            if size > 0.0 && new > 0.0 {
                let turned = filtered * (f64::from(size) / new);
                *v = Complex32::new(turned.re as f32, turned.im as f32);
            }
        }
    }
}

/// A plane of phase over the cells of an interferogram, rad.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Ramp {
    pub constant: f64,
    pub per_row: f64,
    pub per_column: f64,
}

impl Ramp {
    /// At cell number `i` of an image with so many columns.
    pub fn at(&self, i: usize, columns: usize) -> f64 {
        let (row, column) = ((i / columns) as f64, (i % columns) as f64);
        self.constant + self.per_row * row + self.per_column * column
    }
}

/// Mean and spread of a phase, for reports, over cells of at least `least` coherence: the
/// direction of the sum of all phasors, and the standard deviation about it. `None` if
/// there are no such cells.
pub fn phase_statistics(phase: &[f32], coherence: &[f32], least: f32) -> Option<(f64, f64)> {
    let good = || {
        let pairs = phase.iter().zip(coherence);
        pairs.filter(|(p, c)| p.is_finite() && **c >= least)
    };
    let sum: Complex64 = good().map(|(&p, _)| Complex64::cis(p.into())).sum();
    let count = good().count();
    let mean = sum.arg();
    let squares: f64 = good()
        .map(|(&p, _)| wrap(f64::from(p) - mean).powi(2))
        .sum();
    (count > 0).then(|| (mean, (squares / count as f64).sqrt()))
}

// ---------------------------------------------------------------------------
// Offsets

/// How far the second image is displaced from the first, pixels, over some chips.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Displacement {
    /// Mean and standard deviation.
    pub rows: (f64, f64),
    pub columns: (f64, f64),
    pub median: (f64, f64),
    pub correlation: f64,
    /// Chips used, and looked at.
    pub chips: usize,
    pub tried: usize,
}

/// Correlates the magnitudes of chips of `n` x `n` pixels, a power of two, at up to about
/// `most` places. Chips with a correlation below 0.1, which independent speckle does not
/// reach at `n` = 128, are left out. `None` if that is all.
pub fn displacement(
    first: &Product,
    second: &Product,
    n: usize,
    most: usize,
) -> Option<Displacement> {
    const LEAST: f64 = 0.1;
    let (down, across) = (first.rows / n, first.columns / n);
    let all = down * across;
    let step = all.div_ceil(most.max(1)).max(1);
    let chips: Vec<usize> = (0..all).step_by(step).collect();
    let tried = chips.len();
    let found: Vec<_> = chips
        .into_iter()
        .filter_map(|k| {
            let (row, column) = (k / across * n, k % across * n);
            let cut = |image: &[Complex32]| -> Vec<Complex32> {
                let rows = (row..row + n).map(|r| &image[r * first.columns + column..][..n]);
                rows.flatten().copied().collect()
            };
            let (mut a, mut b) = (cut(&first.image), cut(&second.image));
            if a.iter().all(|v| v.norm_sqr() == 0.0) || b.iter().all(|v| v.norm_sqr() == 0.0) {
                return None;
            }
            // The spectra of images on the ground are anywhere, as their carrier is aliased.
            // For magnitudes between the pixels they have to be in the middle.
            let lag = |d: usize, last: bool| -> f64 {
                let pairs = (0..n * n - d).filter(|i| !last || i % n + 1 < n);
                let sum: Complex64 = pairs
                    .map(|i| {
                        let v = a[i + d] * a[i].conj();
                        Complex64::new(v.re.into(), v.im.into())
                    })
                    .sum();
                sum.arg()
            };
            let carrier = (lag(n, false), lag(1, true));
            for (i, (a, b)) in a.iter_mut().zip(&mut b).enumerate() {
                let phase = carrier.0 * (i / n) as f64 + carrier.1 * (i % n) as f64;
                let turn = Complex64::cis(-phase);
                let turn = Complex32::new(turn.re as f32, turn.im as f32);
                (*a, *b) = (*a * turn, *b * turn);
            }
            let (a, b) = (View::new(&a, n), View::new(&b, n));
            let o = offset(b, a, (0, 0), n, 0.0, Correlate::Magnitudes);
            (o.correlation >= LEAST).then_some(o)
        })
        .collect();
    if found.is_empty() {
        return None;
    }
    let count = found.len() as f64;
    let statistics = |values: Vec<f64>| {
        let mean = values.iter().sum::<f64>() / count;
        let squares: f64 = values.iter().map(|v| (v - mean).powi(2)).sum();
        (mean, (squares / count).sqrt())
    };
    let median = |mut values: Vec<f64>| {
        values.sort_unstable_by(f64::total_cmp);
        values[values.len() / 2]
    };
    let rows = || found.iter().map(|o| o.rows).collect::<Vec<f64>>();
    let columns = || found.iter().map(|o| o.columns).collect::<Vec<f64>>();
    Some(Displacement {
        rows: statistics(rows()),
        columns: statistics(columns()),
        median: (median(rows()), median(columns())),
        correlation: found.iter().map(|o| o.correlation).sum::<f64>() / count,
        chips: found.len(),
        tried,
    })
}

/// A displacement on the ground by rows and columns of `grid`, as metres along the track and
/// in slant range, seen by the middle node of `pass`.
pub fn along_and_range(grid: &MapGrid, pass: &PassGeometry, rows: f64, columns: f64) -> (f64, f64) {
    let node = &pass.nodes[4];
    let x = place(grid, node);
    let row = Node {
        row: node.row + 1,
        ..*node
    };
    let column = Node {
        column: node.column + 1,
        ..*node
    };
    let moved = (place(grid, &row) - x) * rows + (place(grid, &column) - x) * columns;
    let up = WGS84.to_geodetic(x).up();
    let v = node.state.velocity;
    let ahead = (v - up * v.dot(up)).normalized();
    // Range at zero Doppler: the line of sight without its part along the track.
    let u = (x - node.state.position).normalized();
    let ahead_path = v.normalized();
    let u = (u - ahead_path * u.dot(ahead_path)).normalized();
    (moved.dot(ahead), moved.dot(u))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn description() -> Description {
        let grid = MapGrid {
            latitude: 35.7,
            longitude: 139.7,
            latitude_step: -1e-4,
            longitude_step: 2e-4,
            rows: 80,
            columns: 120,
        };
        let mut d = Description::default();
        grid.describe(&mut d);
        d.set("phase", GEOGRAPHIC_PHASE);
        d.set("wavelength", 0.24);
        d.set("channel", "A/HH");
        d.set("troposphere", true);
        d
    }

    fn product(value: impl Fn(usize, usize) -> Complex32) -> Product {
        let description = description();
        let (rows, columns) = (80, 120);
        Product {
            rows,
            columns,
            image: (0..rows * columns)
                .map(|i| value(i / columns, i % columns))
                .collect(),
            coverage: vec![1.0; rows * columns],
            description,
        }
    }

    #[test]
    fn unlike_images_are_refused() {
        let a = description();
        assert_eq!(
            check_compatible(&a, &a, false).unwrap(),
            Vec::<String>::new()
        );
        for (key, value) in [
            ("first_latitude", "35.70001"),
            ("rows", "81"),
            ("wavelength", "0.2"),
        ] {
            let mut b = a.clone();
            b.set(key, value);
            let e = check_compatible(&a, &b, true).unwrap_err();
            assert!(e.to_string().contains(key), "{e}");
        }
        let mut b = a.clone();
        b.set("troposphere", false);
        assert!(check_compatible(&a, &b, false).is_err());
        assert_eq!(check_compatible(&a, &b, true).unwrap().len(), 1);
        // The files for the ionosphere are those of the day.
        let (mut b, mut c) = (a.clone(), a.clone());
        b.set("ionosphere", "TEC file 1");
        c.set("ionosphere", "TEC file 2");
        assert!(check_compatible(&b, &c, false).unwrap().is_empty());
        assert!(check_compatible(&a, &c, false).is_err());
        b.set(
            "grid",
            "radar, zero-Doppler time by slant range, as the RSLC",
        );
        let e = check_compatible(&b, &b, true).unwrap_err();
        assert!(e.to_string().contains("geographic"), "{e}");
    }

    #[test]
    fn time_comes_from_the_name_of_old_products() {
        let mut d = Description::default();
        assert!(sensing_time(&d).is_err());
        d.set(
            "input",
            "NISAR_L0_PR_RRSD_037_139_A_156S_20261208T195623_20261208T195739_P05036_F_J_001.h5",
        );
        assert_eq!(
            sensing_time(&d).unwrap(),
            "2026-12-08T19:56:23".parse().unwrap()
        );
        d.set("sensing_time", "2026-12-08T19:56:48.5");
        assert_eq!(
            sensing_time(&d).unwrap(),
            "2026-12-08T19:56:48.5".parse().unwrap()
        );
    }

    #[test]
    fn geometry_survives_the_description() {
        let places = PassGeometry::places(80, 120);
        assert_eq!(
            (places[0], places[4], places[8]),
            ((0, 0), (39, 59), (79, 119))
        );
        let pass = PassGeometry {
            nodes: places.map(|(row, column)| Node {
                row,
                column,
                height: 12.5,
                state: StateVector {
                    time: 71_783.25,
                    position: Vec3::new(-3e6 + row as f64, 4e6, 5e6 + column as f64),
                    velocity: Vec3::new(1.0, -7000.5, 2500.25),
                },
            }),
        };
        let mut d = description();
        assert_eq!(PassGeometry::of(&d), None);
        d.set(ANTENNA, pass.to_text());
        assert_eq!(PassGeometry::of(&d), Some(pass));
        d.set(ANTENNA, "1 2 3 ; 4");
        assert_eq!(PassGeometry::of(&d), None);
    }

    #[test]
    fn identical_images_have_coherence_one_and_a_ramp_comes_off() {
        let noise = |r: usize, c: usize| {
            let t = (r * 131 + c) as f64 * 0.618_033_988_7 * 7919.0;
            Complex64::from_polar(0.5 + t.fract(), TAU * (t * 3.7).fract())
        };
        let single = |v: Complex64| Complex32::new(v.re as f32, v.im as f32);
        let a = product(|r, c| single(noise(r, c)));
        let i = Interferogram::new(&a, &a, (4, 5), 0.0).unwrap();
        assert_eq!((i.grid.rows, i.grid.columns), (20, 24));
        assert!((i.grid.latitude - (35.7 - 1.5e-4)).abs() < 1e-12);
        assert!(i.coherence.iter().all(|c| (c - 1.0).abs() < 1e-6));
        assert!(i.phase().iter().all(|p| p.abs() < 1e-6));

        let plane = |r: usize, c: usize| 0.4 - 0.11 * r as f64 + 0.07 * c as f64;
        let b = product(|r, c| single(noise(r, c) * Complex64::cis(-plane(r, c))));
        let mut i = Interferogram::new(&a, &b, (4, 5), 0.0).unwrap();
        let ramp = i.ramp(0.5);
        println!("{ramp:?}");
        assert!((ramp.per_row + 0.44).abs() < 2e-3 && (ramp.per_column - 0.35).abs() < 2e-3);
        i.subtract(|k| ramp.at(k, 24));
        let (mean, spread) = phase_statistics(&i.phase(), &i.coherence, 0.0).unwrap();
        assert!(mean.abs() < 0.02 && spread < 0.05, "{mean} {spread}");
    }

    #[test]
    fn filter_reduces_noise_and_keeps_fringes() {
        let grid = MapGrid::of(&description()).unwrap();
        let truth = |i: usize| 0.35 * (i % 120) as f64 + 0.1 * (i / 120) as f64;
        let mut i = Interferogram {
            grid,
            cross: (0..9600)
                .map(|i| {
                    let v = Complex64::cis(truth(i) + 0.7 * crate::repeat::normal(1, i)) * 3.0;
                    Complex32::new(v.re as f32, v.im as f32)
                })
                .collect(),
            coherence: vec![0.7; 9600],
            power: vec![4.0; 9600],
        };
        let spread = |i: &Interferogram| {
            let rest = i.phase();
            let rest: Vec<f32> = (rest.iter().enumerate())
                .map(|(k, &p)| wrap(f64::from(p) - truth(k)) as f32)
                .collect();
            phase_statistics(&rest, &i.coherence, 0.0).unwrap()
        };
        let before = spread(&i);
        i.filter(0.8);
        let after = spread(&i);
        println!("{before:?} {after:?}");
        assert!(after.0.abs() < 0.03 && after.1 < 0.35 * before.1);
        assert!((i.cross[500].norm() - 3.0).abs() < 1e-3);
    }

    /// Images of white noise limited to half of the band, at a carrier, one displaced by whole
    /// pixels.
    #[test]
    fn displacement_is_found() {
        let value = |r: usize, c: usize| {
            let mut sum = Complex32::ZERO;
            for (dr, dc) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                let k = ((r + dr) * 1009 + c + dc) as f64 * 0.618_033_988_7 * 7919.0;
                sum += Complex32::cis((TAU * (k * 7.3).fract()) as f32);
            }
            sum * Complex32::cis(2.5 * c as f32)
        };
        let (a, b) = (product(value), product(|r, c| value(r + 2, c + 1)));
        let d = displacement(&a, &b, 64, 100).unwrap();
        println!("{d:?}");
        assert!((d.median.0 + 2.0).abs() < 0.1 && (d.median.1 + 1.0).abs() < 0.1);
        let d = displacement(&a, &a, 64, 100).unwrap();
        assert!(d.rows.0.abs() < 1e-3 && d.columns.1 < 1e-3);
    }
}
