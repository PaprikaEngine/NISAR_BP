//! Simulator of repeated passes over one scene, to test interferometry from echoes to maps.
//!
//! [`RepeatOrbit`] is a circular orbit around the rotating Earth over the WGS84 ellipsoid, in
//! the Earth-fixed frame, that can be displaced by some hundred metres: one for each date.
//! [`focus_pass`] simulates range-compressed echoes of point scatterers from it, exactly timed,
//! back-projects them onto a geographic grid with a terrain model that need not be right, and
//! returns an image with the description `focus` would give it.
//!
//! The processing is the [`crate::bp_cpu`] of real data, but not all of [`focus`](crate): no
//! chirp, no gaps, no antenna, and the pulses are regular. The end-to-end test with those is
//! in `tests/l0b.rs`.

use std::f64::consts::PI;

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;

use crate::{
    aperture::{BackprojectionConfig, Beam, Normalisation},
    bp_cpu::backproject_with,
    data::{RangeAxis, RangeCompressedData},
    geolocation::{Heights, LookSide, time_at_sine},
    geometry::{SPEED_OF_LIGHT, Timing, Trajectory, Vec3},
    insar::{ANTENNA, GEOGRAPHIC_PHASE, MapGrid, Node, PassGeometry},
    interp::Interpolation,
    orbit::{Geodetic, Orbit, OrbitError, StateVector, WGS84},
    product::{Description, Product},
    rangecomp::upsample,
    scene::EARTH_ROTATION,
    sim::{PointTarget, RangeWindow},
    utc::UtcTime,
};

/// Radius and inertial speed of the orbit, m and m/s, and its inclination, rad.
const RADIUS: f64 = 7.118e6;
const SPEED: f64 = 7483.0;
const INCLINATION: f64 = 98.4 * PI / 180.0;
/// Seconds of orbit on either side of time zero.
const SPAN: i32 = 60;

/// One pass, northbound and looking left.
#[derive(Debug, Clone)]
pub struct RepeatOrbit {
    start: Vec3,
    heading: Vec3,
    radius: f64,
    orbit: Orbit,
}

impl RepeatOrbit {
    /// The satellite is over `latitude` (geocentric, degrees) at time zero. Its path is
    /// displaced by `right` and `up` metres there, and turned by `turn` rad around the
    /// vertical, which makes the displacement change along the track.
    pub fn new(latitude: f64, (right, up): (f64, f64), turn: f64) -> Self {
        let (sin_i, cos_i) = INCLINATION.sin_cos();
        let sin_u = latitude.to_radians().sin() / sin_i;
        let cos_u = (1.0 - sin_u * sin_u).sqrt();
        let (node, north) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, cos_i, sin_i));
        let start = node * cos_u + north * sin_u;
        let heading = north * cos_u - node * sin_u;
        let to_right = heading.cross(start);
        let angle = right / RADIUS;
        let start = start * angle.cos() + to_right * angle.sin();
        let to_right = heading.cross(start);
        let heading = heading * turn.cos() + to_right * turn.sin();
        let radius = RADIUS + up;
        let state = |time: f64| position_and_velocity(start, heading, radius, time);
        let vectors = (-SPAN..=SPAN).map(|t| state(t.into())).collect();
        let orbit = Orbit::new(vectors).expect("is in order");
        Self {
            start,
            heading,
            radius,
            orbit,
        }
    }

    pub fn orbit(&self) -> &Orbit {
        &self.orbit
    }

    /// The point on the ellipsoid seen at time zero at `look_angle` (rad) from the vertical, at
    /// zero Doppler to the left.
    pub fn ground(&self, look_angle: f64) -> Geodetic {
        let s = position_and_velocity(self.start, self.heading, self.radius, 0.0);
        let ahead = s.velocity.normalized();
        let down = -s.position;
        let down = (down - ahead * down.dot(ahead)).normalized();
        let sight = down * look_angle.cos() + ahead.cross(down) * look_angle.sin();
        let (mut near, mut far) = (700e3, 1100e3);
        for _ in 0..60 {
            let range = 0.5 * (near + far);
            if WGS84.to_geodetic(s.position + sight * range).height > 0.0 {
                near = range;
            } else {
                far = range;
            }
        }
        WGS84.to_geodetic(s.position + sight * near)
    }

    /// The path during `times`, in the rotating frame, not interpolated from state vectors.
    fn trajectory(&self, times: Vec<f64>) -> Trajectory {
        let at = |t| position_and_velocity(self.start, self.heading, self.radius, t).position;
        let spin = Vec3::new(0.0, 0.0, EARTH_ROTATION);
        Trajectory::from_path(times, at).with_frame_rotation(spin)
    }
}

fn position_and_velocity(start: Vec3, heading: Vec3, radius: f64, time: f64) -> StateVector {
    let rate = SPEED / radius;
    let (sin, cos) = (rate * time).sin_cos();
    let position = (start * cos + heading * sin) * radius;
    let velocity = (heading * cos - start * sin) * SPEED;
    let (sin, cos) = (EARTH_ROTATION * time).sin_cos();
    let turn = |v: Vec3| Vec3::new(cos * v.x + sin * v.y, cos * v.y - sin * v.x, v.z);
    let position = turn(position);
    let spin = Vec3::new(0.0, 0.0, EARTH_ROTATION);
    StateVector {
        time,
        position,
        velocity: turn(velocity) - spin.cross(position),
    }
}

/// Radar and processing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RepeatRadar {
    pub wavelength: f64,
    /// Of the range spectrum, Hz.
    pub bandwidth: f64,
    /// Along the orbit, m, as `--azimuth-resolution`.
    pub azimuth_resolution: f64,
    /// Direction of the middle of the beam ahead of broadside, rad.
    pub squint: f64,
    /// Standard deviation of real and imaginary part of the noise in each pixel of an image.
    pub noise: f64,
}

impl Default for RepeatRadar {
    /// NISAR's band A at 40 MHz.
    fn default() -> Self {
        Self {
            wavelength: SPEED_OF_LIGHT / 1239e6,
            bandwidth: 40e6,
            azimuth_resolution: 6.0,
            squint: 0.9 * PI / 180.0,
            noise: 0.0,
        }
    }
}

impl RepeatRadar {
    /// When the middle of the beam sees `x`, and the antenna then.
    pub fn beam_centre(&self, orbit: &Orbit, x: Vec3) -> Result<StateVector, OrbitError> {
        orbit.state(time_at_sine(orbit, x, self.squint.sin(), 0.0)?)
    }
}

/// Range response for a Hamming window, from a table, nothing beyond [`REACH`] cells.
struct Envelope(Vec<f32>);

const REACH: f64 = 12.0;
const FINE: f64 = 512.0;

impl Envelope {
    fn new() -> Self {
        let window = RangeWindow::RaisedCosine { alpha: 0.54 };
        let count = (REACH * FINE) as usize + 2;
        Self(
            (0..count)
                .map(|i| window.response(i as f64 / FINE) as f32)
                .collect(),
        )
    }

    fn at(&self, cells: f64) -> f32 {
        let place = cells.abs() * FINE;
        let i = place as usize;
        match self.0.get(i..i + 2) {
            Some(pair) => pair[0] + (place - i as f64) as f32 * (pair[1] - pair[0]),
            None => 0.0,
        }
    }
}

/// Normally distributed numbers that depend on `seed` and `i` only.
pub fn normal(seed: u64, i: usize) -> f64 {
    // Box and Muller, on SplitMix64.
    let uniform = |k: u64| {
        let mut x = (seed << 40 ^ i as u64).wrapping_mul(2).wrapping_add(k);
        x = x.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        x = (x ^ x >> 30).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        x = (x ^ x >> 27).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((x ^ x >> 31) as f64 + 1.0) / 1.844_674_407_370_955_3e19
    };
    (-2.0 * uniform(0).ln()).sqrt() * (2.0 * PI * uniform(1)).cos()
}

/// Simulates the echoes of `targets` during a pass and focuses them on `grid`, at the heights of
/// `model`. `delay` is that of the atmosphere for each place, m one way, which the processing
/// does not know. `time` is that of the pass; its noise depends on it.
///
/// An error if the orbit is too short.
pub fn focus_pass(
    pass: &RepeatOrbit,
    time: UtcTime,
    radar: &RepeatRadar,
    targets: &[PointTarget],
    delay: &(dyn Fn(Vec3) -> f64 + Sync),
    (grid, model): (&MapGrid, &dyn Heights),
) -> Result<Product, OrbitError> {
    let (wavelength, orbit) = (radar.wavelength, pass.orbit());
    let pixel = |row: usize, column: usize| {
        let latitude = grid.latitude + row as f64 * grid.latitude_step;
        let longitude = grid.longitude + column as f64 * grid.longitude_step;
        let height = model.height(latitude.to_radians(), longitude.to_radians());
        let x = WGS84.to_ecef(Geodetic::from_degrees(latitude, longitude, height));
        (x, height)
    };
    let places = PassGeometry::places(grid.rows, grid.columns);
    let mut nodes = Vec::new();
    for (row, column) in places {
        let (x, height) = pixel(row, column);
        let state = radar.beam_centre(orbit, x)?;
        nodes.push(Node {
            row,
            column,
            height,
            state,
        });
    }
    let nodes: [Node; 9] = nodes.try_into().expect("nine places");
    let width = wavelength / (2.0 * radar.azimuth_resolution);
    let middle = nodes[4].state;
    let (x, _) = pixel(nodes[4].row, nodes[4].column);
    let speed = middle.velocity.norm();
    // Seconds for the beam to pass over a point, and pulses to sample its Doppler band.
    let ground_speed = speed * x.norm() / middle.position.norm();
    let aperture = width * middle.position.distance(x) / ground_speed;
    let rate = 1.25 * speed / radar.azimuth_resolution;
    let times: Vec<f64> = nodes.iter().map(|n| n.state.time).collect();
    let first = times.iter().copied().fold(f64::MAX, f64::min) - 0.5 * aperture - 0.02;
    let last = times.iter().copied().fold(f64::MIN, f64::max) + 0.5 * aperture + 0.02;
    let count = ((last - first) * rate).ceil() as usize + 1;
    let pulses = (0..count).map(|i| first + i as f64 / rate).collect();
    let trajectory = pass.trajectory(pulses);

    let corners = nodes.map(|n| pixel(n.row, n.column).0);
    let spacing = SPEED_OF_LIGHT / (2.0 * 1.2 * radar.bandwidth);
    // Relief and the bistatic path are within the margin.
    let axis = RangeAxis::covering(trajectory.positions(), &corners, spacing, 60);
    let cells_per_metre = 2.0 * radar.bandwidth / SPEED_OF_LIGHT;
    let envelope = Envelope::new();
    let known: Vec<(PointTarget, f64)> = (targets.par_iter())
        .map(|&t| (t, delay(t.position)))
        .collect();
    let mut samples = vec![Complex32::ZERO; trajectory.len() * axis.len];
    let reach = 0.5 * width + 0.05 * width;
    samples
        .par_chunks_mut(axis.len)
        .enumerate()
        .for_each(|(n, pulse)| {
            let ahead = trajectory.velocity(n).normalized();
            let position = trajectory.positions()[n];
            for (target, delay) in &known {
                let sine = (target.position - position).normalized().dot(ahead);
                if (sine - radar.squint.sin()).abs() > reach {
                    continue;
                }
                let range = trajectory.two_way_range(n, target.position, Timing::LightTime) + delay;
                let echo = target.amplitude * Complex64::cis(-4.0 * PI * range / wavelength);
                let echo = Complex32::new(echo.re as f32, echo.im as f32);
                let near = axis.index(range - REACH / cells_per_metre).ceil().max(0.0) as usize;
                let far = axis.index(range + REACH / cells_per_metre).max(0.0) as usize;
                for (i, v) in pulse.iter_mut().enumerate().take(far + 1).skip(near) {
                    *v += echo * envelope.at((axis.range(i) - range) * cells_per_metre);
                }
            }
        });
    let data = RangeCompressedData::new(samples, axis, wavelength);
    let interpolation = Interpolation::DEFAULT;
    let data = upsample(&data, interpolation);
    let pixels: Vec<Vec3> = (0..grid.rows * grid.columns)
        .into_par_iter()
        .map(|i| pixel(i / grid.columns, i % grid.columns).0)
        .collect();
    let config = BackprojectionConfig {
        timing: Timing::LightTime,
        beam: Some(Beam {
            centre: radar.squint.sin(),
            width,
            window: RangeWindow::Rectangular,
        }),
        normalisation: Normalisation::Weights,
    };
    let image = backproject_with(
        &data,
        &trajectory,
        &pixels,
        &interpolation.kernel(),
        &config,
    );
    let seed = time.seconds_since("2000-01-01".parse().expect("is a time")) as u64;
    let image = image.iter().enumerate().map(|(i, v)| {
        let noise = Complex64::new(normal(seed, 2 * i), normal(seed, 2 * i + 1)) * radar.noise;
        let v = v + noise;
        Complex32::new(v.re as f32, v.im as f32)
    });

    let mut description = Description::default();
    grid.describe(&mut description);
    description.set("phase", GEOGRAPHIC_PHASE);
    description.set("input", "simulated by nisar_bp::repeat");
    description.set("channel", "A/HH");
    description.set("epoch", time);
    description.set("look_side", format!("{:?}", LookSide::Left));
    description.set("wavelength", wavelength);
    description.set("range_bandwidth", radar.bandwidth);
    description.set("azimuth_resolution", radar.azimuth_resolution);
    description.set("troposphere", false);
    description.set("sensing_time", time.plus(middle.time));
    description.set(ANTENNA, PassGeometry { nodes }.to_text());
    Ok(Product {
        rows: grid.rows,
        columns: grid.columns,
        image: image.collect(),
        coverage: vec![1.0; pixels.len()],
        description,
    })
}

/// A scene that changes from date to date, for a whole stack.
///
/// Hills, on which scatterers are spread at random like the ground of a natural scene. The
/// ground sinks in one place at a constant speed, and jumps in another. The terrain model is
/// too low in a third.
#[derive(Debug, Clone)]
pub struct Site {
    pub centre: Geodetic,
    /// Side of the square, m.
    pub size: f64,
    /// Places of the features from the centre, m east and north, and their radius, by the
    /// falling to 1/e of a Gaussian bell.
    pub bowl: (f64, f64, f64),
    pub step: (f64, f64, f64),
    /// Of a square with steep edges, half its side.
    pub block: (f64, f64, f64),
    /// Vertical, mm per year, and mm from [`Self::step_day`] on.
    pub bowl_speed: f64,
    pub step_height: f64,
    pub step_day: f64,
    /// Ground minus terrain model in the block, m.
    pub model_error: f64,
    /// Highest and lowest ground differ by about this, m.
    pub relief: f64,
}

impl Site {
    /// East and north of the centre, m.
    pub fn local(&self, latitude: f64, longitude: f64) -> (f64, f64) {
        let c = self.centre;
        (
            (longitude - c.longitude) * WGS84.semi_major * c.latitude.cos(),
            (latitude - c.latitude) * WGS84.semi_major * 0.998,
        )
    }

    fn geodetic(&self, east: f64, north: f64) -> Geodetic {
        let c = self.centre;
        Geodetic {
            latitude: c.latitude + north / (WGS84.semi_major * 0.998),
            longitude: c.longitude + east / (WGS84.semi_major * c.latitude.cos()),
            height: 0.0,
        }
    }

    /// Height of the ground, true or as the terrain model has it.
    pub fn height(&self, (east, north): (f64, f64), model: bool) -> f64 {
        let wave = |x: f64| (2.0 * PI * x / self.size).sin();
        let hills =
            wave(1.3 * east + 0.4 * north) + wave(0.7 * north - 0.9 * east + 0.2 * self.size);
        let error = if model {
            0.0
        } else {
            self.model_error(east, north)
        };
        20.0 + 0.25 * self.relief * (2.0 + hills) + error
    }

    /// Ground minus terrain model, m.
    pub fn model_error(&self, east: f64, north: f64) -> f64 {
        let (x, y, half) = self.block;
        let inside = (east - x).abs() < half && (north - y).abs() < half;
        if inside { self.model_error } else { 0.0 }
    }

    /// What the pixel at `(east, north)` shows: the place of the ground there, and its height over
    /// the pixel. `rise` is that of [`crate::insar::rise`], m east and north for each metre.
    /// Not to be asked at the edges of the block.
    pub fn seen(&self, (east, north): (f64, f64), rise: (f64, f64)) -> ((f64, f64), f64) {
        let model = self.height((east, north), true);
        let mut height = 0.0;
        for _ in 0..30 {
            let place = (east + rise.0 * height, north + rise.1 * height);
            height = self.height(place, false) - model;
        }
        ((east + rise.0 * height, north + rise.1 * height), height)
    }

    /// Upwards since day 0, mm.
    pub fn motion(&self, (east, north): (f64, f64), day: f64) -> f64 {
        let bell = |(x, y, r): (f64, f64, f64)| {
            (-((east - x).powi(2) + (north - y).powi(2)) / (r * r)).exp()
        };
        let step = if day >= self.step_day {
            self.step_height
        } else {
            0.0
        };
        self.bowl_speed * day / 365.25 * bell(self.bowl) + step * bell(self.step)
    }

    /// Grid of about `spacing` metres that covers the site less `margin` on each side.
    pub fn grid(&self, spacing: f64, margin: f64) -> MapGrid {
        let side = self.size - 2.0 * margin;
        let count = (side / spacing).floor() as usize + 1;
        let corner = self.geodetic(-0.5 * side, 0.5 * side);
        let next = self.geodetic(-0.5 * side + spacing, 0.5 * side - spacing);
        // Rounded, as grids are given in decimal degrees.
        let round = |v: f64| (v.to_degrees() * 1e9).round() * 1e-9;
        MapGrid {
            latitude: round(corner.latitude),
            longitude: round(corner.longitude),
            latitude_step: round(next.latitude - corner.latitude),
            longitude_step: round(next.longitude - corner.longitude),
            rows: count,
            columns: count,
        }
    }

    /// `count` scatterers with random amplitudes, as they are on `day`. The part `change` of
    /// the power of each is new on each `day`: decorrelation in time.
    pub fn scatterers(&self, count: usize, day: f64, change: f64) -> Vec<PointTarget> {
        let uniform = |k: usize, i: usize| {
            // The golden ratio and its like spread points evenly; shaken to avoid a lattice.
            let step = [0.754_877_666_246_693, 0.569_840_290_998_053][k];
            (i as f64 * step + 0.02 * normal(1 + k as u64, i)).rem_euclid(1.0)
        };
        let (old, new) = ((1.0 - change).sqrt(), change.sqrt());
        (0..count)
            .into_par_iter()
            .map(|i| {
                let east = (uniform(0, i) - 0.5) * self.size;
                let north = (uniform(1, i) - 0.5) * self.size;
                let mut g = self.geodetic(east, north);
                g.height =
                    self.height((east, north), false) + 1e-3 * self.motion((east, north), day);
                let complex =
                    |seed: u64| Complex64::new(normal(seed, 2 * i), normal(seed, 2 * i + 1));
                PointTarget {
                    position: WGS84.to_ecef(g),
                    amplitude: complex(3) * old + complex(100 + day as u64) * new,
                }
            })
            .collect()
    }
}

/// The terrain model of a [`Site`].
pub struct SiteModel<'a>(pub &'a Site);

impl Heights for SiteModel<'_> {
    fn height(&self, latitude: f64, longitude: f64) -> f64 {
        self.0.height(self.0.local(latitude, longitude), true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn displaced_orbits_are_where_they_should_be() {
        let at = |offset, turn| RepeatOrbit::new(35.0, offset, turn);
        let state = |o: &RepeatOrbit, t| o.orbit().state(t).unwrap();
        let (a, b) = (at((0.0, 0.0), 0.0), at((300.0, 40.0), 0.0));
        let (s, t) = (state(&a, 0.0), state(&b, 0.0));
        let away = t.position - s.position;
        assert!((away.dot(s.position.normalized()) - 40.0).abs() < 0.1);
        assert!((away.norm() - 300f64.hypot(40.0)).abs() < 0.1);
        // To the right, away from the ground looked at.
        let ground = WGS84.to_ecef(a.ground(0.6));
        assert!((ground - s.position).dot(away) < 0.0);
        // The orbit in state vectors is the path flown.
        let trajectory = a.trajectory(vec![1.234, 1.235]);
        let error = trajectory.positions()[0].distance(state(&a, 1.234).position);
        assert!(error < 1e-6, "{error}");
        // The path as `Trajectory` has it.
        let spin = Vec3::new(0.0, 0.0, EARTH_ROTATION);
        let circle = (RADIUS, SPEED);
        let same = Trajectory::rotating_frame_orbit(a.start, a.heading, circle, spin, 10.0, 21);
        let error = same.positions()[0].distance(state(&a, -1.0).position);
        assert!(error < 1e-6, "{error}");
    }

    #[test]
    fn random_numbers_are_normal() {
        let n = 20_000;
        let values: Vec<f64> = (0..n).map(|i| normal(7, i)).collect();
        let mean = values.iter().sum::<f64>() / n as f64;
        let variance = values.iter().map(|v| v * v).sum::<f64>() / n as f64;
        let next: f64 = values.windows(2).map(|w| w[0] * w[1]).sum::<f64>() / n as f64;
        println!("{mean} {variance} {next}");
        assert!(mean.abs() < 0.03 && (variance - 1.0).abs() < 0.04 && next.abs() < 0.03);
    }
}
