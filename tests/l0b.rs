//! The L0B reader on synthetic products, up to the focused point target.
//!
//! The files are written here, by the same understanding of the format as the
//! reader has. These tests therefore prove the plumbing (indexing, time bases,
//! units, decoding, gaps), *not* that the format was understood correctly. For
//! that see `tests/l0b_isce3.rs`, which reads files written by others.

use std::{
    f64::consts::PI,
    ops::Range,
    path::{Path, PathBuf},
};

use hdf5::{
    File, Group, H5Type,
    types::{FixedAscii, VarLenUnicode},
};
use nisar_bp::{
    analysis::{AxisResponse, CutSpec, IdealResponse, ResolutionCells, measure_point_target},
    ancillary::ChannelCalibration,
    antenna::{AntennaPattern, calibration_tone},
    bp_cpu::backproject,
    bp_vulkan::{VulkanBackprojector, VulkanConfig},
    compare::View,
    data::RangeAxis,
    focus::{
        Backend, Balance, Centroid, EMPIRICAL_BAND_B_DELAY, EchoCache, Focuser, GeographicGrid,
        Grid, RangeFilter, Settings, aligned_band_b_delay,
    },
    geolocation::{Attitude, ConstantHeight, time_at_sine},
    geometry::{SPEED_OF_LIGHT, Timing, Trajectory, Vec3},
    grid::{GroundPatch, LocalFrame, Surface},
    interp::SincInterpolator,
    ionosphere::{Ionosphere, Mapping, Profile, group_delay},
    l0b::{CalType, ChannelId, L0bError, L0bFile, LookSide, ReadOptions, SampleEncoding},
    orbit::{Orbit, StateVector, WGS84},
    params::RadarParams,
    rangecomp::{Chirp, ChirpDirection, RawData, ReceiveWindow, compress},
    raw_sim::{RawSimConfig, simulate_raw_with},
    reflectors::{Reflector, find, in_service, parse_reflectors},
    rfi::{Cleaning, Pulses, ToneRank},
    rslc::{DopplerTable, RadarGrid, RslcFile},
    sim::{AzimuthPattern, PointTarget, RangeWindow},
    survey::{Options, survey, survey_with_tide},
    utc::UtcTime,
    vulkan::VulkanError,
};
use num_complex::{Complex32, Complex64};

// ---------------------------------------------------------------------------
// Writer

const BAND: &str = "/science/LSAR";
const TX: &str = "/science/LSAR/RRSD/swaths/frequencyA/txH";
const RX: &str = "/science/LSAR/RRSD/swaths/frequencyA/txH/rxV";
const ORBIT: &str = "/science/LSAR/RRSD/lowRateTelemetry/orbit";
const HV: ChannelId = ChannelId {
    frequency: 'A',
    tx: 'H',
    rx: 'V',
};

/// Pulse times and orbit times count from different days.
const PULSE_EPOCH: &str = "seconds since 2026-12-24T00:00:00";
const ORBIT_EPOCH: &str = "seconds since 2026-12-23T00:00:00";
const DAY: f64 = 86_400.0;

#[derive(Debug, Clone, Copy, PartialEq)]
enum Encoding {
    /// 16-bit indices into a table, as in real products.
    Table,
    /// As in the text of the specification, and in simulated products.
    Single,
    Half,
}

#[derive(Clone, Copy, H5Type)]
#[repr(C)]
struct Indices {
    r: u16,
    i: u16,
}

#[derive(Clone, Copy, H5Type)]
#[repr(C)]
struct ComplexHalf {
    r: half::f16,
    i: half::f16,
}

/// Content of a product. Samples are as they should come out of the reader.
struct Product {
    raw: RawData,
    chirp: Chirp,
    times: Vec<f64>,
    orbit: Vec<StateVector>,
    encoding: Encoding,
    /// By which the samples have to be multiplied after decoding.
    phase_correction: Option<Vec<Complex32>>,
    /// First and last (exclusive) valid sample per sub-swath and pulse.
    valid: Vec<Vec<[u32; 2]>>,
    cal_type: Vec<u8>,
    pulse_valid: Option<Vec<bool>>,
}

/// Largest value the table holds.
const TABLE_MAX: f32 = 2.0;

/// A table that is, like the real one, neither linear nor in order of value:
/// the upper half holds the negative numbers, and steps grow with the value.
fn table() -> Vec<f32> {
    let value = |k: usize| TABLE_MAX * ((k as f32 + 0.5) / 32768.0).powf(1.5);
    let positive = (0..32768).map(value);
    positive.clone().chain(positive.map(|v| -v)).collect()
}

fn table_index(v: f32) -> u16 {
    let k = ((v.abs() / TABLE_MAX).powf(1.0 / 1.5) * 32768.0 - 0.5).round();
    let k = k.clamp(0.0, 32767.0) as u16;
    if v < 0.0 { k + 32768 } else { k }
}

fn put<T: H5Type>(group: &Group, name: &str, shape: &[usize], values: &[T]) {
    let data = group.new_dataset::<T>().shape(shape).create(name).unwrap();
    data.write_raw(values).unwrap();
}

fn put_scalar<T: H5Type>(group: &Group, name: &str, value: T) {
    let data = group.new_dataset::<T>().create(name).unwrap();
    data.write_scalar(&value).unwrap();
}

fn put_time(group: &Group, name: &str, values: &[f64], units: &str) {
    put(group, name, &[values.len()], values);
    let units = FixedAscii::<64>::from_ascii(units).unwrap();
    let data = group.dataset(name).unwrap();
    let attribute = data.new_attr::<FixedAscii<64>>().create("units").unwrap();
    attribute.write_scalar(&units).unwrap();
}

/// A file that is deleted at the end of the test.
struct TempFile(PathBuf);

impl TempFile {
    fn new(name: &str) -> Self {
        let name = format!("nisar-bp-{}-{name}.h5", std::process::id());
        Self(std::env::temp_dir().join(name))
    }
}

impl AsRef<Path> for TempFile {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn write(product: &Product, name: &str) -> TempFile {
    let path = TempFile::new(name);
    let file = File::create(&path).unwrap();
    let (n, window) = (product.raw.n_pulses(), *product.raw.window());
    let m = window.len;

    let identification = file
        .create_group(&format!("{BAND}/identification"))
        .unwrap();
    // One string of each kind.
    let left = FixedAscii::<8>::from_ascii("Left").unwrap();
    put_scalar(&identification, "lookDirection", left);
    let granule: VarLenUnicode = "synthetic".parse().unwrap();
    put_scalar(&identification, "granuleId", granule);

    let orbit = file.create_group(ORBIT).unwrap();
    let v = &product.orbit;
    let times: Vec<f64> = v.iter().map(|v| v.time + DAY).collect();
    put_time(&orbit, "time", &times, ORBIT_EPOCH);
    let flat = |f: fn(&StateVector) -> Vec3| -> Vec<f64> {
        v.iter().map(f).flat_map(|p| [p.x, p.y, p.z]).collect()
    };
    put(&orbit, "position", &[v.len(), 3], &flat(|v| v.position));
    put(&orbit, "velocity", &[v.len(), 3], &flat(|v| v.velocity));

    let tx = file.create_group(TX).unwrap();
    put_time(&tx, "UTCtime", &product.times, PULSE_EPOCH);
    let chirp = product.chirp;
    let spacing = SPEED_OF_LIGHT / (2.0 * window.sample_rate);
    // From the start of the pulse, not its centre.
    let start = SPEED_OF_LIGHT * (window.start + 0.5 * chirp.duration) / 2.0;
    let ranges: Vec<f64> = (0..m).map(|i| start + i as f64 * spacing).collect();
    put(&tx, "slantRange", &[m], &ranges);
    put_scalar(&tx, "slantRangeSpacing", spacing);
    let frequency = SPEED_OF_LIGHT / product.raw.wavelength();
    put_scalar(&tx, "centerFrequency", frequency);
    put_scalar(&tx, "rangeBandwidth", chirp.bandwidth);
    put_scalar(&tx, "chirpDuration", chirp.duration);
    put_scalar(&tx, "chirpSlope", chirp.rate());
    put_scalar(&tx, "numberOfSubSwaths", product.valid.len() as u8);
    for (i, valid) in product.valid.iter().enumerate() {
        let name = format!("validSamplesSubSwath{}", i + 1);
        put(&tx, &name, &[n, 2], valid.as_flattened());
    }
    put(&tx, "calType", &[n], &product.cal_type);

    let rx = file.create_group(RX).unwrap();
    if let Some(phases) = &product.phase_correction {
        put(&rx, "basebandPhaseCorrection", &[n], phases);
    }
    if let Some(valid) = &product.pulse_valid {
        put(&rx, "pulseHasValidSamples", &[n], valid);
    }
    let samples: Vec<Complex32> = (0..n)
        .flat_map(|p| {
            // Undo what the reader will do.
            let phase = product.phase_correction.as_ref().map(|c| c[p].conj());
            let phase = phase.unwrap_or(Complex32::ONE);
            product.raw.pulse(p).iter().map(move |v| v * phase)
        })
        .collect();
    fn samples_to<T: H5Type>(rx: &Group, shape: [usize; 2], values: &[T]) {
        let chunk = (shape[0].min(97), shape[1].min(101));
        let builder = rx.new_dataset::<T>().chunk(chunk).deflate(1);
        let data = builder.shape(shape).create("HV").unwrap();
        data.write_raw(values).unwrap();
    }
    match product.encoding {
        Encoding::Table => {
            put(&rx, "BFPQLUT", &[1 << 16], &table());
            let index = |v: &Complex32| Indices {
                r: table_index(v.re),
                i: table_index(v.im),
            };
            samples_to(&rx, [n, m], &samples.iter().map(index).collect::<Vec<_>>());
        }
        Encoding::Single => samples_to(&rx, [n, m], &samples),
        Encoding::Half => {
            let half = |v: &Complex32| ComplexHalf {
                r: half::f16::from_f32(v.re),
                i: half::f16::from_f32(v.im),
            };
            samples_to(&rx, [n, m], &samples.iter().map(half).collect::<Vec<_>>());
        }
    }
    path
}

// ---------------------------------------------------------------------------
// Scene

/// Middle of the aperture, s after the epoch of the pulse times.
const MIDDLE: f64 = 25_923.4;

/// Inclined circular orbit in the frame of the rotating Earth.
fn state(time: f64) -> StateVector {
    state_from(time, 0.7)
}

/// At the same latitude, but on the way south.
fn descending(time: f64) -> StateVector {
    state_from(time, PI - 0.7)
}

/// With an angle from the equator of `start` rad in the middle of the aperture.
fn state_from(time: f64, start: f64) -> StateVector {
    let (radius, rate, inclination) = (7.118e6, 1.0512e-3, 98.4f64.to_radians());
    let t = time - MIDDLE;
    let (sin_u, cos_u) = (rate * t + start).sin_cos();
    let (sin_i, cos_i) = inclination.sin_cos();
    let position = Vec3::new(cos_u, sin_u * cos_i, sin_u * sin_i) * radius;
    let velocity = Vec3::new(-sin_u, cos_u * cos_i, cos_u * sin_i) * (radius * rate);
    let earth_rate = 7.292_115e-5;
    let (sin, cos) = (earth_rate * t).sin_cos();
    let rotate = |v: Vec3| Vec3::new(cos * v.x + sin * v.y, cos * v.y - sin * v.x, v.z);
    let position = rotate(position);
    StateVector {
        time,
        position,
        velocity: rotate(velocity) - Vec3::new(0.0, 0.0, earth_rate).cross(position),
    }
}

/// Ground on the WGS84 ellipsoid, seen to the left at zero Doppler.
fn ground(state: fn(f64) -> StateVector, look_angle: f64) -> GroundPatch {
    let s = state(MIDDLE);
    let ahead = s.velocity.normalized();
    let down = -s.position;
    let down = (down - ahead * down.dot(ahead)).normalized();
    // Up x ahead is to the left.
    let left = ahead.cross(down);
    let line_of_sight = down * look_angle.cos() + left * look_angle.sin();
    let (mut near, mut far) = (700e3, 1100e3);
    for _ in 0..60 {
        let range = 0.5 * (near + far);
        let height = WGS84.to_geodetic(s.position + line_of_sight * range).height;
        if height > 0.0 {
            near = range;
        } else {
            far = range;
        }
    }
    let origin = s.position + line_of_sight * near;
    let up = WGS84.to_geodetic(origin).up();
    GroundPatch {
        frame: LocalFrame::new(origin, up, s.position, s.velocity),
        surface: Surface::Plane,
    }
}

const TARGET: (f64, f64) = (7.3, -11.9);
/// The tolerances of `range_compression.rs`.
const PEAK_TOL: f64 = 0.02; // m
const WIDTH_TOL: f64 = 0.01; // relative
const PSLR_TOL: f64 = 0.2; // dB
const ISLR_TOL: f64 = 0.2; // dB

/// Repeatable number in [0, 1).
fn noise(n: usize) -> f64 {
    ((n as f64 + 1.0) * 0.618_033_988_749_895 * 7919.0).fract()
}

struct Scene {
    product: Product,
    ground: GroundPatch,
    cells: ResolutionCells,
    along: CutSpec,
    cross: CutSpec,
}

/// A point target seen by `n` pulses at varying intervals.
fn scene(n: usize, direction: ChirpDirection, encoding: Encoding) -> Scene {
    scene_with(n, direction, encoding, Timing::StopAndGo)
}

fn scene_with(n: usize, direction: ChirpDirection, encoding: Encoding, timing: Timing) -> Scene {
    let chirp = Chirp {
        direction,
        ..Chirp::new(RadarParams::default().range_bandwidth)
    };
    scene_of(n, chirp, encoding, timing)
}

/// `chirp` has to have the default bandwidth.
fn scene_of(n: usize, chirp: Chirp, encoding: Encoding, timing: Timing) -> Scene {
    scene_from(state, n, chirp, encoding, timing)
}

fn scene_from(
    state: fn(f64) -> StateVector,
    n: usize,
    chirp: Chirp,
    encoding: Encoding,
    timing: Timing,
) -> Scene {
    let params = RadarParams::default();
    let ground = ground(state, params.look_angle);
    let mut time = MIDDLE - 0.5 * n as f64 / params.prf;
    let times: Vec<f64> = (0..n)
        .map(|i| {
            time += (1.0 + 0.1 * (noise(i) - 0.5)) / params.prf;
            time
        })
        .collect();
    let positions = times.iter().map(|&t| state(t).position).collect();
    let trajectory = Trajectory::new(times.clone(), positions);
    let (wavelength, bandwidth) = (params.wavelength(), params.range_bandwidth);
    let cells = ResolutionCells::new(&trajectory, &ground, TARGET, wavelength, bandwidth);
    let along = CutSpec::for_first_null(cells.along);
    let cross = CutSpec::for_first_null(cells.cross);

    let ends: Vec<Vec3> = along
        .extremes()
        .map(|a| ground.point(TARGET.0 + a, TARGET.1))
        .into_iter()
        .chain(
            cross
                .extremes()
                .map(|c| ground.point(TARGET.0, TARGET.1 + c)),
        )
        .collect();
    let margin = SincInterpolator::default().taps() + 16;
    let spacing = params.range_spacing();
    let axis = RangeAxis::covering(trajectory.positions(), &ends, spacing, margin);
    let sample_rate = SPEED_OF_LIGHT / (2.0 * spacing);
    let window = ReceiveWindow::for_axis(&axis, &chirp.replica(sample_rate));
    let config = RawSimConfig {
        wavelength,
        chirp,
        pattern: AzimuthPattern::Isotropic,
    };
    let target = PointTarget::unit(ground.point(TARGET.0, TARGET.1));
    let raw = simulate_raw_with(&trajectory, &[target], window, &config, timing);

    // A jump whenever the receive window would have moved.
    let phase = |i: usize| Complex32::cis((2.0 * PI * noise(i / 500)) as f32);
    let product = Product {
        valid: vec![vec![[0, raw.window().len as u32]; n]],
        cal_type: vec![0; n],
        pulse_valid: None,
        phase_correction: Some((0..n).map(phase).collect()),
        raw,
        chirp,
        times,
        // Spaced by 10 s, not centred on the aperture.
        orbit: (-3..=3)
            .map(|i| state(MIDDLE + 2.7 + 10.0 * f64::from(i)))
            .collect(),
        encoding,
    };
    Scene {
        product,
        ground,
        cells,
        along,
        cross,
    }
}

fn check_axis(label: &str, r: AxisResponse, position: f64, cell: f64) {
    let ideal = IdealResponse::of(RangeWindow::Rectangular);
    println!(
        "  {label}: peak error {:+.4} m, width {:+.3} %, PSLR {:.3} dB, ISLR {:.3} dB",
        r.peak - position,
        100.0 * (r.width / (ideal.width * cell) - 1.0),
        r.pslr_db,
        r.islr_db
    );
    assert!((r.peak - position).abs() < PEAK_TOL, "{label}: peak");
    let width = r.width / (ideal.width * cell);
    assert!((width - 1.0).abs() < WIDTH_TOL, "{label}: width");
    assert!((r.pslr_db - ideal.pslr_db).abs() < PSLR_TOL, "{label}");
    assert!((r.islr_db - ideal.islr_db).abs() < ISLR_TOL, "{label}");
}

// ---------------------------------------------------------------------------
// Tests

const PULSES: usize = 4800;

/// File to focused image, for all sample formats. Pulse intervals vary, the orbit
/// has another epoch than the pulses, and the baseband phase jumps.
#[test]
fn point_target_end_to_end() {
    for (name, direction, encoding) in [
        ("table", ChirpDirection::Up, Encoding::Table),
        ("table-down", ChirpDirection::Down, Encoding::Table),
        ("single", ChirpDirection::Up, Encoding::Single),
        ("half", ChirpDirection::Up, Encoding::Half),
    ] {
        let scene = scene(PULSES, direction, encoding);
        let path = write(&scene.product, name);
        let file = L0bFile::open(path.as_ref()).unwrap();
        let channel = file.channel(HV).unwrap();
        let orbit = file.orbit(channel.epoch()).unwrap();
        let block = channel
            .read(0..channel.n_pulses(), 0..channel.n_samples())
            .unwrap();
        // The simulator assumes stop-and-go, so there is no delay to add.
        let trajectory = orbit.trajectory(&block.times).unwrap();
        let error = trajectory
            .positions()
            .iter()
            .zip(&scene.product.times)
            .map(|(p, &t)| p.distance(state(t).position))
            .fold(0.0, f64::max);
        println!("{name}: position error {error:.1e} m");
        assert!(error < 1e-4);

        let chirp = channel.chirp().unwrap();
        assert_eq!(chirp.direction, direction);
        let replica = chirp.replica(channel.sample_rate());
        let data = compress(&block.raw, &replica, None).data;
        let positions = trajectory.positions();
        let r = measure_point_target(
            &data,
            positions,
            &scene.ground,
            TARGET,
            scene.along,
            scene.cross,
        )
        .unwrap();
        check_axis("along", r.along, TARGET.0, scene.cells.along);
        check_axis("cross", r.cross, TARGET.1, scene.cells.cross);

        let target = scene.ground.point(TARGET.0, TARGET.1);
        let interpolator = SincInterpolator::default();
        let peak = backproject(&data, positions, &[target], &interpolator)[0];
        let peak = peak / Complex64::from(positions.len() as f64);
        println!("  amplitude {:.5}, phase {:.1e}", peak.norm(), peak.arg());
        assert!((peak.norm() - 1.0).abs() < 5e-3);
        assert!(peak.arg().abs() < 5e-3);
    }
}

/// Transmit gaps, pulses without transmission and empty pulses, all filled with
/// strong nonsense, are left out and accounted for.
#[test]
fn gaps_and_empty_pulses_end_to_end() {
    const NONSENSE: Complex32 = Complex32::new(1.9, -1.9);
    let mut scene = scene(PULSES, ChirpDirection::Up, Encoding::Table);
    let p = &mut scene.product;
    let window = *p.raw.window();
    let m = window.len;
    let mut samples: Vec<Complex32> = (0..PULSES).flat_map(|n| p.raw.pulse(n).to_vec()).collect();
    let (mut first, mut second, mut mask) = (Vec::new(), Vec::new(), Vec::new());
    for n in 0..PULSES {
        let row = &mut samples[n * m..][..m];
        // Over two thirds of the pulses, a gap a quarter of the pulse long.
        let start = (noise(n + 50) * 1.5 * m as f64) as usize;
        let gap = start.min(m)..(start + 150).min(m);
        row[gap.clone()].fill(NONSENSE);
        first.push([0, gap.start as u32]);
        // An unused sub-swath, with the fill value of an unsigned integer.
        second.push(if gap.end == m {
            [u32::MAX, u32::MAX]
        } else {
            [gap.end as u32, u32::MAX]
        });
        p.cal_type[n] = match n % 100 {
            20 => 1,
            70 => 2,
            // A corrupted entry says nothing against the echo.
            90 => 255,
            _ => 0,
        };
        mask.push(n % 100 != 33);
        if matches!(n % 100, 20 | 70 | 33) {
            row.fill(NONSENSE);
        }
    }
    p.valid = vec![first, second];
    p.pulse_valid = Some(mask);
    p.raw = RawData::new(samples, window, p.raw.wavelength());

    let path = write(p, "gaps");
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();
    let block = channel.read(0..PULSES, 0..m).unwrap();
    let orbit = file.orbit(channel.epoch()).unwrap();
    let trajectory = orbit.trajectory(&block.times).unwrap();
    let positions = trajectory.positions();
    for n in [20, 70, 33] {
        assert_eq!(block.raw.invalid(n), std::slice::from_ref(&(0..m)));
    }

    let replica = channel.chirp().unwrap().replica(channel.sample_rate());
    let compressed = compress(&block.raw, &replica, None);
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let axis = *compressed.data.range_axis();
    let expected = (0..PULSES)
        .map(|n| {
            let i = axis.index(positions[n].distance(target)).round() as usize;
            f64::from(compressed.coverage(n)[i])
        })
        .sum::<f64>()
        / PULSES as f64;
    let interpolator = SincInterpolator::default();
    let peak = backproject(&compressed.data, positions, &[target], &interpolator)[0];
    let peak = peak / Complex64::from(PULSES as f64);
    let r = measure_point_target(
        &compressed.data,
        positions,
        &scene.ground,
        TARGET,
        scene.along,
        scene.cross,
    )
    .unwrap();
    println!(
        "amplitude {:.4}, by coverage {expected:.4}, phase {:.1e}, peak at {:+.4} m, {:+.4} m",
        peak.norm(),
        peak.arg(),
        r.along.peak - TARGET.0,
        r.cross.peak - TARGET.1
    );
    assert!((0.7..0.95).contains(&expected), "gaps must matter");
    assert!((peak.norm() - expected).abs() < 5e-3);
    assert!(peak.arg().abs() < 5e-3);
    assert!((r.along.peak - TARGET.0).abs() < PEAK_TOL);
    assert!((r.cross.peak - TARGET.1).abs() < PEAK_TOL);

    // Without the exclusions the nonsense is back.
    let options = ReadOptions {
        exclude_noise_only: false,
        ..ReadOptions::default()
    };
    let all = channel.read_with(20..21, 0..m, options).unwrap();
    assert_ne!(all.raw.invalid(0), std::slice::from_ref(&(0..m)));
    assert_eq!(channel.cal_types(20..21).unwrap().unwrap(), [CalType::Lna]);
}

fn small() -> Product {
    let mut product = scene(12, ChirpDirection::Up, Encoding::Table).product;
    let m = product.raw.window().len as u32;
    product.valid = vec![vec![[5, 300]; 12], vec![[400, m]; 12]];
    product
}

#[test]
fn metadata() {
    let product = small();
    let path = write(&product, "metadata");
    let file = L0bFile::open(path.as_ref()).unwrap();
    assert_eq!(file.channels().unwrap(), [HV]);
    assert_eq!(HV.to_string(), "A/HV");
    assert_eq!(file.look_side().unwrap(), LookSide::Left);
    assert_eq!(file.identification("granuleId").unwrap(), "synthetic");
    let channel = file.channel(HV).unwrap();
    let (window, chirp) = (*product.raw.window(), product.chirp);
    assert_eq!(channel.n_pulses(), 12);
    assert_eq!(channel.n_samples(), window.len);
    assert_eq!(channel.times(), product.times);
    assert_eq!(channel.epoch().to_string(), "2026-12-24T00:00:00.000000000");
    assert!((channel.sample_rate() / window.sample_rate - 1.0).abs() < 1e-12);
    let read = channel.chirp().unwrap();
    assert!((read.bandwidth / chirp.bandwidth - 1.0).abs() < 1e-12);
    assert_eq!(read.duration, chirp.duration);
    assert!(matches!(
        channel.encoding(),
        SampleEncoding::LookupTable(t) if t.len() == 1 << 16
    ));
    let intervals = channel.pulse_intervals().unwrap();
    assert!(intervals.min < intervals.mean && intervals.mean < intervals.max);
    assert_eq!(intervals.changes, 10);
    // Items this file does not have.
    assert_eq!(channel.nominal_prf().unwrap(), None);
    assert_eq!(channel.missing_pulses().unwrap(), None);
    assert_eq!(channel.receive_only().unwrap(), None);
    assert!(channel.chirp_waveform().unwrap().is_none());

    let orbit = file.orbit(channel.epoch()).unwrap();
    let expected = Orbit::new(product.orbit).unwrap();
    assert!((orbit.start() - expected.start()).abs() < 1e-9);
}

/// Makes the image of `path` one of band B whose `slantRange` starts too early, as in NISAR's
/// products (docs/band-b.md): the receive window opens at `openings`, in 40ths of a sample.
fn misplace_band_b(path: &Path, openings: &[u32], too_early: f64) {
    let file = File::open_rw(path).unwrap();
    let swaths = file.group("/science/LSAR/RRSD/swaths").unwrap();
    swaths.relink("frequencyA", "frequencyB").unwrap();
    let tx = swaths.group("frequencyB/txH").unwrap();
    let ranges = tx.dataset("slantRange").unwrap();
    let start = |r: &f64| r - too_early;
    let moved: Vec<f64> = ranges.read_raw().unwrap().iter().map(start).collect();
    ranges.write_raw(&moved).unwrap();
    let rate = SPEED_OF_LIGHT / (2.0 * (moved[1] - moved[0]));
    let rx = tx.group("rxV").unwrap();
    put_scalar(&rx, "sampleRateDBF", 40.0 * rate);
    // Two receivers, of which the first counts, and the parts of the time apart.
    let (rd, wd): (Vec<_>, Vec<_>) = openings.iter().map(|o| ([o - 7, 1], [7, 2])).unzip();
    put(&rx, "RD", &[openings.len(), 2], rd.as_flattened());
    put(&rx, "WD", &[openings.len(), 2], wd.as_flattened());
}

/// Band B in a product with the error of `slantRange` is where it would be without.
#[test]
fn band_b_with_a_wrong_start_is_aligned() {
    const BV: ChannelId = ChannelId {
        frequency: 'B',
        ..HV
    };
    let product = scene(PULSES, ChirpDirection::Up, Encoding::Single).product;
    let ground = ground(state, RadarParams::default().look_angle);
    let focus = |path: &Path, id, delay: &dyn Fn(&nisar_bp::l0b::Channel) -> Option<f64>| {
        let file = L0bFile::open(path).unwrap();
        let channel = file.channel(id).unwrap();
        let orbit = file.orbit(channel.epoch()).unwrap();
        let settings = Settings {
            troposphere: false,
            range_delay: delay(&channel),
            ..Settings::nisar(Centroid::Doppler(0.0))
        };
        let focuser = Focuser::new(&channel, &orbit, settings).unwrap();
        let pixels = (-8..=8)
            .map(|i| ground.point(0.0, 3.0 * f64::from(i)))
            .collect();
        let prepared = focuser.prepare(&mut EchoCache::new(None), pixels).unwrap();
        focuser.project(&Backend::Cpu, prepared).unwrap().image
    };

    let right = write(&product, "band-b-right");
    let expected = focus(right.as_ref(), HV, &|channel| {
        // Without the telemetry nothing is known.
        assert_eq!(channel.range_start_error().unwrap(), None);
        assert!(aligned_band_b_delay(channel).is_err());
        None
    });

    // The window opens 5 and 10 samples, the first two times 5 ticks later still.
    let openings: Vec<u32> = (0..PULSES)
        .map(|n| 1_407_390 + [205, 405, 0, 200][4 * n / PULSES])
        .collect();
    let spacing = SPEED_OF_LIGHT / (2.0 * product.raw.window().sample_rate);
    let error = 5.0 / 40.0 * spacing;
    let wrong = write(&product, "band-b-wrong");
    misplace_band_b(wrong.as_ref(), &openings, error);
    let aligned = focus(wrong.as_ref(), BV, &|channel| {
        let found = channel.range_start_error().unwrap().unwrap();
        assert!((found + error).abs() < 1e-9, "{found} for {error}");
        Some(aligned_band_b_delay(channel).unwrap() - EMPIRICAL_BAND_B_DELAY)
    });
    let untouched = focus(wrong.as_ref(), BV, &|_| None);
    let peak = expected.iter().map(|v| v.norm()).fold(0.0, f64::max);
    let difference = |image: &[Complex64]| {
        let pairs = image.iter().zip(&expected);
        pairs.map(|(a, b)| (a - b).norm()).fold(0.0, f64::max) / peak
    };
    assert!(difference(&aligned) < 1e-6, "{}", difference(&aligned));
    assert!(difference(&untouched) > 0.1);

    // Band A is refused, whatever the telemetry says.
    let file = File::open_rw(&wrong).unwrap();
    let swaths = file.group("/science/LSAR/RRSD/swaths").unwrap();
    swaths.relink("frequencyB", "frequencyA").unwrap();
    drop((swaths, file));
    let file = L0bFile::open(wrong.as_ref()).unwrap();
    assert!(aligned_band_b_delay(&file.channel(HV).unwrap()).is_err());
}

/// A block is the corresponding part of the whole, with the time axis shifted and
/// the gaps cut to it.
#[test]
fn blocks_are_parts_of_the_whole() {
    let product = small();
    let path = write(&product, "blocks");
    let channel = L0bFile::open(path.as_ref()).unwrap().channel(HV).unwrap();
    let m = channel.n_samples();
    let whole = channel.read(0..12, 0..m).unwrap();
    assert!((whole.raw.window().start - product.raw.window().start).abs() < 1e-15);
    assert!((whole.raw.wavelength() / product.raw.wavelength() - 1.0).abs() < 1e-14);
    for n in 0..12 {
        assert_eq!(whole.raw.invalid(n), [0..5, 300..400]);
        for (a, b) in whole.raw.pulse(n).iter().zip(product.raw.pulse(n)) {
            assert!((a - b).norm() < 2e-4, "{a} {b}");
        }
    }
    let part = channel.read(3..7, 250..450).unwrap();
    assert_eq!(part.times, whole.times[3..7]);
    assert_eq!(part.raw.n_pulses(), 4);
    let shift = part.raw.window().start - whole.raw.window().time(250);
    assert!(shift.abs() < 1e-15, "{shift}");
    for n in 0..4 {
        assert_eq!(part.raw.pulse(n), &whole.raw.pulse(n + 3)[250..450]);
        assert_eq!(part.raw.invalid(n), std::slice::from_ref(&(50..150)));
    }

    // Requests that make no sense.
    let requests: [(Range<usize>, Range<usize>); 4] =
        [(0..13, 0..m), (0..12, 0..m + 1), (3..3, 0..m), (0..1, 9..9)];
    for (pulses, samples) in requests {
        let error = channel.read(pulses, samples).unwrap_err();
        assert!(matches!(error, L0bError::Request(_)), "{error}");
    }
}

/// Samples that decode to NaN are invalid.
#[test]
fn not_a_number_is_invalid() {
    let mut product = small();
    product.encoding = Encoding::Single;
    let window = *product.raw.window();
    let mut samples: Vec<_> = (0..12)
        .flat_map(|n| product.raw.pulse(n).to_vec())
        .collect();
    samples[20..24].fill(Complex32::new(f32::NAN, 0.0));
    product.raw = RawData::new(samples, window, product.raw.wavelength());
    let path = write(&product, "nan");
    let channel = L0bFile::open(path.as_ref()).unwrap().channel(HV).unwrap();
    let block = channel.read(0..2, 0..window.len).unwrap();
    assert_eq!(block.raw.invalid(0), [0..5, 20..24, 300..400]);
    assert_eq!(block.raw.invalid(1), [0..5, 300..400]);
    assert!(block.raw.pulse(0).iter().all(|v| v.is_finite()));
}

/// Everything the reader does with a file.
fn use_all(path: &Path) -> Result<(), L0bError> {
    let file = L0bFile::open(path)?;
    file.look_side()?;
    let id = file.channels()?[0];
    let channel = file.channel(id)?;
    channel.chirp()?;
    file.orbit(channel.epoch())?;
    channel.read(0..channel.n_pulses(), 0..channel.n_samples())?;
    Ok(())
}

/// Without any one of the items it needs, the reader names that item.
#[test]
fn missing_items_are_named() {
    let path = write(&small(), "missing");
    use_all(path.as_ref()).unwrap();
    let tx = |name: &str| format!("{TX}/{name}");
    let required = [
        format!("{BAND}/identification/lookDirection"),
        tx("UTCtime"),
        tx("slantRange"),
        tx("slantRangeSpacing"),
        tx("centerFrequency"),
        tx("rangeBandwidth"),
        tx("chirpDuration"),
        tx("chirpSlope"),
        tx("numberOfSubSwaths"),
        tx("validSamplesSubSwath1"),
        tx("validSamplesSubSwath2"),
        format!("{RX}/HV"),
        format!("{RX}/BFPQLUT"),
        format!("{ORBIT}/time"),
        format!("{ORBIT}/position"),
        format!("{ORBIT}/velocity"),
        format!("{BAND}/RRSD/swaths"),
    ];
    for item in required {
        let edit = |from: &str, to: &str| {
            let file = File::open_rw(&path).unwrap();
            file.relink(from, to).unwrap();
        };
        edit(&item, "/hidden");
        let error = use_all(path.as_ref()).unwrap_err();
        assert!(matches!(error, L0bError::Missing { .. }), "{error:?}");
        let expected = format!("{item} does not exist");
        assert!(error.to_string().starts_with(&expected), "{error}");
        edit("/hidden", &item);
    }
    // A missing group is named too.
    let file = File::open_rw(&path).unwrap();
    file.unlink(ORBIT).unwrap();
    drop(file);
    let error = use_all(path.as_ref()).unwrap_err().to_string();
    let expected = format!("{ORBIT}/time does not exist ({ORBIT} is missing)");
    assert_eq!(error, expected);
}

/// Items of the wrong type, shape or value give errors that name them.
#[test]
fn malformed_items_are_named() {
    let check = |item: &str, replace: &dyn Fn(&Group, &str)| {
        let path = write(&small(), "malformed");
        let file = File::open_rw(&path).unwrap();
        let (group, name) = item.rsplit_once('/').unwrap();
        file.unlink(item).unwrap();
        replace(&file.group(group).unwrap(), name);
        drop(file);
        let error = use_all(path.as_ref()).unwrap_err().to_string();
        println!("{error}");
        assert!(error.contains(item), "{item}: {error}");
    };
    let tx = |name: &str| format!("{TX}/{name}");
    let text = |g: &Group, name: &str| {
        put_scalar(g, name, FixedAscii::<8>::from_ascii("what").unwrap());
    };
    check(&format!("{BAND}/identification/lookDirection"), &text);
    check(&format!("{BAND}/identification/lookDirection"), &|g, n| {
        put_scalar(g, n, 1.0f64);
    });
    check(&tx("centerFrequency"), &text);
    check(&tx("centerFrequency"), &|g, n| put_scalar(g, n, 0.0));
    check(&tx("chirpDuration"), &|g, n| put(g, n, &[2], &[1.0, 2.0]));
    check(&tx("chirpSlope"), &|g, n| put_scalar(g, n, f64::NAN));
    check(&tx("slantRangeSpacing"), &|g, n| put_scalar(g, n, -1.0));
    check(&tx("slantRangeSpacing"), &|g, n| put_scalar(g, n, 7.0));
    check(&tx("slantRange"), &|g, n| put::<f64>(g, n, &[0], &[]));
    check(&tx("UTCtime"), &|g, n| put(g, n, &[12], &[0.0; 12]));
    check(&tx("UTCtime"), &|g, n| put_time(g, n, &[0.0; 12], "s"));
    check(&tx("validSamplesSubSwath1"), &|g, n| {
        put(g, n, &[2, 12], &[0u32; 24]);
    });
    check(&tx("calType"), &|g, n| put(g, n, &[3], &[0u8; 3]));
    check(&format!("{RX}/basebandPhaseCorrection"), &|g, n| {
        put(g, n, &[12], &[0u8; 12]);
    });
    check(&format!("{RX}/HV"), &|g, n| {
        put(g, n, &[2, 2], &[Complex32::ZERO; 4]);
    });
    check(&format!("{RX}/HV"), &|g, n| put(g, n, &[4], &[0u16; 4]));
    check(&format!("{ORBIT}/position"), &|g, n| {
        put(g, n, &[7], &[0.0; 7]);
    });

    // The error is found in the samples, not in the table itself.
    let path = write(&small(), "short-table");
    let file = File::open_rw(&path).unwrap();
    file.unlink(&format!("{RX}/BFPQLUT")).unwrap();
    put(&file.group(RX).unwrap(), "BFPQLUT", &[9], &[0.0f32; 9]);
    drop(file);
    let error = use_all(path.as_ref()).unwrap_err().to_string();
    assert!(error.contains("beyond the 9 entries"), "{error}");
}

#[test]
fn not_a_product() {
    let path = TempFile::new("text");
    assert!(L0bFile::open(path.as_ref()).is_err());
    std::fs::write(&path, "not HDF5").unwrap();
    assert!(L0bFile::open(path.as_ref()).is_err());
    let path = TempFile::new("empty");
    drop(File::create(&path).unwrap());
    let error = L0bFile::open(path.as_ref()).unwrap_err().to_string();
    assert!(error.contains("/science/LSAR"), "{error}");
}

// ---------------------------------------------------------------------------
// The whole chain, as for real data

/// Exact timing, varying intervals, transmit gaps, and a start without valid
/// samples: a target of unit amplitude comes out as such, at its place, on a
/// geographic and on a radar grid.
#[test]
fn focuser_end_to_end() {
    const START: usize = 200;
    let mut scene = scene_with(
        PULSES,
        ChirpDirection::Down,
        Encoding::Table,
        Timing::LightTime,
    );
    let p = &mut scene.product;
    let window = *p.raw.window();
    let m = window.len;
    let mut samples: Vec<Complex32> = (0..PULSES).flat_map(|n| p.raw.pulse(n).to_vec()).collect();
    let (mut first, mut second) = (Vec::new(), Vec::new());
    for n in 0..PULSES {
        let row = &mut samples[n * m..][..m];
        let start = (noise(n + 50) * 1.5 * m as f64) as usize;
        let gap = start.min(m)..(start + 150).min(m);
        row[gap.clone()].fill(Complex32::new(1.9, -1.9));
        if n < START {
            // As in the first 0.3 s of a real file.
            row.fill(Complex32::new(1.9, -1.9));
            p.cal_type[n] = 255;
            first.push([u32::MAX; 2]);
            second.push([u32::MAX; 2]);
            continue;
        }
        first.push([0, gap.start as u32]);
        second.push([gap.end as u32, m as u32]);
    }
    p.valid = vec![first, second];
    p.raw = RawData::new(samples, window, p.raw.wavelength());

    let path = write(p, "focuser");
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();
    let orbit = file.orbit(channel.epoch()).unwrap();
    let side = file.look_side().unwrap();
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let place = WGS84.to_geodetic(target);
    let height = ConstantHeight(place.height);

    let settings = |balance| Settings {
        azimuth_resolution: 9.0,
        range_filter: RangeFilter::Kaiser(0.0),
        troposphere: false,
        balance,
        ..Settings::nisar(Centroid::Doppler(0.0))
    };
    const HALF: usize = 8;
    let size = 2 * HALF + 1;
    let step = 2e-5; // degrees, 2 m
    let geographic = Grid::Geographic(GeographicGrid {
        north: place.latitude.to_degrees() + HALF as f64 * step,
        west: place.longitude.to_degrees() - HALF as f64 * step,
        latitude_spacing: step,
        longitude_spacing: step,
        rows: size,
        columns: size,
    });
    let time = time_at_sine(&orbit, target, 0.0, MIDDLE).unwrap();
    let range = orbit.state(time).unwrap().position.distance(target);
    let interval = 3e-4;
    let radar = Grid::Radar(RadarGrid {
        first_time: time - HALF as f64 * interval,
        line_interval: interval,
        lines: size,
        near_range: range - HALF as f64 * 2.0,
        range_spacing: 2.0,
        samples: size,
    });

    let image = |grid: &Grid, balance| {
        let pixels = grid
            .pixels((0..size, 0..size), &orbit, side, &height)
            .unwrap();
        let middle = pixels[HALF * size + HALF];
        assert!(middle.distance(target) < 1e-3, "geolocation");
        let focuser = Focuser::new(&channel, &orbit, settings(balance)).unwrap();
        let block = focuser.focus(&Backend::Cpu, &pixels).unwrap();
        assert!(block.coverage.iter().all(|&c| c == 1.0));
        block.image
    };
    for (name, grid) in [("geographic", &geographic), ("radar", &radar)] {
        let image = image(grid, Balance::Gaps);
        let at = |row: usize, column: usize| image[row * size + column].norm();
        let peak = image[HALF * size + HALF];
        // Vertex of the parabola through the middle and its neighbours, pixels.
        let vertex = |a: f64, b: f64, c: f64| 0.5 * (a - c) / (a - 2.0 * b + c);
        let rows = vertex(at(HALF - 1, HALF), at(HALF, HALF), at(HALF + 1, HALF));
        let columns = vertex(at(HALF, HALF - 1), at(HALF, HALF), at(HALF, HALF + 1));
        println!(
            "{name}: amplitude {:.4}, phase {:+.1e}, off by {rows:+.4}, {columns:+.4} pixels",
            peak.norm(),
            peak.arg()
        );
        assert!((peak.norm() - 1.0).abs() < 0.02);
        assert!(peak.arg().abs() < 0.01);
        assert!(rows.abs() < 0.03 && columns.abs() < 0.03);
    }
    // The amplitude lost in the gaps is missing without the compensation.
    let raw = image(&geographic, Balance::None)[HALF * size + HALF].norm();
    println!("without compensation of the gaps: amplitude {raw:.4}");
    assert!(raw < 0.95);

    // Pixels the beam saw before and after the recording are not covered.
    let focuser = Focuser::new(&channel, &orbit, settings(Balance::Gaps)).unwrap();
    let state = orbit.state(MIDDLE).unwrap();
    let ahead = state.velocity.normalized();
    let far = [target - ahead * 60e3, target + ahead * 60e3];
    for x in far {
        let block = focuser.focus(&Backend::Cpu, &[x]).unwrap();
        assert_eq!((block.coverage[0], block.image[0].norm()), (0.0, 0.0));
    }
}

/// A pulse whose length in samples is rounded *up* to an odd number, as in NISAR's
/// 40 MHz mode: range delays refer to the first sample of a replica that is longer than
/// the pulse. And the two halves of the beam see the target at the same place.
#[test]
fn replica_longer_than_the_pulse_and_looks() {
    let chirp = Chirp {
        duration: 24.98e-6,
        ..Chirp::new(RadarParams::default().range_bandwidth)
    };
    let scene = scene_of(PULSES, chirp, Encoding::Single, Timing::LightTime);
    let path = write(&scene.product, "rounding");
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();
    let rate = channel.sample_rate();
    assert!((chirp.duration * rate - 599.52).abs() < 1e-6);
    // The replica has 601 samples and starts so much before the pulse, in range.
    let early = 0.5 * SPEED_OF_LIGHT * (300.0 / rate - 0.5 * chirp.duration);
    assert!(early > 1.0);

    let orbit = file.orbit(channel.epoch()).unwrap();
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let height = ConstantHeight(WGS84.to_geodetic(target).height);
    let time = time_at_sine(&orbit, target, 0.0, MIDDLE).unwrap();
    let range = orbit.state(time).unwrap().position.distance(target);
    const HALF: usize = 3;
    const SIZE: usize = 2 * HALF + 1;
    let (interval, spacing) = (3e-4, 1.5);
    let grid = Grid::Radar(RadarGrid {
        first_time: time - HALF as f64 * interval,
        line_interval: interval,
        lines: SIZE,
        near_range: range - HALF as f64 * spacing,
        range_spacing: spacing,
        samples: SIZE,
    });
    let side = file.look_side().unwrap();
    let all = (0..SIZE, 0..SIZE);
    let pixels = grid.pixels(all, &orbit, side, &height).unwrap();
    for (range_delay, look, displaced) in [
        (None, (0, 1), 0.0),
        (Some(early), (0, 1), 0.0),
        (Some(0.0), (0, 1), -early),
        (None, (0, 2), 0.0),
        (None, (1, 2), 0.0),
    ] {
        let settings = Settings {
            azimuth_resolution: 9.0,
            range_filter: RangeFilter::Kaiser(0.0),
            troposphere: false,
            range_delay,
            look,
            ..Settings::nisar(Centroid::Doppler(0.0))
        };
        let focuser = Focuser::new(&channel, &orbit, settings).unwrap();
        let block = focuser.focus(&Backend::Cpu, &pixels).unwrap();
        let at = |row: usize, column: usize| block.image[row * SIZE + column].norm();
        let vertex = |a: f64, b: f64, c: f64| 0.5 * (a - c) / (a - 2.0 * b + c);
        let level = |&a: &usize, &b: &usize| at(HALF, a).total_cmp(&at(HALF, b));
        let c = (1..SIZE - 1).max_by(level).unwrap();
        let row = vertex(at(HALF - 1, c), at(HALF, c), at(HALF + 1, c));
        let column = vertex(at(HALF, c - 1), at(HALF, c), at(HALF, c + 1));
        let off = (c as f64 - HALF as f64 + column) * spacing;
        println!(
            "delay {range_delay:?}, look {look:?}: off by {row:+.3} lines, {off:+.3} m; Doppler {:.1} Hz",
            block.doppler
        );
        assert!(row.abs() < 0.03, "{row}");
        assert!((off - displaced).abs() < 0.05, "{off} {displaced}");
        // The first look is ahead of the platform.
        assert_eq!(block.doppler > 50.0, look == (0, 2));
        assert_eq!(block.doppler < -50.0, look == (1, 2));
    }
}

/// The parts of an RSLC product that are read.
#[test]
fn rslc_products_are_read() {
    let path = TempFile::new("rslc");
    let file = File::create(&path).unwrap();
    let group = |name: &str| file.create_group(&format!("{BAND}/RSLC/{name}")).unwrap();
    let swaths = group("swaths");
    let times: Vec<f64> = (0..5).map(|i| 100.0 + 0.5 * f64::from(i)).collect();
    // A day before the epoch asked for below.
    put_time(&swaths, "zeroDopplerTime", &times, ORBIT_EPOCH);
    let a = group("swaths/frequencyA");
    put(&a, "slantRange", &[3], &[9e5, 9e5 + 6.0, 9e5 + 12.0]);
    put_scalar(&a, "processedCenterFrequency", 1.229e9);
    let pixels: Vec<Complex32> = (0..15).map(|i| Complex32::new(i as f32, -1.0)).collect();
    put(&a, "HV", &[5, 3], &pixels);
    let mask: Vec<u16> = (0..15)
        .map(|i| if i % 2 == 0 { 512 } else { 256 })
        .collect();
    put(&a, "inputDataExceptionMask", &[5, 3], &mask);
    let calibration = group("metadata/calibrationInformation/frequencyA");
    put_scalar(&calibration, "commonDelay", -53.0);
    let own = calibration.create_group("HV").unwrap();
    put_scalar(&own, "differentialDelay", 0.5);
    let table = group("metadata/processingInformation/parameters/frequencyA");
    put_time(&table, "zeroDopplerTime", &[100.0, 102.0], ORBIT_EPOCH);
    put(&table, "slantRange", &[2], &[9e5, 9.1e5]);
    put(
        &table,
        "dopplerCentroid",
        &[2, 2],
        &[0.0, 10.0, 100.0, 110.0],
    );
    drop(file);

    let epoch: UtcTime = "2026-12-24T00:00:00".parse().unwrap();
    let rslc = RslcFile::open(path.as_ref()).unwrap();
    let grid = rslc.grid('A', epoch).unwrap();
    assert_eq!((grid.lines, grid.samples), (5, 3));
    assert!((grid.time(1) - (100.5 - DAY)).abs() < 1e-9);
    assert!((grid.window(1..3, 2..3).range(0) - 900_012.0).abs() < 1e-6);
    assert_eq!(rslc.range_delay('A', "HV").unwrap(), -52.5);
    let doppler = rslc.doppler('A', epoch).unwrap();
    assert!((doppler.value(101.0 - DAY, 9.05e5) - 55.0).abs() < 1e-9);
    // Beyond the table, the nearest value.
    assert!((doppler.value(500.0, 0.0) - 100.0).abs() < 1e-9);
    let part = rslc.read('A', "HV", 1..3, 1..3).unwrap();
    assert_eq!(part, [pixels[4], pixels[5], pixels[7], pixels[8]]);
    let full = rslc.fully_focused('A', "HV", 1..2, 0..3).unwrap().unwrap();
    assert_eq!(full, [false, true, false]);
    assert!(rslc.read('A', "HV", 4..6, 0..3).is_err());
}

// ---------------------------------------------------------------------------
// Corrections of real data

/// A frequency that is `value` everywhere, or such an angle.
fn constant_table(value: f64) -> DopplerTable {
    let (times, ranges) = (vec![0.0, 1e6], vec![1e5, 2e6]);
    DopplerTable::new(times, ranges, vec![value; 4]).unwrap()
}

/// Interference is found and removed, whichever part of the image is asked for, up to
/// its last block, which overlaps with the one before.
#[test]
fn cleaned_parts_are_parts_of_the_cleaned_whole() {
    const N: usize = 150;
    let mut product = scene(N, ChirpDirection::Up, Encoding::Single).product;
    let window = *product.raw.window();
    let m = window.len;
    let gauss = |k: usize| (0..8).map(|i| noise(8 * k + i) as f32 - 0.5).sum::<f32>();
    let echoes: Vec<Complex32> = (0..N * m)
        .map(|k| Complex32::new(gauss(2 * k), gauss(2 * k + 1)))
        .collect();
    let gap = |n: usize| 200 + 2 * n..330 + 2 * n;
    let disturbed = |n: usize| n % 9 == 4;
    let mut samples = echoes.clone();
    for (n, row) in samples.chunks_exact_mut(m).enumerate() {
        for (i, v) in row.iter_mut().enumerate() {
            if disturbed(n) {
                *v += Complex32::from_polar(6.0, 0.71 * i as f32 + n as f32);
            }
            if gap(n).contains(&i) {
                *v = Complex32::new(9.0, -9.0);
            }
        }
    }
    product.phase_correction = None;
    let before = (0..N).map(|n| [0, gap(n).start as u32]).collect();
    let after = (0..N).map(|n| [gap(n).end as u32, m as u32]).collect();
    product.valid = vec![before, after];
    product.raw = RawData::new(samples, window, product.raw.wavelength());
    let path = write(&product, "cleaning");
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();

    let rank = ToneRank {
        pulses: 64,
        samples: 128,
        ..ToneRank::default()
    };
    let cleaning = |tone, interference| Cleaning {
        tone,
        interference,
        doppler: constant_table(40.0),
    };
    let both = cleaning(
        Some(channel.centre_frequency() + 0.1 * channel.sample_rate()),
        Some(rank),
    );
    let (whole, report) = both.read_with_report(&channel, 0..N, 0..m).unwrap();
    let starts: Vec<usize> = report.iter().map(|(first, _)| *first).collect();
    assert_eq!(starts, [0, 64, N - 64]);
    assert_eq!(whole.times, product.times);
    for (pulses, part) in [
        (0..N, 300..420),
        (10..30, 0..m),
        (60..70, 100..101),
        (80..100, 50..m - 3),
        (N - 1..N, 0..m),
    ] {
        let block = both.read(&channel, pulses.clone(), part.clone()).unwrap();
        assert_eq!(block.pulses, pulses);
        assert!((block.raw.window().start - window.time(part.start)).abs() < 1e-15);
        for (row, n) in pulses.enumerate() {
            let expected = &whole.raw.pulse(n)[part.clone()];
            for (a, b) in block.raw.pulse(row).iter().zip(expected) {
                assert!((a - b).norm() < 2e-5, "pulse {n}: {a} {b}");
            }
            let missing = |i: usize| gap(n).contains(&(i + part.start));
            let marked = |i: usize| block.raw.invalid(row).iter().any(|r| r.contains(&i));
            assert!((0..part.len()).all(|i| missing(i) == marked(i)));
        }
    }

    // Without the tone, the first block is what `ToneRank` makes of it.
    let only = cleaning(None, Some(rank))
        .read(&channel, 0..64, 0..m)
        .unwrap();
    let mut direct = channel.read(0..64, 0..m).unwrap().raw;
    let mut data: Vec<Complex32> = Vec::new();
    for n in 0..64 {
        let row = direct.pulse(n).iter().enumerate();
        data.extend(row.map(|(i, v)| {
            if gap(n).contains(&i) {
                Complex32::ZERO
            } else {
                *v
            }
        }));
    }
    let valid = channel.valid_samples(0..64).unwrap();
    let pulses = Pulses {
        times: &channel.times()[..64],
        valid: &valid,
        samples: 0..m,
        total: m,
    };
    rank.clean(&mut data, &pulses, |_, _| 40.0);
    direct = only.raw;
    assert!((0..64).all(|n| direct.pulse(n) == &data[n * m..][..m]));

    // What is left of the interference, in power relative to what there was.
    let left: f32 = (0..64)
        .filter(|&n| disturbed(n))
        .flat_map(|n| {
            (0..m)
                .filter(move |&i| !gap(n).contains(&i))
                .map(move |i| (n, i))
        })
        .map(|(n, i)| (data[n * m + i] - echoes[n * m + i]).norm_sqr())
        .sum();
    let count = (0..64).filter(|&n| disturbed(n)).count() * (m - 130);
    let share = left / (36.0 * count as f32);
    println!("{:.2} % of the interference left", 100.0 * share);
    assert!(share < 0.02);

    assert!(both.read(&channel, 0..4, 0..m + 1).is_err());
}

/// All that the pattern is made of, with numbers that make the result easy to tell:
/// each side is the sum of the beams in use, over the root of 12.
#[test]
fn antenna_pattern_from_files() {
    const N: usize = 40;
    let path = write(
        &scene(N, ChirpDirection::Up, Encoding::Single).product,
        "antenna",
    );
    let l0b = File::open_rw(&path).unwrap();
    let all: Vec<i8> = (1..=12).collect();
    put(&l0b.group(TX).unwrap(), "listOfTxTRMs", &[12], &all);
    let rx = l0b.group(RX).unwrap();
    put(&rx, "listOfRxTRMs", &[12], &all);
    // Nominal amplitude.
    put(
        &rx,
        "caltone",
        &[N, 12],
        &[Complex32::new(2082.0, 0.0); 12 * N],
    );
    put_scalar(&rx, "sampleRateDBF", 1e6);
    put(&rx, "RD", &[N, 12], &[6000u32; 12 * N]);
    put(&rx, "WD", &[N, 12], &[0u32; 12 * N]);
    put(&rx, "WL", &[N, 12], &[1000u32; 12 * N]);
    // A pulse to measure the receivers, and one for the path around the amplifiers.
    let mut kinds = [0u8; N];
    (kinds[7], kinds[20]) = (1, 2);
    for receiver in ['H', 'V'] {
        let group = format!("{BAND}/RRSD/highRateTelemetry/txH/rx{receiver}");
        for unit in 0..3 {
            let group = l0b.create_group(&format!("{group}/QFSP{unit}")).unwrap();
            if unit == 0 {
                put(&group, &format!("CP_CAL_TYPE_{receiver}0"), &[N], &kinds);
            }
            for channel in 4 * unit + 1..=4 * unit + 4 {
                for tap in 1..=3 {
                    let name =
                        |part| format!("CHIRP_CORRELATOR_{part}{tap}_{receiver}{channel:02}");
                    let level = if tap == 2 { 500i16 } else { 100 };
                    put(&group, &name('I'), &[N], &[level; N]);
                    put(&group, &name('Q'), &[N], &[0i16; N]);
                }
            }
        }
    }
    let misc = format!("{BAND}/RRSD/lowRateTelemetry/DRT/MISC");
    let misc = l0b.create_group(&misc).unwrap();
    put(
        &misc,
        "CP_IFSW_CALTONE_PHASE_STEP_V",
        &[3],
        &[1u32 << 28; 3],
    );
    drop((misc, rx, l0b));

    let antenna = TempFile::new("antpat");
    let file = File::create(&antenna).unwrap();
    let beam = |channel: usize, angle: f64| {
        let off = angle - (channel as f64 - 6.5);
        Complex64::from_polar((-0.2 * off * off).exp(), 0.3 * channel as f64)
    };
    let angles: Vec<f64> = (-100..=100).map(|i| f64::from(i) * 0.1).collect();
    let radians: Vec<f64> = angles.iter().map(|a| a.to_radians()).collect();
    for polarisation in ['H', 'V'] {
        for channel in 1..=12 {
            let group = format!("RX{channel:02}{polarisation}/elevation");
            let group = file.create_group(&group).unwrap();
            put(&group, "angle", &[201], &radians);
            let values: Vec<Complex64> = angles.iter().map(|&a| beam(channel, a)).collect();
            put(&group, "copol_pattern", &[201], &values);
        }
    }
    drop(file);

    // One channel is switched off on each side.
    let (mute_out, mute_back) = (3, 7);
    let instrument = TempFile::new("intcal");
    let file = File::create(&instrument).unwrap();
    for (polarisation, side, mute) in [('H', "tx", mute_out), ('V', "rx", mute_back)] {
        let group = file.create_group(&format!("{polarisation}POL")).unwrap();
        let adjust: Vec<Complex64> = (1..=12)
            .map(|c| {
                if c == mute {
                    Complex64::ZERO
                } else {
                    Complex64::ONE
                }
            })
            .collect();
        let sub = group
            .create_group(&format!("channelAdjustment/{side}"))
            .unwrap();
        put(&sub, "amplitude", &[12], &adjust);
        let times = group.create_group("timeToAngle").unwrap();
        put_scalar(&times, "samplingRate", 1e6);
        let weights = group.create_group("angleToCoefficient").unwrap();
        for set in 1..=3 {
            put(
                &times,
                &format!("switchIndexSet{set}"),
                &[3],
                &[100u32, 200, 9000],
            );
            put(
                &weights,
                &format!("coefSet{set}"),
                &[4, 3],
                &[Complex32::ONE; 12],
            );
        }
    }
    drop(file);

    let l0b = L0bFile::open(path.as_ref()).unwrap();
    // An eighth of the converters' half rate above the oscillator.
    assert_eq!(calibration_tone(&l0b, HV).unwrap(), 1200e6 + 240e6 / 16.0);
    let elevation = 1.234f64;
    let open = |antenna: &Path, elevation: f64| {
        let table = constant_table(elevation.to_radians());
        AntennaPattern::open(&l0b, HV, antenna, instrument.as_ref(), table)
    };
    let pattern = open(antenna.as_ref(), elevation).unwrap();
    let sum = |mute: usize| -> Complex64 {
        let used = (1..=12).filter(|&c| c != mute);
        used.map(|c| beam(c, elevation)).sum()
    };
    let expected = sum(mute_out) * sum(mute_back) / 12.0;
    for pulse in [0, 7, 20, N - 1] {
        let values = pattern.two_way(pulse, 1.0, &[905e3, 950e3]).unwrap();
        for v in values {
            assert!((v / expected - 1.0).norm() < 1e-2, "{v} {expected}");
        }
    }
    let missing = open("no such file".as_ref(), elevation);
    assert!(missing.is_err());
    // A file of the wrong kind.
    assert!(open(instrument.as_ref(), elevation).is_err());
}

/// From raw echoes and a survey a year old to the position error of a reflector, with
/// and without an error in the survey.
#[test]
fn surveyed_reflector_end_to_end() {
    let scene = scene_with(
        PULSES,
        ChirpDirection::Up,
        Encoding::Single,
        Timing::LightTime,
    );
    let path = write(&scene.product, "reflector");
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();
    let orbit = file.orbit(channel.epoch()).unwrap();
    let side = file.look_side().unwrap();
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let now = channel.epoch().plus(MIDDLE);
    let year = 365.0 * DAY;

    // Where it was a year ago, if it moves by 60 and -30 mm; and 2 m off to the north.
    let place = WGS84.to_geodetic(target);
    let east = Vec3::new(-place.longitude.sin(), place.longitude.cos(), 0.0);
    let north = place.up().cross(east);
    let before = target - east * 0.060 + north * 0.030;
    let survey = |id: &str, x: Vec3| {
        let g = WGS84.to_geodetic(x);
        let (latitude, longitude) = (g.latitude.to_degrees(), g.longitude.to_degrees());
        let velocity = (0.060 / year, -0.030 / year);
        format!(
            "{id},{latitude:.11},{longitude:.11},{:.5},0,14,2.4,{},7,{:e},{:e},0,Triangular\n",
            g.height,
            now.plus(-year),
            velocity.0,
            velocity.1
        )
    };
    let csv = survey("GOOD", before) + &survey("OFF", before + north * 2.0);
    let (surveys, _) = parse_reflectors(&csv).unwrap();
    let reflectors = in_service(&surveys, now);
    assert_eq!(reflectors.len(), 2);

    const HALF: usize = 45;
    let time = time_at_sine(&orbit, target, 0.0, MIDDLE).unwrap();
    let state = orbit.state(time).unwrap();
    let grid = RadarGrid {
        first_time: time - HALF as f64 * 8e-4,
        line_interval: 8e-4,
        lines: 2 * HALF,
        // So that it lies between pixels.
        near_range: state.position.distance(target) - (HALF as f64 + 0.3) * 5.0,
        range_spacing: 5.0,
        samples: 2 * HALF,
    };
    let height = ConstantHeight(place.height);
    let whole = (0..2 * HALF, 0..2 * HALF);
    let pixels = Grid::Radar(grid)
        .pixels(whole, &orbit, side, &height)
        .unwrap();
    let settings = Settings {
        azimuth_resolution: 9.0,
        range_filter: RangeFilter::Kaiser(0.0),
        troposphere: false,
        ..Settings::nisar(Centroid::Doppler(0.0))
    };
    let focuser = Focuser::new(&channel, &orbit, settings).unwrap();
    let image = focuser.focus(&Backend::Cpu, &pixels).unwrap().image;
    let image: Vec<Complex32> = (image.iter())
        .map(|v| Complex32::new(v.re as f32, v.im as f32))
        .collect();

    let speed = state.velocity.norm() * target.norm() / state.position.norm();
    let mut errors = Vec::new();
    for reflector in &reflectors {
        let x = reflector.position(now);
        let (t, range) = Reflector::radar_coordinates(x, &orbit, MIDDLE).unwrap();
        let expected = (
            (t - grid.first_time) / grid.line_interval,
            (range - grid.near_range) / grid.range_spacing,
        );
        let view = View::new(&image, grid.samples);
        let found = find(view, expected, (4, 4), 0.0).unwrap();
        let along = found.offset.0 * grid.line_interval * speed;
        let across = found.offset.1 * grid.range_spacing;
        println!(
            "{}: {along:+.4} m along track, {across:+.4} m in range, {:.0} dB",
            reflector.id, found.contrast_db
        );
        assert!(found.contrast_db > 20.0);
        errors.push((x, along, across));
    }
    let (x, along, across) = errors[0];
    assert!(x.distance(target) < 1e-4);
    assert!(along.abs() < 0.05 && across.abs() < 0.05);
    // The other is measured where it is, not where the survey says.
    let (x, along, across) = errors[1];
    let ahead = state.velocity.normalized();
    let towards = (target - state.position).normalized();
    assert!((along - (target - x).dot(ahead)).abs() < 0.05);
    assert!((across - (target - x).dot(towards)).abs() < 0.05);
}

/// What the command does, from the files to the table: a descending pass that looks left,
/// and reflectors of which only one can answer.
#[test]
fn survey_of_reflectors_end_to_end() {
    let scene = scene_from(
        descending,
        PULSES,
        Chirp::new(RadarParams::default().range_bandwidth),
        Encoding::Single,
        Timing::LightTime,
    );
    let path = write(&scene.product, "command");
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let place = WGS84.to_geodetic(target);
    let antenna = descending(MIDDLE);
    assert!(antenna.velocity.z < 0.0);
    let east = Vec3::new(-place.longitude.sin(), place.longitude.cos(), 0.0);
    let north = place.up().cross(east);
    let towards = (antenna.position - target).normalized();
    // Seen from the ground the radar is in the west.
    let heading = towards.dot(east).atan2(towards.dot(north)).to_degrees();
    assert!((-120.0..-60.0).contains(&heading), "{heading}");

    let entry = |id: &str, x: Vec3, azimuth: f64, side: f64, validity: u32| {
        let g = WGS84.to_geodetic(x);
        format!(
            "{id},{:.11},{:.11},{:.5},{:.3},12,{side},2025-12-24T00:00:00,{validity},0,0,0,\
             Triangular\n",
            g.latitude.to_degrees(),
            g.longitude.to_degrees(),
            g.height,
            azimuth.rem_euclid(360.0)
        )
    };
    // A reflector looks to the right of its heading.
    let facing = heading - 90.0;
    let antipode = Vec3::new(-target.x, -target.y, target.z);
    // Mirrored at the plane of the orbit, about.
    let nadir = antenna.position * (target.norm() / antenna.position.norm());
    let across = (target - nadir) * 2.0;
    let mut csv = entry("SEEN", target + north * 0.5, facing, 2.4, 7);
    csv += &entry("AWAY", target, facing + 180.0, 2.4, 7);
    csv += &entry("SMALL", target, facing, 0.3, 7);
    csv += &entry("BROKEN", target, facing, 2.4, 0);
    csv += &entry(
        "LATER",
        target + antenna.velocity.normalized() * 1.5e5,
        facing,
        2.4,
        7,
    );
    csv += &entry("RIGHT", target - across, facing, 2.4, 7);
    csv += &entry("OTHER", antipode, facing, 2.4, 7);
    let (surveys, _) = parse_reflectors(&csv).unwrap();
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();
    let orbit = file.orbit(channel.epoch()).unwrap();
    let settings = Settings {
        azimuth_resolution: 9.0,
        range_filter: RangeFilter::Kaiser(0.0),
        troposphere: false,
        ..Settings::nisar(Centroid::Doppler(0.0))
    };
    let options = Options {
        search: 30.0,
        least: 100.0,
        breakdown: true,
    };
    let mut text = String::new();
    let outcome = survey(
        (&channel, file.look_side().unwrap()),
        &orbit,
        &settings,
        &Backend::Cpu,
        &surveys,
        options,
        &mut |line| text = format!("{text}{line}\n"),
    )
    .unwrap();
    println!("{text}");
    assert!(text.contains("stop-and-go (1 found)"));
    let csv = outcome.csv;
    let mut lines = csv.lines().map(|l| l.split(',').collect::<Vec<_>>());
    let header = lines.next().unwrap();
    let rows: Vec<Vec<&str>> = lines.collect();
    assert!(rows.iter().all(|r| r.len() == header.len()));
    let value = |id: &str, name: &str| -> &str {
        let row = rows.iter().find(|r| r[0] == id).unwrap();
        row[header.iter().position(|h| *h == name).unwrap()]
    };
    // The one out of service is not mentioned.
    assert_eq!(rows.len(), 6);
    for (id, expected) in [
        ("SEEN", "visible"),
        ("AWAY", "faces away"),
        ("SMALL", "weak"),
        ("LATER", "not recorded"),
        ("RIGHT", "wrong side"),
    ] {
        assert_eq!(value(id, "visibility"), expected, "{id}");
    }
    assert_ne!(value("OTHER", "visibility"), "visible");
    // The survey is wrong by half a metre to the north, so the target is to the south.
    let number = |name: &str| value("SEEN", name).parse::<f64>().unwrap();
    let along = north.dot(antenna.velocity.normalized()) * -0.5;
    let range = north.dot(-towards) * -0.5;
    assert_eq!(value("SEEN", "found"), "1");
    assert!((number("along_error_m") - along).abs() < 0.05);
    assert!((number("range_error_m") - range).abs() < 0.05);
    assert_eq!(value("AWAY", "found"), "");
}

/// Corrections belong to the echoes, not to a block of pixels: the image is the same
/// from a cache that holds more than the block needs, and with either backend.
#[test]
fn corrections_do_not_depend_on_blocks_or_backend() {
    let scene = scene_with(
        PULSES,
        ChirpDirection::Up,
        Encoding::Single,
        Timing::LightTime,
    );
    let path = write(&scene.product, "corrections");
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();
    let orbit = file.orbit(channel.epoch()).unwrap();
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let ahead = orbit.state(MIDDLE).unwrap().velocity.normalized();
    let pixels: Vec<Vec3> = (-8..=8)
        .map(|i| target + ahead * (2.0 * f64::from(i)))
        .collect();
    let phase = 0.7;
    let plain = Settings {
        azimuth_resolution: 9.0,
        ..Settings::nisar(Centroid::Doppler(0.0))
    };
    let corrected = Settings {
        cleaning: Some(Cleaning {
            tone: Some(channel.centre_frequency() + 0.45 * channel.sample_rate()),
            interference: Some(ToneRank::default()),
            doppler: constant_table(0.0),
        }),
        calibration: Some(ChannelCalibration {
            range_delay: 0.0,
            phase,
            scale: 2.0,
            reference_range: 900e3,
        }),
        ..plain.clone()
    };
    let calibrated = Settings {
        cleaning: None,
        ..corrected.clone()
    };

    let focus = |settings: &Settings, backend: &Backend, window| {
        let focuser = Focuser::new(&channel, &orbit, settings.clone()).unwrap();
        let mut cache = EchoCache::new(window);
        let prepared = focuser.prepare(&mut cache, pixels.clone()).unwrap();
        let block = focuser.project(backend, prepared).unwrap();
        assert!(block.samples.start > 0, "no smaller window to compare with");
        block.image
    };
    let largest = |a: &[Complex64], b: &[Complex64]| {
        let peak = b.iter().map(|v| v.norm()).fold(0.0, f64::max);
        assert!(peak > 0.0);
        let off = a.iter().zip(b).map(|(a, b)| (a - b).norm());
        off.fold(0.0, f64::max) / peak
    };
    let alone = focus(&corrected, &Backend::Cpu, None);
    let shared = focus(&corrected, &Backend::Cpu, Some(0..channel.n_samples()));
    let off = largest(&shared, &alone);
    println!("with a wider cache: {off:.1e}");
    assert!(off < 1e-5);

    // What a calibration does to the phase.
    let (before, after) = (
        focus(&plain, &Backend::Cpu, None),
        focus(&calibrated, &Backend::Cpu, None),
    );
    let turned = (after[8] / before[8]).arg();
    assert!((turned + phase).abs() < 1e-5, "{turned}");

    match VulkanBackprojector::new(VulkanConfig::default()) {
        Ok(vulkan) => {
            let device = focus(&corrected, &Backend::Vulkan(Box::new(vulkan)), None);
            let off = largest(&device, &alone);
            println!("Vulkan against the CPU: {off:.1e}");
            assert!(off < 1e-3);
        }
        Err(VulkanError::Unavailable(e)) => eprintln!("SKIPPED the Vulkan part: {e}"),
        Err(e) => panic!("{e}"),
    }
}

/// The delay of the atmosphere and the direction of the beam are those of each pixel, not
/// of the block that it is in: any division into blocks gives the same image.
#[test]
fn image_does_not_depend_on_the_blocks() {
    let scene = scene_with(
        PULSES,
        ChirpDirection::Up,
        Encoding::Single,
        Timing::LightTime,
    );
    let path = write(&scene.product, "any_blocks");
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();
    let orbit = file.orbit(channel.epoch()).unwrap();
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let state = orbit.state(MIDDLE).unwrap();
    let ahead = state.velocity.normalized();
    // Up and down, where the delay of the atmosphere changes most: by 0.3 m here.
    let up = target.normalized();
    let pixels: Vec<Vec3> = (-4..=4)
        .flat_map(|i| (-4..=4).map(move |j| (f64::from(i), f64::from(j))))
        .map(|(i, j)| target + up * (100.0 * i) + ahead * (2.0 * j))
        .collect();
    let settings = Settings {
        azimuth_resolution: 9.0,
        troposphere: true,
        ..Settings::nisar(Centroid::Doppler(0.0))
    };
    let focuser = Focuser::new(&channel, &orbit, settings).unwrap();
    let focus = |backend: &Backend, size: usize| -> Vec<Complex64> {
        let block = |pixels: &[Vec3]| {
            let mut cache = EchoCache::new(None);
            let prepared = focuser.prepare(&mut cache, pixels.to_vec()).unwrap();
            focuser.project(backend, prepared).unwrap().image
        };
        pixels.chunks(size).flat_map(block).collect()
    };
    let whole = focus(&Backend::Cpu, pixels.len());
    let peak = whole.iter().map(|v| v.norm()).fold(0.0, f64::max);
    assert!(peak > 0.0);
    let largest = |image: &[Complex64]| {
        let off = image.iter().zip(&whole).map(|(a, b)| (a - b).norm());
        off.fold(0.0, f64::max) / peak
    };
    for size in [27, 9, 1] {
        let off = largest(&focus(&Backend::Cpu, size));
        println!("blocks of {size}: {off:.1e}");
        assert!(off < 1e-4);
    }
    match VulkanBackprojector::new(VulkanConfig::default()) {
        Ok(vulkan) => {
            let backend = Backend::Vulkan(Box::new(vulkan));
            for size in [pixels.len(), 9] {
                let off = largest(&focus(&backend, size));
                println!("Vulkan, blocks of {size}: {off:.1e}");
                assert!(off < 1e-3);
            }
        }
        Err(VulkanError::Unavailable(e)) => eprintln!("SKIPPED the Vulkan part: {e}"),
        Err(e) => panic!("{e}"),
    }
}

// ---------------------------------------------------------------------------
// Transmit gaps and varying intervals

/// Intervals between pulses like those of NISAR, in units of the mean one: seven ramps that repeat
/// after 173 pulses, 423 to 621 us.
fn staggered_interval(n: usize) -> f64 {
    let mut n = n % 173;
    for (length, first) in [
        (27, 12),
        (27, 14),
        (25, 15),
        (26, 17),
        (24, 19),
        (23, 20),
        (21, 22),
    ] {
        if n < length {
            let step = (f64::from(first) - 0.47 * n as f64).round();
            return (423.0 + 9.0 * step) / 519.6;
        }
        n -= length;
    }
    unreachable!()
}

/// How the pulses are sent and received.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Sending {
    /// At regular intervals, receiving all the time.
    Ideal,
    /// At varying ones.
    Staggered,
    /// Also blind while transmitting.
    Gapped,
}

/// `n` pulses that see `targets`, given along and across the track of the scene, through a 12 m
/// antenna, or white noise of unit power if there are none.
fn staggered_product(n: usize, sending: Sending, targets: &[(f64, f64, Complex64)]) -> Product {
    let params = RadarParams::default();
    let chirp = Chirp::new(params.range_bandwidth);
    let ground = ground(state, params.look_angle);
    let mut time = MIDDLE - 0.5 * n as f64 / params.prf;
    let times: Vec<f64> = (0..n)
        .map(|i| {
            time += match sending {
                Sending::Ideal => 1.0,
                _ => staggered_interval(i),
            } / params.prf;
            time
        })
        .collect();
    let positions = times.iter().map(|&t| state(t).position).collect();
    let trajectory = Trajectory::new(times.clone(), positions);
    let spacing = params.range_spacing();
    let ends = [-100.0, 100.0].map(|c| ground.point(0.0, c));
    let axis = RangeAxis::covering(trajectory.positions(), &ends, spacing, 60);
    let window = ReceiveWindow::for_axis(&axis, &chirp.replica(SPEED_OF_LIGHT / (2.0 * spacing)));
    let config = RawSimConfig {
        wavelength: params.wavelength(),
        chirp,
        pattern: AzimuthPattern::UniformAperture { length: 12.0 },
    };
    let raw = if targets.is_empty() {
        let value = |i: usize| {
            // Two uniform numbers, scrambled as by SplitMix64, to one normal complex number.
            let uniform = |i: u64| {
                let z = i.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                let z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
                let z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
                ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
            };
            let (a, b) = (uniform(2 * i as u64 + 1), uniform(2 * i as u64 + 2));
            let v = Complex64::from_polar((-(1.0 - a).ln()).sqrt(), 2.0 * PI * b);
            Complex32::new(v.re as f32, v.im as f32)
        };
        let samples = (0..n * window.len).map(value).collect();
        RawData::new(samples, window, params.wavelength())
    } else {
        let targets: Vec<PointTarget> = (targets.iter())
            .map(|&(along, across, amplitude)| PointTarget {
                position: ground.point(along, across),
                amplitude,
            })
            .collect();
        simulate_raw_with(&trajectory, &targets, window, &config, Timing::LightTime)
    };
    // Sub-swaths between the pulses that are sent while the echo of this one arrives.
    let len = window.len;
    let none = [u32::MAX; 2];
    let mut valid = vec![vec![none; n]; 4];
    for i in 0..n {
        let mut start = 0;
        let mut used = 0;
        let mut add = |from: usize, to: usize| {
            if from < to {
                valid[used][i] = [from as u32, to as u32];
                used += 1;
            }
        };
        if sending == Sending::Gapped {
            for sent in &times[i + 1..(i + 40).min(n)] {
                let sample = |t: f64| ((t - times[i] - window.start) * window.sample_rate).round();
                let half = 0.5 * chirp.duration;
                let (first, last) = (sample(sent - half), sample(sent + half));
                if last > 0.0 && first < len as f64 {
                    add(start, first.max(0.0) as usize);
                    start = last as usize;
                }
            }
        }
        add(start, len);
    }
    Product {
        valid,
        cal_type: vec![0; n],
        pulse_valid: None,
        phase_correction: None,
        raw,
        chirp,
        times,
        orbit: (-3..=3)
            .map(|i| state(MIDDLE + 2.7 + 10.0 * f64::from(i)))
            .collect(),
        encoding: Encoding::Single,
    }
}

/// Focuses points given along and across the track of the scene.
fn focus_points(
    product: &Product,
    points: &[(f64, f64)],
    resolution: f64,
    balance: Balance,
    backend: &Backend,
    block: usize,
) -> Vec<Complex64> {
    let path = write(product, "staggered");
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();
    let orbit = file.orbit(channel.epoch()).unwrap();
    let ground = ground(state, RadarParams::default().look_angle);
    let settings = Settings {
        azimuth_resolution: resolution,
        range_filter: RangeFilter::Kaiser(0.0),
        troposphere: false,
        balance,
        ..Settings::nisar(Centroid::Doppler(0.0))
    };
    let focuser = Focuser::new(&channel, &orbit, settings).unwrap();
    let mut cache = EchoCache::new(None);
    let mut image = Vec::new();
    for points in points.chunks(block) {
        let pixels = points.iter().map(|p| ground.point(p.0, p.1)).collect();
        let prepared = focuser.prepare(&mut cache, pixels).unwrap();
        let block = focuser.project(backend, prepared).unwrap();
        assert!(block.coverage.iter().all(|&c| c == 1.0));
        image.extend(block.image);
    }
    image
}

fn power(image: &[Complex64]) -> f64 {
    image.iter().map(|v| v.norm_sqr()).sum::<f64>() / image.len() as f64
}

/// With pulses estimated at regular intervals, a target leaves much less energy far away than
/// if gaps are only weighted, and keeps its place, amplitude and phase. Blocks and backends agree.
#[test]
fn resampled_pulses_lower_the_far_sidelobes() {
    // The aperture is 4100 pulses, the farthest pixels need 700 more on each side.
    const N: usize = 5700;
    const RESOLUTION: f64 = 9.0;
    let target = [(0.0, 0.0, Complex64::ONE)];
    // Around the target, then the far sidelobes.
    let mut points: Vec<(f64, f64)> = (-10..=10).map(|i| (f64::from(i), 0.0)).collect();
    let near = points.len();
    points.extend((0..400).map(|i| {
        let along = 1000.0 + 7.1 * f64::from(i / 2);
        (if i % 2 == 0 { along } else { -along }, 0.0)
    }));
    let focus = |sending, balance| {
        let product = staggered_product(N, sending, &target);
        focus_points(&product, &points, RESOLUTION, balance, &Backend::Cpu, 512)
    };
    let ideal = focus(Sending::Ideal, Balance::None);
    let gapped = staggered_product(N, Sending::Gapped, &target);
    let filled = |backend: &Backend, block| {
        focus_points(
            &gapped,
            &points,
            RESOLUTION,
            Balance::Resampled,
            backend,
            block,
        )
    };
    let resampled = filled(&Backend::Cpu, 512);
    let far = |image: &[Complex64]| {
        let peak = image[near / 2].norm_sqr();
        10.0 * (power(&image[near..]) / peak).log10()
    };
    let weighted = focus(Sending::Gapped, Balance::Gaps);
    let levels = [&ideal, &weighted, &resampled].map(|image| far(image));
    println!(
        "mean of the far sidelobes, dB: none {:.1}, weighted {:.1}, resampled {:.1}",
        levels[0], levels[1], levels[2]
    );
    assert!(levels[1] > levels[0] + 5.0, "gaps must matter");
    assert!(levels[2] < levels[1] - 4.0);

    let ratio = resampled[near / 2] / ideal[near / 2];
    let at = |i: usize| resampled[i].norm();
    let (a, b, c) = (at(near / 2 - 1), at(near / 2), at(near / 2 + 1));
    let vertex = 0.5 * (a - c) / (a - 2.0 * b + c);
    println!(
        "amplitude {:.4}, phase {:+.1e}, off by {vertex:+.4} m",
        ratio.norm(),
        ratio.arg()
    );
    // What cannot be known in the gaps is missing.
    assert!((0.97..1.0).contains(&ratio.norm()));
    assert!(ratio.arg().abs() < 2e-3 && vertex.abs() < 0.01);

    let largest = |image: &[Complex64]| {
        let off = image.iter().zip(&resampled).map(|(a, b)| (a - b).norm());
        off.fold(0.0, f64::max) / resampled[near / 2].norm()
    };
    let off = largest(&filled(&Backend::Cpu, 40));
    println!("in small blocks: {off:.1e}");
    assert!(off < 1e-6);
    match VulkanBackprojector::new(VulkanConfig::default()) {
        Ok(vulkan) => {
            let off = largest(&filled(&Backend::Vulkan(Box::new(vulkan)), 512));
            println!("Vulkan against the CPU: {off:.1e}");
            assert!(off < 5e-4);
        }
        Err(VulkanError::Unavailable(e)) => eprintln!("SKIPPED the Vulkan part: {e}"),
        Err(e) => panic!("{e}"),
    }
}

/// Gaps are filled around the centroid that follows from the attitude, too.
#[test]
fn resampled_pulses_with_the_centroid_of_the_attitude() {
    // The y axis of the antenna along the velocity, z to the ground on the left.
    let rotation = |time: f64| {
        let s = state(time);
        let y = s.velocity.normalized();
        let down = (-s.position - y * -s.position.dot(y)).normalized();
        let look = RadarParams::default().look_angle;
        let z = down * look.cos() + y.cross(down) * look.sin();
        let x = y.cross(z);
        // Of the rotation with these columns: a multiple of the quaternion, from its largest part.
        let rows = [
            [1.0 + x.x + y.y + z.z, y.z - z.y, z.x - x.z, x.y - y.x],
            [y.z - z.y, 1.0 + x.x - y.y - z.z, y.x + x.y, z.x + x.z],
            [z.x - x.z, y.x + x.y, 1.0 - x.x + y.y - z.z, z.y + y.z],
            [x.y - y.x, z.x + x.z, z.y + y.z, 1.0 - x.x - y.y + z.z],
        ];
        let best = (0..4).max_by(|&a, &b| rows[a][a].total_cmp(&rows[b][b]));
        let q = rows[best.unwrap()];
        let norm = q.iter().map(|v| v * v).sum::<f64>().sqrt();
        (time, q.map(|v| v / norm))
    };
    let times = (-8..=8).map(|i| rotation(MIDDLE + f64::from(i)));
    let attitude = Attitude::new(times.collect()).unwrap();
    let axis = attitude.azimuth_axis(MIDDLE).unwrap();
    assert!(axis.distance(state(MIDDLE).velocity.normalized()) < 1e-9);

    let orbit = Orbit::new(staggered_product(16, Sending::Ideal, &[]).orbit).unwrap();
    let origin = ground(state, RadarParams::default().look_angle).point(0.0, 0.0);
    let image = |sending, name: &str, centroid| {
        let product = staggered_product(4800, sending, &[(0.0, 0.0, Complex64::ONE)]);
        let path = write(&product, name);
        let channel = L0bFile::open(path.as_ref()).unwrap().channel(HV).unwrap();
        let settings = Settings {
            azimuth_resolution: 9.0,
            range_filter: RangeFilter::Kaiser(0.0),
            troposphere: false,
            ..Settings::nisar(centroid)
        };
        assert_eq!(settings.balance, Balance::Resampled);
        let focuser = Focuser::new(&channel, &orbit, settings).unwrap();
        focuser.focus(&Backend::Cpu, &[origin]).unwrap().image[0]
    };
    // The beam 0.1 degrees ahead, 53 Hz.
    let boresight = 0.1f64.to_radians();
    let ahead = Centroid::Attitude {
        attitude,
        boresight,
    };
    let from_attitude = image(Sending::Gapped, "attitude", ahead);
    let speed = state(MIDDLE).velocity.norm();
    let hertz = 2.0 * speed * boresight.sin() / RadarParams::default().wavelength();
    let given = image(Sending::Gapped, "attitude", Centroid::Doppler(hertz));
    // Without gaps, for the loss by the pattern of the antenna.
    let whole = image(Sending::Ideal, "attitude_whole", Centroid::Doppler(hertz));
    println!("{from_attitude:.5}, given {given:.5}, without gaps {whole:.5}");
    assert!((from_attitude - given).norm() < 1e-4);
    assert!((given / whole - 1.0).norm() < 0.02);
}

/// The table of `docs/gaps.md`: far sidelobes, noise, and dark ground near a very bright target, at the
/// resolution of RSLC products. Takes some minutes, so only on demand:
/// `cargo test --release --features hdf5 --test l0b table_of_gaps -- --ignored --nocapture`.
#[test]
#[ignore = "slow, and prints numbers only"]
fn table_of_gaps() {
    const N: usize = 12_000;
    const RESOLUTION: f64 = 6.0;
    let db = |ratio: f64| 10.0 * ratio.log10();
    let cases = [
        ("no gaps, regular", Sending::Ideal, Balance::None),
        ("no gaps, varying, none", Sending::Staggered, Balance::None),
        (
            "no gaps, varying, intervals",
            Sending::Staggered,
            Balance::Intervals,
        ),
        (
            "no gaps, varying, resampled",
            Sending::Staggered,
            Balance::Resampled,
        ),
        ("gaps, none", Sending::Gapped, Balance::None),
        ("gaps, intervals", Sending::Gapped, Balance::Intervals),
        ("gaps, gaps", Sending::Gapped, Balance::Gaps),
        ("gaps, resampled", Sending::Gapped, Balance::Resampled),
    ];
    // The target: a fine cut through it, and samples of what is far away.
    let mut points: Vec<(f64, f64)> = (-300..=300).map(|i| (0.1 * f64::from(i), 0.0)).collect();
    let fine = points.len();
    let cut = |i: i32| (f64::from(i) * 2.1, 0.0);
    points.extend((-4300..=4300).map(cut));
    // Dark ground beside it, with scatterers of random phase; 1000 on 200 m by 60 m, 2 km away.
    // The target is 60 dB brighter than a pixel of it.
    const DARK: (f64, f64) = (2000.0, 0.0);
    let speckle: Vec<(f64, f64, Complex64)> = (0..1000)
        .map(|i| {
            let place = |k: usize, size: f64| size * (noise(3 * i + k) - 0.5);
            let value = Complex64::cis(2.0 * PI * noise(3 * i + 2));
            (DARK.0 + place(0, 200.0), DARK.1 + place(1, 60.0), value)
        })
        .collect();
    let dark: Vec<(f64, f64)> = (0..400)
        .map(|i| {
            (
                DARK.0 + 4.0 * f64::from(i % 40 - 20),
                4.0 * f64::from(i / 40 - 5),
            )
        })
        .collect();
    let dust: Vec<(f64, f64)> = (0..8000)
        .map(|i| (6.0 * f64::from(i / 4 - 1000), 24.0 * f64::from(i % 4)))
        .collect();
    let mut truth = Vec::new();
    let mut strength = 0.0;
    let mut quiet = 0.0;
    println!(
        "| | amplitude | phase | place | width | PSLR | ISLR | far energy | highest beyond 500 m | noise | dark ground: coherence, power |"
    );
    let mut reference = Complex64::ONE;
    for (name, sending, balance) in cases {
        let focus = |targets: &[(f64, f64, Complex64)], points: &[(f64, f64)]| {
            let product = staggered_product(N, sending, targets);
            focus_points(
                &product,
                points,
                RESOLUTION,
                balance,
                &Backend::Cpu,
                1 << 20,
            )
        };
        let image = focus(&[(0.0, 0.0, Complex64::ONE)], &points);
        let (cut, all) = image.split_at(fine);
        let level: Vec<f64> = cut.iter().map(|v| v.norm_sqr()).collect();
        let top = (0..fine)
            .max_by(|&a, &b| level[a].total_cmp(&level[b]))
            .unwrap();
        let (a, b, c) = (level[top - 1], level[top], level[top + 1]);
        let vertex = 0.1 * (top as f64 - 300.0 + 0.5 * (a - c) / (a - 2.0 * b + c));
        // The main lobe ends at the first minimum on either side.
        let right = (top..fine - 1).find(|&i| level[i + 1] > level[i]).unwrap();
        let left = (1..=top).rev().find(|&i| level[i - 1] > level[i]).unwrap();
        let half = level.iter().filter(|&&v| v > 0.5 * b).count() as f64 * 0.1;
        let sides = || level[..left].iter().chain(&level[right + 1..]);
        let pslr = sides().copied().fold(0.0, f64::max) / b;
        let main: f64 = level[left..=right].iter().sum::<f64>() * 0.1;
        let from = |least: f64| -> Vec<f64> {
            let far = (points[fine..].iter().zip(all)).filter(|(p, _)| p.0.abs() > least);
            far.map(|(_, v)| v.norm_sqr()).collect()
        };
        let far = from(130.0);
        let near: f64 = sides().sum::<f64>() * 0.1;
        let islr = (near + from(30.0).iter().sum::<f64>() * 2.1) / main;
        let highest = from(500.0).iter().copied().fold(0.0, f64::max) / b;
        let far = far.iter().sum::<f64>() * 2.1 / main;
        if sending == Sending::Ideal {
            reference = image[300];
        }
        let ratio = image[300] / reference;

        let grey = power(&focus(&[], &dust));
        if sending == Sending::Ideal {
            quiet = grey;
        }
        // The amplitude of the target that makes it 60 dB brighter.
        let ground = focus(&speckle, &dark);
        if sending == Sending::Ideal {
            strength = (power(&ground) * 10f64.powf(6.0)).sqrt() / reference.norm();
        }
        let around: Vec<Complex64> = focus(&[(0.0, 0.0, Complex64::from(strength))], &dark);
        let sum: Vec<Complex64> = ground.iter().zip(&around).map(|(a, b)| a + b).collect();
        if sending == Sending::Ideal {
            truth = sum.clone();
        }
        let product: Complex64 = sum.iter().zip(&truth).map(|(a, b)| a * b.conj()).sum();
        let coherence = product.norm() / sum.len() as f64 / (power(&sum) * power(&truth)).sqrt();
        println!(
            "| {name} | {:+.3} dB | {:+.4} | {vertex:+.4} m | {half:.1} m | {:.1} dB | {:.1} dB | {:.1} dB | {:.1} dB | {:+.2} dB | {coherence:.3}, {:+.2} dB |",
            20.0 * ratio.norm().log10(),
            ratio.arg(),
            db(pslr),
            db(islr),
            db(far),
            db(highest),
            db(grey / quiet),
            db(power(&sum) / power(&truth)),
        );
    }
}

/// Echoes whose envelope is late and whose carrier is early, by an amount that changes along
/// the track. With the correction the target is where it belongs, its phase stays advanced,
/// both backends agree, and nothing changes as long as there is nothing to correct.
#[test]
fn ionosphere_end_to_end() {
    let mut scene = scene_with(
        PULSES,
        ChirpDirection::Up,
        Encoding::Single,
        Timing::LightTime,
    );
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let p = &mut scene.product;
    let (window, wavelength) = (*p.raw.window(), p.raw.wavelength());
    let frequency = SPEED_OF_LIGHT / wavelength;
    let positions = p.times.iter().map(|&t| state(t).position).collect();
    let trajectory = Trajectory::new(p.times.clone(), positions);
    // Slant content of 20 TECU, and its change, TECU/s.
    const SLANT: f64 = 20.0;
    const SLOPE: f64 = 0.2;
    let zero_doppler = {
        let orbit = Orbit::new(p.orbit.clone()).unwrap();
        time_at_sine(&orbit, target, 0.0, MIDDLE).unwrap()
    };
    let delay_at = |time: f64| group_delay(SLANT + SLOPE * (time - zero_doppler), frequency);
    let samples = (0..PULSES).flat_map(|n| {
        let range = trajectory.two_way_range(n, target, Timing::LightTime);
        let delay = delay_at(p.times[n]);
        let late = 2.0 * (range + delay) / SPEED_OF_LIGHT;
        let echo = Complex64::cis(-4.0 * PI * (range - delay) / wavelength);
        let half = 0.5 * p.chirp.duration;
        let chirp = p.chirp;
        (0..window.len).map(move |i| {
            let time = window.time(i) - late;
            let inside = time.abs() <= half;
            let v = if inside {
                echo * chirp.value(time)
            } else {
                Complex64::ZERO
            };
            Complex32::new(v.re as f32, v.im as f32)
        })
    });
    let samples: Vec<Complex32> = samples.collect();
    p.raw = RawData::new(samples, window, wavelength);
    let path = write(p, "ionosphere");
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();
    let orbit = file.orbit(channel.epoch()).unwrap();

    // The content of the correction is vertical, and changes along the swath.
    let at_zero = orbit.state(zero_doppler).unwrap();
    let factor = Mapping::Incidence.factor(at_zero.position, target);
    let profile = |slant: f64, slope: f64| {
        let sample = |i: i32| {
            let time = 10.0 * f64::from(i);
            let tecu = slant / factor + slope * time;
            (zero_doppler + time, [(800e3, tecu), (1100e3, tecu)])
        };
        let samples: Vec<_> = (-3..=3).map(sample).collect();
        Profile::new(&samples, Mapping::Incidence, "a test").unwrap()
    };
    let correction = |slant, slope, azimuth| {
        let profile = profile(slant, slope);
        Some(std::sync::Arc::new(Ionosphere { profile, azimuth }))
    };
    let settings = |ionosphere| Settings {
        azimuth_resolution: 9.0,
        range_filter: RangeFilter::Kaiser(0.0),
        ionosphere,
        troposphere: false,
        ..Settings::nisar(Centroid::Doppler(0.0))
    };
    let range = at_zero.position.distance(target);
    const HALF: usize = 12;
    let size = 2 * HALF + 1;
    let interval = 3e-4;
    let grid = Grid::Radar(RadarGrid {
        first_time: zero_doppler - HALF as f64 * interval,
        line_interval: interval,
        lines: size,
        near_range: range - HALF as f64,
        range_spacing: 1.0,
        samples: size,
    });
    let height = ConstantHeight(WGS84.to_geodetic(target).height);
    let whole = (0..size, 0..size);
    let pixels = grid.pixels(whole, &orbit, file.look_side().unwrap(), &height);
    let pixels = pixels.unwrap();
    let focus = |ionosphere, backend: &Backend| {
        let focuser = Focuser::new(&channel, &orbit, settings(ionosphere)).unwrap();
        focuser.focus(backend, &pixels).unwrap().image
    };
    let speed = at_zero.velocity.norm() * target.norm() / at_zero.position.norm();
    // Place of the peak, m along the track and in range, and the value there, about.
    let peak = |image: &[Complex64]| {
        let power = |i: &usize| image[*i].norm_sqr();
        let best = (0..image.len())
            .max_by(|a, b| power(a).total_cmp(&power(b)))
            .unwrap();
        let (row, column) = (best / size, best % size);
        let vertex = |a: f64, b: f64, c: f64| 0.5 * (a - c) / (a - 2.0 * b + c);
        let at = |r: usize, c: usize| image[r * size + c].norm();
        let (r, c) = (row, column);
        let rows = vertex(at(r - 1, c), at(r, c), at(r + 1, c)) + r as f64 - HALF as f64;
        let columns = vertex(at(r, c - 1), at(r, c), at(r, c + 1)) + c as f64 - HALF as f64;
        (rows * interval * speed, columns, image[HALF * size + HALF])
    };

    // The advance of the phase brings zero Doppler later by r dΔ/dt / (v v_ground).
    let shift = range * group_delay(SLOPE, frequency) / at_zero.velocity.norm();
    let plain = focus(None, &Backend::Cpu);
    let (along, across, _) = peak(&plain);
    println!("off: along {along:+.3} m ({shift:+.3} expected), range {across:+.3} m");
    let delay = group_delay(SLANT, frequency);
    assert!(shift > 2.0 && delay > 5.0);
    assert!((along - shift).abs() < 0.05 * shift);
    assert!((across - delay).abs() < 0.05);

    // The slope as isce3 takes it, with the speed in orbit twice, is 10 % too small.
    let slope = SLOPE * at_zero.velocity.norm() / speed;
    let corrected = focus(correction(SLANT, slope, true), &Backend::Cpu);
    let (along, across, value) = peak(&corrected);
    let phase = value.arg();
    let advance = Complex64::cis(4.0 * PI * delay / wavelength).arg();
    println!("on: along {along:+.3} m, range {across:+.3} m, phase {phase:+.3} ({advance:+.3})");
    assert!(along.abs() < 0.03 * shift && across.abs() < 0.03);
    assert!((value * Complex64::cis(-advance)).arg().abs() < 0.03);
    assert!((value.norm() - 1.0).abs() < 0.02);
    // The part along the track by itself.
    let (along, across, _) = peak(&focus(correction(SLANT, slope, false), &Backend::Cpu));
    assert!((along - shift).abs() < 0.05 * shift && across.abs() < 0.03);

    // Nothing there: as without.
    let largest = |a: &[Complex64], b: &[Complex64]| {
        let off = a.iter().zip(b).map(|(a, b)| (a - b).norm());
        off.fold(0.0, f64::max)
    };
    let empty = focus(correction(0.0, 0.0, true), &Backend::Cpu);
    assert_eq!(largest(&empty, &plain), 0.0);

    match VulkanBackprojector::new(VulkanConfig::default()) {
        Ok(vulkan) => {
            let backend = Backend::Vulkan(Box::new(vulkan));
            let device = focus(correction(SLANT, slope, true), &backend);
            let off = largest(&device, &corrected);
            println!("Vulkan against the CPU: {off:.1e}");
            assert!(off < 1e-3);
        }
        Err(VulkanError::Unavailable(e)) => eprintln!("SKIPPED the Vulkan part: {e}"),
        Err(e) => panic!("{e}"),
    }
}

/// With the tide in the prediction the errors change by the tide that is reported, and
/// nothing else does.
#[test]
fn the_tide_is_added_to_the_prediction() {
    let scene = scene_from(
        descending,
        PULSES,
        Chirp::new(RadarParams::default().range_bandwidth),
        Encoding::Single,
        Timing::LightTime,
    );
    let path = write(&scene.product, "tide");
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let place = WGS84.to_geodetic(target);
    let antenna = descending(MIDDLE).position;
    let east = Vec3::new(-place.longitude.sin(), place.longitude.cos(), 0.0);
    let towards = antenna - target;
    let heading = towards.dot(east).atan2(towards.dot(place.up().cross(east)));
    let csv = format!(
        "SEEN,{:.11},{:.11},{:.5},{:.3},12,2.4,2025-12-24T00:00:00,7,0,0,0,Triangular\n",
        place.latitude.to_degrees(),
        place.longitude.to_degrees(),
        place.height,
        (heading.to_degrees() - 90.0).rem_euclid(360.0)
    );
    let (surveys, _) = parse_reflectors(&csv).unwrap();
    let file = L0bFile::open(path.as_ref()).unwrap();
    let channel = file.channel(HV).unwrap();
    let orbit = file.orbit(channel.epoch()).unwrap();
    let settings = Settings {
        azimuth_resolution: 9.0,
        range_filter: RangeFilter::Kaiser(0.0),
        troposphere: false,
        ..Settings::nisar(Centroid::Doppler(0.0))
    };
    let options = Options {
        search: 30.0,
        least: 100.0,
        breakdown: false,
    };
    let numbers = |tide: bool| {
        let looked = (&channel, file.look_side().unwrap());
        let csv = survey_with_tide(
            looked,
            &orbit,
            &settings,
            &Backend::Cpu,
            &surveys,
            options,
            tide,
            &mut |_| (),
        );
        let csv = csv.unwrap().csv;
        let mut lines = csv.lines().map(|l| l.split(',').collect::<Vec<_>>());
        let (header, row) = (lines.next().unwrap(), lines.next().unwrap());
        [
            "along_error_m",
            "range_error_m",
            "tide_along_m",
            "tide_range_m",
        ]
        .map(|name| {
            let column = header.iter().position(|h| *h == name).unwrap();
            row[column].parse::<f64>().unwrap()
        })
    };
    let (without, with) = (numbers(false), numbers(true));
    println!("without {without:?}, with {with:?}");
    assert_eq!(without[2..], with[2..]);
    assert!(with[2].abs().max(with[3].abs()) > 0.01);
    for axis in 0..2 {
        assert!((without[axis] - with[axis] - with[axis + 2]).abs() < 2e-3);
    }
}

/// The convention that interferometry rests on, from the raw echoes in two products on: whatever
/// the orbit, a target at its pixel has the phase 0, with the delay of the static atmosphere, too;
/// and one that moved between the passes has the phase of the difference of its ranges.
#[test]
fn two_passes_differ_by_the_motion_only() {
    /// Displaced by some 300 m, mostly to the side.
    fn second(time: f64) -> StateVector {
        let s = state(time);
        let across = s.velocity.cross(s.position).normalized();
        let up = s.position.normalized();
        StateVector {
            position: s.position + across * 280.0 + up * 90.0,
            // Of the first; `vector` finds the right one.
            ..s
        }
    }
    let params = RadarParams::default();
    let ground = ground(state, params.look_angle);
    let target = ground.point(TARGET.0, TARGET.1);
    let up = WGS84.to_geodetic(target).up();
    // State vectors with the velocity of the path.
    let vector = |path: fn(f64) -> StateVector, time: f64| {
        let h = 0.05;
        let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(|k| path(time + k * h).position);
        StateVector {
            velocity: ((b * -8.0 + a) + (c * 8.0 - d)) * (1.0 / (12.0 * h)),
            ..path(time)
        }
    };
    let focus = |path: fn(f64) -> StateVector, name: &str, moved: Vec3, troposphere: bool| {
        let mut scene = scene_from(
            path,
            PULSES,
            Chirp::new(params.range_bandwidth),
            Encoding::Single,
            Timing::LightTime,
        );
        let p = &mut scene.product;
        p.orbit = (-3..=3)
            .map(|i| vector(path, MIDDLE + 2.7 + 10.0 * f64::from(i)))
            .collect();
        let positions = p.times.iter().map(|&t| path(t).position).collect();
        let trajectory = Trajectory::new(p.times.clone(), positions);
        let config = RawSimConfig {
            wavelength: p.raw.wavelength(),
            chirp: p.chirp,
            pattern: AzimuthPattern::Isotropic,
        };
        // A window around this target, as that of the scene is around another.
        let axis = RangeAxis::covering(
            trajectory.positions(),
            &[target],
            params.range_spacing(),
            80,
        );
        let rate = SPEED_OF_LIGHT / (2.0 * params.range_spacing());
        let window = ReceiveWindow::for_axis(&axis, &p.chirp.replica(rate));
        let echo = [PointTarget::unit(target + moved)];
        p.raw = simulate_raw_with(&trajectory, &echo, window, &config, Timing::LightTime);
        p.valid = vec![vec![[0, window.len as u32]; PULSES]];
        let file = write(p, name);
        let file = L0bFile::open(file.as_ref()).unwrap();
        let channel = file.channel(HV).unwrap();
        let orbit = file.orbit(channel.epoch()).unwrap();
        let settings = Settings {
            azimuth_resolution: 9.0,
            range_filter: RangeFilter::Kaiser(0.0),
            troposphere,
            ..Settings::nisar(Centroid::Doppler(0.0))
        };
        let focuser = Focuser::new(&channel, &orbit, settings).unwrap();
        let value = focuser.focus(&Backend::Cpu, &[target]).unwrap().image[0];
        let (_, time) = focuser.beam_centre(target).unwrap();
        let position = orbit.state(time).unwrap().position;
        (value, position, channel.centre_frequency())
    };
    let nothing = Vec3::ZERO;
    let (a, from, frequency) = focus(state, "pass_1", nothing, false);
    let (b, _, _) = focus(second, "pass_2", nothing, false);
    println!("phases {:+.4} and {:+.4} rad", a.arg(), b.arg());
    assert!(a.arg().abs() < 0.01 && b.arg().abs() < 0.01);

    // 20 mm down in the second.
    let sunk = up * -0.02;
    let (c, to, _) = focus(second, "pass_3", sunk, false);
    let per_metre = 4.0 * PI * frequency / SPEED_OF_LIGHT;
    let towards = to.distance(target) - to.distance(target + sunk);
    let phase = (a * c.conj()).arg();
    println!(
        "{:+.2} mm towards the radar: phase {phase:+.4} rad, {:+.4} expected; baseline {:.0} m",
        1e3 * towards,
        -per_metre * towards,
        from.distance(to)
    );
    assert!(towards < -0.01 && from.distance(to) > 200.0);
    assert!((phase + per_metre * towards).abs() < 0.01);

    // Echoes without an atmosphere, focused as if there were one: its delay is in the phase of
    // both, up to the difference of the angles of incidence.
    let (d, _, _) = focus(state, "pass_4", nothing, true);
    let (e, _, _) = focus(second, "pass_5", nothing, true);
    let delay = [from, to].map(|p| nisar_bp::geolocation::dry_troposphere(p, target));
    let phase = (d * e.conj()).arg();
    let expected = per_metre * (delay[0] - delay[1]);
    println!(
        "static delays of {:.4} and {:.4} m: phase {phase:+.4} rad, {expected:+.4} expected",
        delay[0], delay[1]
    );
    assert!(delay[0] > 2.0);
    assert!((phase - expected).abs() < 0.01);
}
