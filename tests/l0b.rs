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
    bp_cpu::backproject,
    data::RangeAxis,
    focus::{Backend, Balance, Centroid, Focuser, GeographicGrid, Grid, RangeFilter, Settings},
    geolocation::{ConstantHeight, time_at_sine},
    geometry::{SPEED_OF_LIGHT, Timing, Trajectory, Vec3},
    grid::{GroundPatch, LocalFrame, Surface},
    interp::SincInterpolator,
    l0b::{CalType, ChannelId, L0bError, L0bFile, LookSide, ReadOptions, SampleEncoding},
    orbit::{Orbit, StateVector, WGS84},
    params::RadarParams,
    rangecomp::{Chirp, ChirpDirection, RawData, ReceiveWindow, compress},
    raw_sim::{RawSimConfig, simulate_raw_with},
    rslc::{RadarGrid, RslcFile},
    sim::{AzimuthPattern, PointTarget, RangeWindow},
    utc::UtcTime,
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
    let (radius, rate, inclination) = (7.118e6, 1.0512e-3, 98.4f64.to_radians());
    let t = time - MIDDLE;
    let (sin_u, cos_u) = (rate * t + 0.7).sin_cos();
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
fn ground(look_angle: f64) -> GroundPatch {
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
    let params = RadarParams::default();
    let ground = ground(params.look_angle);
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
    let chirp = Chirp {
        direction,
        ..Chirp::new(bandwidth)
    };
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
