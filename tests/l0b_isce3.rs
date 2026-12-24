//! The L0B reader on files that others wrote: the sample products of isce3, made
//! by JPL's radar echo emulator (REE). They are not in this repository, and each
//! test passes without doing anything if its file is absent. To get them:
//!
//! ```text
//! mkdir -p data/isce3 && cd data/isce3
//! url=https://raw.githubusercontent.com/isce-framework/isce3/develop/tests/data
//! curl -LO $url/REE_L0B_out17.h5
//! curl -LO $url/bf/REE_L0B_ECHO_DATA.h5
//! curl -LO $url/dm1_dm2/REE_L0B_ECHO_DM2.h5
//! curl -LO $url/pointing/REE_L0B_DBF_EXTSCENE_PASS1_LINE3000_TRUNCATED.h5
//! ```
//!
//! Unlike `tests/l0b.rs`, this checks the *interpretation* of the format. It is
//! still simulated data: it cannot show what is peculiar to the real instrument.

use nisar_bp::{
    analysis::{CutSpec, IdealResponse, ResolutionCells, measure_point_target},
    geometry::SPEED_OF_LIGHT,
    grid::{GroundPatch, LocalFrame, Surface},
    l0b::{ChannelId, L0bError, L0bFile, LookSide, ReadOptions},
    orbit::{Geodetic, WGS84},
    rangecomp::{ChirpDirection, compress},
    sim::RangeWindow,
    utc::UtcTime,
};
use num_complex::Complex64;

fn open(name: &str) -> Option<L0bFile> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("data/isce3")
        .join(name);
    if !path.exists() {
        println!("skipped: {} is absent", path.display());
        return None;
    }
    Some(L0bFile::open(&path).unwrap())
}

const HH: ChannelId = ChannelId {
    frequency: 'A',
    tx: 'H',
    rx: 'H',
};

/// Focuses the point target of `REE_L0B_out17.h5` and compares its position with
/// that given by isce3 in `tests/data/REE_CR_INFO_out17.csv`.
///
/// This depends on the range reference, the time bases, the frame of the orbit,
/// the sign of the phase and of the chirp, and the decoding.
#[test]
fn point_target_is_where_isce3_says() {
    let Some(file) = open("REE_L0B_out17.h5") else {
        return;
    };
    assert_eq!(file.channels().unwrap(), [HH]);
    assert_eq!(file.look_side().unwrap(), LookSide::Right);
    let channel = file.channel(HH).unwrap();
    let orbit = file.orbit(channel.epoch()).unwrap();
    let target = WGS84.to_ecef(Geodetic::from_degrees(
        3.177_088_784_935_865_6,
        -54.579_586_257_730_48,
        0.0,
    ));

    // From isce3's `tests/data/focus/runconfig.yaml`: the zero-Doppler position of
    // the target. This tests the orbit alone.
    let zero_doppler = "2021-07-01T03:20:03.499890765".parse::<UtcTime>();
    let state = orbit
        .state(zero_doppler.unwrap().seconds_since(channel.epoch()))
        .unwrap();
    let range = state.position.distance(target);
    let line_of_sight = (target - state.position).normalized();
    println!(
        "range at zero Doppler {range:.4} m, along-track offset {:.4} m",
        line_of_sight.dot(state.velocity.normalized()) * range
    );
    assert!((range - 967_524.276_355).abs() < 0.01);
    assert!((line_of_sight.dot(state.velocity.normalized()) * range).abs() < 0.05);

    let block = channel
        .read(0..channel.n_pulses(), 0..channel.n_samples())
        .unwrap();
    let replica = channel.chirp().unwrap().replica(channel.sample_rate());
    let compressed = compress(&block.raw, &replica, None).data;

    // The emulator does not assume stop-and-go: the antenna moves between
    // transmission and reception. Halfway is equivalent to first order.
    let half_delay = range / SPEED_OF_LIGHT;
    let times: Vec<f64> = block.times.iter().map(|t| t + half_delay).collect();
    // The last pulses are then beyond the end of the orbit.
    let n = times.iter().filter(|t| **t <= orbit.end()).count();
    let trajectory = orbit.trajectory(&times[..n]).unwrap();
    let compressed = nisar_bp::data::RangeCompressedData::new(
        compressed.samples()[..n * compressed.range_axis().len].to_vec(),
        *compressed.range_axis(),
        compressed.wavelength(),
    );

    let up = WGS84.to_geodetic(target).up();
    let ground = GroundPatch {
        frame: LocalFrame::new(target, up, state.position, state.velocity),
        surface: Surface::Plane,
    };
    let cells = ResolutionCells::new(
        &trajectory,
        &ground,
        (0.0, 0.0),
        compressed.wavelength(),
        channel.bandwidth(),
    );
    let sinc = IdealResponse::of(RangeWindow::Rectangular);
    let r = measure_point_target(
        &compressed,
        trajectory.positions(),
        &ground,
        (0.0, 0.0),
        CutSpec::for_first_null(3.0 * cells.along),
        CutSpec::for_first_null(1.5 * cells.cross),
    )
    .unwrap();
    println!(
        "{r:#?}\nexpected cross-track width {}",
        sinc.width * cells.cross
    );
    assert!(r.along.peak.abs() < 0.05);
    assert!(r.cross.peak.abs() < 0.05);
    assert!((r.cross.width / (sinc.width * cells.cross) - 1.0).abs() < 0.02);
    assert!((r.cross.pslr_db - sinc.pslr_db).abs() < 0.2);
    // Along track the antenna pattern weights the aperture, so there is no simple
    // theory; an unfocused response would be hundreds of metres wide.
    assert!(r.along.width < 6.0);
}

/// Gaps between sub-swaths and pulses without transmission, for a down-chirp.
#[test]
fn gaps_and_noise_pulses() {
    let Some(file) = open("REE_L0B_ECHO_DATA.h5") else {
        return;
    };
    assert_eq!(file.look_side().unwrap(), LookSide::Left);
    let channel = file.channel(HH).unwrap();
    let (n, m) = (channel.n_pulses(), channel.n_samples());
    assert_eq!((n, m), (176, 6486));
    assert_eq!(channel.chirp().unwrap().direction, ChirpDirection::Down);
    assert!((channel.sample_rate() - 6e6).abs() < 1.0);

    let block = channel.read(0..n, 0..m).unwrap();
    assert_eq!(block.raw.invalid(1), [2018..2174, 5159..5315]);
    let types = channel.cal_types(0..n).unwrap().unwrap();
    let noise: Vec<usize> = (0..n).filter(|&i| types[i].is_noise_only()).collect();
    assert_eq!(noise, [0, 40, 80, 120, 160]);
    for &i in &noise {
        assert_eq!(block.raw.invalid(i), std::slice::from_ref(&(0..m)));
    }

    // The metadata agrees with the samples: no signal where there should be none.
    let options = ReadOptions {
        exclude_noise_only: false,
        ..ReadOptions::default()
    };
    let raw = channel.read_with(0..n, 0..m, options).unwrap().raw;
    let power = |i: usize, samples: std::ops::Range<usize>| {
        let len = samples.len() as f32;
        let row = &raw.pulse(i)[samples];
        row.iter().map(|v| v.norm_sqr()).sum::<f32>() / len
    };
    assert_eq!(power(1, 2018..2174), 0.0);
    assert!(power(1, 2174..5159) > 1e4);
    assert!(power(40, 0..m) < 0.1 * power(41, 0..m));

    // The chirp in the file matches the analytic one from the start of the pulse.
    let chirp = channel.chirp().unwrap();
    let waveform = channel.chirp_waveform().unwrap().unwrap();
    let (mut product, mut energy) = (Complex64::ZERO, (0.0, 0.0));
    for (k, w) in waveform.iter().enumerate() {
        let w = Complex64::new(w.re.into(), w.im.into());
        let p = chirp.value(k as f64 / channel.sample_rate() - 0.5 * chirp.duration);
        product += w * p.conj();
        energy = (energy.0 + w.norm_sqr(), energy.1 + p.norm_sqr());
    }
    assert!(product.norm() / (energy.0 * energy.1).sqrt() > 0.99);
}

/// Another polarisation, and a file with the fields added to the format in 2023.
#[test]
fn vertical_polarisation() {
    let Some(file) = open("REE_L0B_DBF_EXTSCENE_PASS1_LINE3000_TRUNCATED.h5") else {
        return;
    };
    let id = file.channels().unwrap()[0];
    assert_eq!(id.to_string(), "A/VV");
    assert_eq!(file.identification("platformName").unwrap(), "NISAR");
    let channel = file.channel(id).unwrap();
    let block = channel.read(2990..3000, 100..1500).unwrap();
    assert_eq!(block.raw.n_pulses(), 10);
    assert!(block.raw.invalid(0).is_empty());
    assert!((block.times[9] - channel.times()[2999]).abs() < 1e-12);
    let orbit = file.orbit(channel.epoch()).unwrap();
    assert_eq!(orbit.trajectory(&block.times).unwrap().len(), 10);
}

/// Diagnostic mode 2 keeps the receivers apart, which is refused.
#[test]
fn diagnostic_mode_is_refused() {
    let Some(file) = open("REE_L0B_ECHO_DM2.h5") else {
        return;
    };
    let channel = file.channel(HH).unwrap();
    assert_eq!((channel.n_pulses(), channel.n_samples()), (50, 6497));
    let error = channel.read(0..1, 0..100).unwrap_err();
    assert!(matches!(error, L0bError::Unexpected { .. }));
    assert!(error.to_string().contains("diagnostic mode 2"), "{error}");
}
