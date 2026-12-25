//! The whole chain on a real NISAR acquisition, against the official RSLC product.
//!
//! The two files are some 8 GB and not in this repository. The test passes without
//! doing anything if they are not in `/data` or in `$NISAR_BP_TEST_DATA`; see
//! `docs/real-data.md` for their names, and for the full comparison.
#![cfg(feature = "hdf5")]

use std::{path::PathBuf, sync::Arc};

use nisar_bp::{
    ancillary::{self, ExternalCalibration},
    antenna::{AntennaPattern, calibration_tone},
    compare::{Agreement, View},
    focus::{Backend, Centroid, Focuser, Grid, NISAR_BORESIGHT, Settings},
    geolocation::ConstantHeight,
    geometry::SPEED_OF_LIGHT,
    l0b::{Channel, ChannelId, L0bFile},
    orbit::Orbit,
    pointing::Geometry,
    rfi::{Cleaning, ToneRank},
    rslc::{RadarGrid, RslcFile},
};
use num_complex::{Complex32, Complex64};

const L0B: &str =
    "NISAR_L0_PR_RRSD_038_024_A_148S_20261212T202843_20261212T202851_P05036_F_J_001.h5";
const RSLC: &str = "NISAR_L1_PR_RSLC_038_024_A_017_2005_DHDH_M_20261212T202846_20261212T202902_P05036_N_P_J_001.h5";

fn product(name: &str) -> Option<PathBuf> {
    let directory = std::env::var_os("NISAR_BP_TEST_DATA").unwrap_or("/data".into());
    let path = PathBuf::from(directory).join(name);
    if !path.exists() {
        println!("skipped: {} is absent", path.display());
        return None;
    }
    Some(path)
}

/// `/data/anc`, or `anc` next to the products.
fn ancillary_file(name: &str) -> Option<PathBuf> {
    product(&format!("anc/{name}"))
}

const SIDE: usize = 64;

/// Focuses `window` and compares it with the official image of `lines` and `samples`.
fn agreement(
    channel: &Channel,
    orbit: &Orbit,
    settings: Settings,
    rslc: &RslcFile,
    (line, sample): (usize, usize),
    ground: ConstantHeight,
) -> Agreement {
    let whole: RadarGrid = rslc.grid('A', channel.epoch()).unwrap();
    let (lines, samples) = (line..line + SIDE, sample..sample + SIDE);
    let window = whole.window(lines.clone(), samples.clone());
    let side = rslc.look_side().unwrap();
    let pixels = Grid::Radar(window)
        .pixels((0..SIDE, 0..SIDE), orbit, side, &ground)
        .unwrap();
    let focuser = Focuser::new(channel, orbit, settings).unwrap();
    let block = focuser.focus(&Backend::Cpu, &pixels).unwrap();
    assert!(block.coverage.iter().all(|&c| c == 1.0));

    // To the phase convention of the product.
    let per_metre = -4.0 * std::f64::consts::PI / rslc.wavelength('A').unwrap();
    let image: Vec<Complex32> = (block.image.iter().enumerate())
        .map(|(i, v)| v * Complex64::cis(per_metre * window.range(i % SIDE)))
        .map(|v| Complex32::new(v.re as f32, v.im as f32))
        .collect();
    let official = rslc.read('A', "HH", lines, samples).unwrap();
    let (ours, theirs) = (View::new(&image, SIDE), View::new(&official, SIDE));
    Agreement::of(ours, theirs, 0..SIDE, 0..SIDE)
}

const HH: ChannelId = ChannelId {
    frequency: 'A',
    tx: 'H',
    rx: 'H',
};

/// A ship and the sea around it, with orbit, beam and delay from the RSLC.
#[test]
fn a_ship_matches_the_official_image() {
    let (Some(l0b), Some(rslc)) = (product(L0B), product(RSLC)) else {
        return;
    };
    let file = L0bFile::open(&l0b).unwrap();
    let rslc = RslcFile::open(&rslc).unwrap();
    let channel = file.channel(HH).unwrap();
    let epoch = channel.epoch();
    let orbit = rslc.orbit(epoch).unwrap();
    let settings = Settings {
        range_delay: Some(rslc.range_delay('A', "HH").unwrap()),
        ..Settings::nisar(Centroid::Table(rslc.doppler('A', epoch).unwrap()))
    };
    // About the height of the geoid; it hardly matters on a radar grid.
    let ground = ConstantHeight(30.0);
    let agreement = agreement(&channel, &orbit, settings, &rslc, (6005, 11623), ground);
    println!("{agreement}");
    assert!(agreement.coherence() > 0.95);
}

/// Focuses A/HH at `place` with all corrections, and nothing from the RSLC but where its
/// pixels are. `orbit` and `attitude` are files, `height` is that above the ellipsoid.
fn independent(
    (l0b, rslc): (&str, &str),
    [orbit, attitude]: [&str; 2],
    height: f64,
    place: (usize, usize),
) -> Option<Agreement> {
    let names = [
        orbit,
        attitude,
        "NISAR_LSAR_EXT_CAL_20250730T000000_05.yaml",
        "NISAR_ANTPAT_20231129T093104_01.h5",
        "NISAR_LSAR_INT_CAL_20250730T000000_04.h5",
    ];
    let files: Option<Vec<PathBuf>> = names.into_iter().map(ancillary_file).collect();
    let (l0b, rslc, files) = (product(l0b)?, product(rslc)?, files?);
    let file = L0bFile::open(&l0b).unwrap();
    let channel = file.channel(HH).unwrap();
    let epoch = channel.epoch();
    let orbit = ancillary::read(&files[0], |t| ancillary::parse_orbit(t, epoch)).unwrap();
    let attitude = ancillary::read(&files[1], |t| ancillary::parse_attitude(t, epoch)).unwrap();
    let calibration = ancillary::read(&files[2], |t| {
        ExternalCalibration::parse(t)?.channel(channel.bandwidth(), "HH")
    });
    let calibration = calibration.unwrap();
    let ground = ConstantHeight(height);
    let geometry = Geometry {
        orbit: &orbit,
        attitude: &attitude,
        side: file.look_side().unwrap(),
        ground: &ground,
        wavelength: SPEED_OF_LIGHT / channel.centre_frequency(),
    };
    let times = channel.times();
    let times = (times[0], times[times.len() - 1]);
    let last = channel.slant_range(channel.n_samples() - 1);
    let ranges = (channel.slant_range(0), last);
    let doppler = geometry.doppler_centroid(times, ranges, NISAR_BORESIGHT);
    let doppler = doppler.unwrap();
    let elevation = geometry.elevation(times, ranges, &doppler).unwrap();
    let pattern = AntennaPattern::open(&file, HH, &files[3], &files[4], elevation).unwrap();
    let settings = Settings {
        range_delay: Some(calibration.range_delay),
        calibration: Some(calibration),
        pattern: Some(Arc::new(pattern)),
        cleaning: Some(Cleaning {
            tone: Some(calibration_tone(&file, HH).unwrap()),
            interference: Some(ToneRank::default()),
            doppler: doppler.clone(),
        }),
        ..Settings::nisar(Centroid::Table(doppler))
    };
    let rslc = RslcFile::open(&rslc).unwrap();
    let agreement = agreement(&channel, &orbit, settings, &rslc, place, ground);
    println!("{agreement}");
    Some(agreement)
}

/// Open sea: complex values agree without any constant taken off.
#[test]
fn calibrated_sea_matches_the_official_image() {
    let ancillary = [
        "NISAR_ANC_J_PR_MOE_20261213T132527_20261211T205942_20261213T025942.xml",
        "NISAR_ANC_L_PR_NRP_20261214T034334_20261212T195942_20261214T004442.xml",
    ];
    // The geoid (EGM2008) there. The delay in the troposphere depends on the height: one
    // metre is 0.025 rad.
    let Some(agreement) = independent((L0B, RSLC), ancillary, 26.5, (7600, 20000)) else {
        return;
    };
    assert!(agreement.coherence() > 0.97);
    assert!(agreement.phase().abs() < 0.05);
    assert!(agreement.power_ratio_db().abs() < 0.3);
}

/// The same at 40 MHz: the lowlands of Tokyo, near sea level. One sample too many or too few
/// in the replica, or another range delay, would show here.
#[test]
fn calibrated_city_at_40_mhz_matches_the_official_image() {
    let products = (
        "NISAR_L0_PR_RRSD_037_139_A_156S_20261208T195623_20261208T195739_P05036_F_J_001.h5",
        "NISAR_L1_PR_RSLC_037_139_A_019_4005_DHDH_A_20261208T195626_20261208T195651_P05036_N_P_J_001.h5",
    );
    let ancillary = [
        "NISAR_ANC_J_PR_MOE_20261209T132336_20261207T205942_20261209T025942.xml",
        "NISAR_ANC_L_PR_NRP_20261210T024342_20261208T185942_20261210T002942.xml",
    ];
    // The geoid (EGM2008), 36.0 m, and the mean of the terrain in Copernicus GLO-30, 4.4 m.
    let Some(agreement) = independent(products, ancillary, 40.4, (33900, 6500)) else {
        return;
    };
    assert!(agreement.coherence() > 0.96);
    assert!(agreement.phase().abs() < 0.1);
    assert!(agreement.power_ratio_db().abs() < 0.4);
}
