//! The whole chain on a real NISAR acquisition, against the official RSLC product.
//!
//! The two files are some 8 GB and not in this repository. The test passes without
//! doing anything if they are not in `/data` or in `$NISAR_BP_TEST_DATA`; see
//! `docs/real-data.md` for their names, and for the full comparison.
#![cfg(feature = "hdf5")]

use std::path::PathBuf;

use nisar_bp::{
    compare::{Agreement, View},
    focus::{Backend, Centroid, Focuser, Grid, Settings},
    geolocation::ConstantHeight,
    l0b::{ChannelId, L0bFile},
    rslc::RslcFile,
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

/// A ship and the sea around it.
#[test]
fn a_ship_matches_the_official_image() {
    let (Some(l0b), Some(rslc)) = (product(L0B), product(RSLC)) else {
        return;
    };
    let (lines, samples) = (6005..6069, 11623..11687);
    let file = L0bFile::open(&l0b).unwrap();
    let rslc = RslcFile::open(&rslc).unwrap();
    let id = ChannelId {
        frequency: 'A',
        tx: 'H',
        rx: 'H',
    };
    let channel = file.channel(id).unwrap();
    let epoch = channel.epoch();
    let orbit = rslc.orbit(epoch).unwrap();
    let settings = Settings {
        range_delay: Some(rslc.range_delay('A', "HH").unwrap()),
        ..Settings::nisar(Centroid::Table(rslc.doppler('A', epoch).unwrap()))
    };
    let window = rslc.grid('A', epoch).unwrap();
    let window = window.window(lines.clone(), samples.clone());
    let grid = Grid::Radar(window);
    // About the height of the geoid; it hardly matters on a radar grid.
    let ground = ConstantHeight(30.0);
    let side = file.look_side().unwrap();
    let pixels = grid.pixels((0..64, 0..64), &orbit, side, &ground).unwrap();
    let focuser = Focuser::new(&channel, &orbit, settings).unwrap();
    let block = focuser.focus(&Backend::Cpu, &pixels).unwrap();
    assert!(block.coverage.iter().all(|&c| c == 1.0));

    // To the phase convention of the product.
    let per_metre = -4.0 * std::f64::consts::PI / rslc.wavelength('A').unwrap();
    let image: Vec<Complex32> = (block.image.iter().enumerate())
        .map(|(i, v)| v * Complex64::cis(per_metre * window.range(i % 64)))
        .map(|v| Complex32::new(v.re as f32, v.im as f32))
        .collect();
    let official = rslc.read('A', "HH", lines, samples).unwrap();
    let (ours, theirs) = (View::new(&image, 64), View::new(&official, 64));
    let agreement = Agreement::of(ours, theirs, 0..64, 0..64);
    println!("{agreement}");
    assert!(agreement.coherence() > 0.95);
}
