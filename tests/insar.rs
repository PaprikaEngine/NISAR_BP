//! Interferometry on simulated repeat passes: echoes from several orbits, focused on one grid.
//!
//! Run with `cargo test --test insar -- --nocapture` for the values. A larger run is
//! `cargo run --release --example repeat_passes`; `docs/insar.md` has its results.

use std::{f64::consts::PI, path::PathBuf, process::Command};

use nisar_bp::{
    geolocation::ConstantHeight,
    geometry::Vec3,
    insar::{Baseline, Interferogram, MapGrid, PassGeometry, phase_statistics, rise},
    maps::read_f32,
    orbit::{Geodetic, WGS84},
    product::{Description, Product, file},
    repeat::{RepeatOrbit, RepeatRadar, Site, SiteModel, focus_pass},
    sim::PointTarget,
    unwrap::wrap,
    utc::UtcTime,
};

const LATITUDE: f64 = 35.0;
const LOOK: f64 = 35.0 * PI / 180.0;

fn day(days: f64) -> UtcTime {
    let first: UtcTime = "2026-12-08T19:56:48".parse().unwrap();
    first.plus(86_400.0 * days)
}

/// Towards the radar per metre upwards, at the middle of an image.
fn upwards(image: &Product) -> f64 {
    let grid = MapGrid::of(&image.description).unwrap();
    let node = PassGeometry::of(&image.description).unwrap().nodes[4];
    let g = Geodetic::from_degrees(
        grid.latitude + node.row as f64 * grid.latitude_step,
        grid.longitude + node.column as f64 * grid.longitude_step,
        node.height,
    );
    let towards = (node.state.position - WGS84.to_ecef(g)).normalized();
    towards.dot(g.up())
}

/// Metres east and north by which ground one metre higher is displaced.
fn rise_of(image: &Product) -> (f64, f64) {
    let grid = MapGrid::of(&image.description).unwrap();
    let node = PassGeometry::of(&image.description).unwrap().nodes[4];
    let g = Geodetic::from_degrees(
        grid.latitude + node.row as f64 * grid.latitude_step,
        grid.longitude + node.column as f64 * grid.longitude_step,
        node.height,
    );
    let rise = rise(WGS84.to_ecef(g), &node.state);
    let (sin, cos) = g.longitude.sin_cos();
    let east = Vec3::new(-sin, cos, 0.0);
    (rise.dot(east), rise.dot(g.up().cross(east)))
}

fn baseline(a: &Product, b: &Product) -> Baseline {
    let grid = MapGrid::of(&a.description).unwrap();
    let pass = |p: &Product| PassGeometry::of(&p.description).unwrap();
    let wavelength = a.description.parse("wavelength").unwrap();
    Baseline::new(&grid, &pass(a), &pass(b), wavelength).unwrap()
}

// ---------------------------------------------------------------------------
// Convention, on single targets

/// The phase that is taken off is that of the exact range to the pixel at the height of the
/// terrain model: a target there has phase 0 from any orbit. One that is higher or has
/// moved has the phase of the difference of its range and that of the pixel, and in an
/// interferogram what `Sensitivity` says.
#[test]
fn phase_is_that_of_the_range_beyond_the_pixel() {
    let radar = RepeatRadar::default();
    let orbits = [(0.0, 0.0), (310.0, -45.0), (-420.0, 80.0)]
        .map(|offset| RepeatOrbit::new(LATITUDE, offset, 0.0));
    const MODEL: f64 = 55.0;
    let centre = orbits[0].ground(LOOK);
    let (latitude, longitude) = (centre.latitude.to_degrees(), centre.longitude.to_degrees());
    // Pixels of 1 m, with the target on the middle one.
    const HALF: usize = 40;
    let (dy, dx) = (0.9e-5, 1.1e-5);
    let grid = MapGrid {
        latitude: latitude + HALF as f64 * dy,
        longitude: longitude - HALF as f64 * dx,
        latitude_step: -dy,
        longitude_step: dx,
        rows: 2 * HALF + 1,
        columns: 2 * HALF + 1,
    };
    let middle = HALF * grid.columns + HALF;
    let focus = |orbit: &RepeatOrbit, target: Vec3, delay: f64| {
        let target = [PointTarget::unit(target)];
        let model = ConstantHeight(MODEL);
        focus_pass(
            orbit,
            day(0.0),
            &radar,
            &target,
            &|_| delay,
            (&grid, &model),
        )
        .unwrap()
    };
    let at = |height: f64| WGS84.to_ecef(Geodetic::from_degrees(latitude, longitude, height));
    for orbit in &orbits {
        let v = focus(orbit, at(MODEL), 0.0).image[middle];
        println!(
            "on the model: amplitude {:.4}, phase {:+.1e} rad",
            v.norm(),
            v.arg()
        );
        assert!(v.arg().abs() < 2e-3 && (v.norm() - 1.0).abs() < 0.01);
    }

    // Beyond the model by less than a cell: seen in its own pixel, with its own range.
    let up = WGS84.to_geodetic(at(0.0)).up();
    let per_metre = 4.0 * PI / radar.wavelength;
    for (name, moved, delay) in [
        ("0.8 m higher", up * 0.8, 0.0),
        ("0.03 m lower", up * -0.03, 0.0),
        ("0.02 m of delay", Vec3::ZERO, 0.02),
    ] {
        for orbit in &orbits {
            let v = focus(orbit, at(MODEL) + moved, delay).image[middle];
            let antenna = radar
                .beam_centre(orbit.orbit(), at(MODEL))
                .unwrap()
                .position;
            let further = antenna.distance(at(MODEL) + moved) - antenna.distance(at(MODEL)) + delay;
            let expected = wrap(-per_metre * further);
            println!("{name}: phase {:+.4} rad, {expected:+.4} expected", v.arg());
            assert!(wrap(f64::from(v.arg()) - expected).abs() < 0.01);
        }
    }

    // Much higher: seen elsewhere, where the range is the same. The interferogram there.
    const HIGHER: f64 = 12.0;
    let images: Vec<Product> = (orbits.iter())
        .map(|o| focus(o, at(MODEL + HIGHER), 0.0))
        .collect();
    let peak = |p: &Product| {
        let size = |i: &usize| p.image[*i].norm_sqr();
        (0..p.image.len())
            .max_by(|a, b| size(a).total_cmp(&size(b)))
            .unwrap()
    };
    let best = peak(&images[0]);
    // Towards the radar, which is in the east.
    let (row, column) = (best / grid.columns, best % grid.columns);
    println!(
        "{HIGHER} m higher: seen {} m north, {column} columns",
        HALF as i64 - row as i64
    );
    assert!(column.abs_diff(HALF) > 10);
    for other in &images[1..] {
        let phase = (images[0].image[best] * other.image[best].conj()).arg();
        let s = baseline(&images[0], other).middle();
        let expected = -s.per_metre * HIGHER;
        println!(
            "B perpendicular {:+.1} m: phase {phase:+.4} rad, {expected:+.4} expected",
            s.perpendicular
        );
        assert!((f64::from(phase) - expected).abs() < 0.02);
        // The formula of the textbooks.
        let textbook = per_metre * s.perpendicular / (s.range * s.sin_incidence);
        assert!((s.per_metre / textbook - 1.0).abs() < 0.01);
    }
}

// ---------------------------------------------------------------------------
// Pairs

/// 640 m square, coarse in azimuth, to be quick.
fn site(orbit: &RepeatOrbit) -> (Site, RepeatRadar) {
    let site = Site {
        centre: orbit.ground(LOOK),
        size: 640.0,
        bowl: (-90.0, 90.0, 75.0),
        step: (110.0, 110.0, 60.0),
        block: (0.0, -120.0, 70.0),
        bowl_speed: -60.0,
        step_height: 12.0,
        step_day: 40.0,
        model_error: 25.0,
        relief: 60.0,
    };
    let radar = RepeatRadar {
        azimuth_resolution: 14.0,
        ..RepeatRadar::default()
    };
    (site, radar)
}

const SCATTERERS: usize = 12_000;
const SPACING: f64 = 5.0;
const LOOKS: (usize, usize) = (6, 6);

fn pass(
    offset: (f64, f64),
    days: f64,
    noise: f64,
    delay: &(dyn Fn(Vec3) -> f64 + Sync),
) -> Product {
    let (site, radar) = site(&RepeatOrbit::new(LATITUDE, (0.0, 0.0), 0.0));
    let orbit = RepeatOrbit::new(LATITUDE, offset, 0.0);
    let radar = RepeatRadar { noise, ..radar };
    let targets = site.scatterers(SCATTERERS, days, 0.0);
    let grid = site.grid(SPACING, 70.0);
    focus_pass(
        &orbit,
        day(days),
        &radar,
        &targets,
        delay,
        (&grid, &SiteModel(&site)),
    )
    .unwrap()
}

/// Whether a cell shows the block where the terrain model is wrong, or no part of it; its
/// edges are in between.
fn in_block(site: &Site, grid: &MapGrid, i: usize) -> Option<bool> {
    let (x, y) = local(site, grid, i);
    // Higher ground appears nearer to the radar: to the east, as it looks left on its way
    // north. In front of its edge there it covers level ground. Cells are 30 m wide.
    let (bx, by, half) = site.block;
    let shift = site.model_error / 40f64.to_radians().tan();
    let (dx, dy) = ((x - bx).abs(), (y - by).abs());
    if x - shift > bx - half + 18.0 && x < bx + half - 18.0 && dy < half - 18.0 {
        Some(true)
    } else if dx > half + shift + 20.0 || dy > half + 25.0 {
        Some(false)
    } else {
        None
    }
}

fn local(site: &Site, grid: &MapGrid, i: usize) -> (f64, f64) {
    let latitude = grid.latitude + (i / grid.columns) as f64 * grid.latitude_step;
    let longitude = grid.longitude + (i % grid.columns) as f64 * grid.longitude_step;
    site.local(latitude.to_radians(), longitude.to_radians())
}

#[test]
fn pairs_without_and_with_a_baseline() {
    let (site, radar) = site(&RepeatOrbit::new(LATITUDE, (0.0, 0.0), 0.0));
    let none = |_: Vec3| 0.0;
    let reference = pass((0.0, 0.0), 0.0, 0.02, &none);
    let power = reference.image.iter().map(|v| v.norm_sqr()).sum::<f32>();
    println!("mean power {:.3}", power / reference.image.len() as f32);

    // The same orbit, another date without motion, with noise.
    let same = pass((0.0, 0.0), 0.001, 0.02, &none);
    let i = Interferogram::new(&reference, &same, LOOKS, 0.5).unwrap();
    let (mean, spread) = phase_statistics(&i.phase(), &i.coherence, 0.0).unwrap();
    let lowest = i.coherence.iter().copied().fold(1.0, f32::min);
    println!("no baseline: phase {mean:+.5} ± {spread:.5} rad, coherence at least {lowest:.4}");
    assert!(mean.abs() < 1e-3 && spread < 0.01 && lowest > 0.99);

    for offset in [(300.0, 0.0), (-250.0, 60.0)] {
        let other = pass(offset, 0.002, 0.02, &none);
        let i = Interferogram::new(&reference, &other, LOOKS, 0.5).unwrap();
        let b = baseline(&reference, &other);
        let s = b.middle();
        let phase = i.phase();
        // The slope of the hills changes the height seen.
        let rise = rise_of(&reference);
        let seen: Vec<f64> = (0..phase.len())
            .filter(|&k| in_block(&site, &i.grid, k) == Some(true))
            .map(|k| site.seen(local(&site, &i.grid, k), rise).1)
            .collect();
        let expected = -s.per_metre * seen.iter().sum::<f64>() / seen.len() as f64;
        let statistics = |block: bool| {
            let cells = (0..phase.len()).filter(|&k| in_block(&site, &i.grid, k) == Some(block));
            let (p, c): (Vec<f32>, Vec<f32>) = cells.map(|k| (phase[k], i.coherence[k])).unzip();
            let coherence = c.iter().sum::<f32>() / c.len() as f32;
            let (mean, spread) = phase_statistics(&p, &c, 0.0).unwrap();
            (mean, spread, coherence, p.len())
        };
        let (flat, block) = (statistics(false), statistics(true));
        let lost = s.spectral_shift(radar.wavelength, radar.bandwidth);
        println!(
            "baseline {:+.1} m, {:.0} m per cycle: where the model is right {:+.4} ± {:.4} rad, \
             coherence {:.4} ({:.4} by the shift of the spectrum); where it is {} m too low \
             {:+.4} ± {:.4} rad, {expected:+.4} expected",
            s.perpendicular,
            s.height_of_ambiguity(),
            flat.0,
            flat.1,
            flat.2,
            1.0 - lost,
            site.model_error,
            block.0,
            block.1,
        );
        assert!(block.3 > 5 && flat.3 > 100);
        assert!(flat.0.abs() < 0.02 && flat.1 < 0.12);
        assert!(flat.2 > 0.96);
        assert!((block.0 - expected).abs() < 0.03 && expected.abs() > 0.4);
    }
}

// ---------------------------------------------------------------------------
// Commands

struct Folder(PathBuf);

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn run(args: &[&str]) -> (bool, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_nisar-bp"))
        .args(args)
        .output()
        .unwrap();
    let text = String::from_utf8_lossy(&out.stdout).into_owned();
    (
        out.status.success(),
        text + &String::from_utf8_lossy(&out.stderr),
    )
}

/// Seven dates, from echoes to maps, by the commands.
#[test]
fn time_series_of_a_moving_scene() {
    let dates = [
        (0.0, (0.0, 0.0)),
        (12.0, (260.0, 20.0)),
        (24.0, (-180.0, -30.0)),
        (36.0, (90.0, 0.0)),
        (48.0, (-310.0, 10.0)),
        (72.0, (200.0, -40.0)),
        (84.0, (-60.0, 50.0)),
    ];
    let folder = std::env::temp_dir().join(format!("nisar-bp-{}-sbas", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let folder = Folder(folder);
    let name = |n: &str| folder.0.join(n).to_str().unwrap().to_string();
    let (site, _) = site(&RepeatOrbit::new(LATITUDE, (0.0, 0.0), 0.0));
    let mut names = Vec::new();
    let (mut up, mut rise) = (0.0, (0.0, 0.0));
    for (i, &(days, offset)) in dates.iter().enumerate() {
        // Each date with a delay of its own, which the reference takes off.
        let delay = 0.013 * i as f64;
        let image = pass(offset, days, 0.05, &|_| delay);
        up = upwards(&image);
        if i == 0 {
            rise = rise_of(&image);
        }
        names.push(name(&format!("day{days}")));
        image.write(names[i].as_ref()).unwrap();
    }

    // Motion in a pair with little baseline: the sign.
    let pair = name("pair");
    let options = ["--looks", "6,6", "--unwrap", "--offsets", "off"];
    let (first, last) = (&names[0][..], &names[6][..]);
    let args = [
        &[
            "interferogram",
            "--first",
            first,
            "--second",
            last,
            "--output",
            &pair,
        ],
        &options[..],
    ];
    let (ok, text) = run(&args.concat());
    println!("{text}");
    assert!(ok);
    let d = Description::read(&file(pair.as_ref(), ".txt")).unwrap();
    assert!((d.parse::<f64>("days").unwrap() - 84.0).abs() < 0.01);
    assert!(d.parse::<f64>("mean_coherence").unwrap() > 0.9);
    let grid = MapGrid::of(&d).unwrap();
    let moved = read_f32(&file(pair.as_ref(), ".displacement.f32")).unwrap();
    let near = |place: (f64, f64, f64)| {
        let distance = |i: &usize| {
            let (x, y) = local(&site, &grid, *i);
            (x - place.0).hypot(y - place.1)
        };
        let all = 0..grid.rows * grid.columns;
        all.min_by(|a, b| distance(a).total_cmp(&distance(b)))
            .unwrap()
    };
    // Far from everything that moves.
    let still = near((-160.0, -160.0, 0.0));
    let sunk = moved[near(site.bowl)] - moved[still];
    println!("in the bowl {sunk:+.1} mm towards the radar");
    assert!(sunk < -7.0, "subsidence is negative");

    // The series.
    let output = name("series");
    let list = names.iter().rev().cloned().collect::<Vec<_>>().join(",");
    let position = local(&site, &grid, still);
    let latitude = grid.latitude + (still / grid.columns) as f64 * grid.latitude_step;
    let longitude = grid.longitude + (still % grid.columns) as f64 * grid.longitude_step;
    let reference = format!("{latitude},{longitude},45");
    println!("reference at {position:?}");
    let (ok, text) = run(&[
        "sbas",
        "--images",
        &list,
        "--output",
        &output,
        "--looks",
        "6,6",
        "--max-days",
        "36",
        "--reference",
        &reference,
    ]);
    println!("{text}");
    assert!(ok);
    let map = |n: &str| read_f32(&file(output.as_ref(), &format!(".{n}.f32"))).unwrap();
    let (velocity, height, cube, quality) = (
        map("velocity"),
        map("dem_error"),
        map("displacement"),
        map("temporal_coherence"),
    );
    let cells = grid.rows * grid.columns;
    assert_eq!(cube.len(), cells * dates.len());
    assert!(quality.iter().filter(|&&q| q > 0.9).count() > cells * 9 / 10);

    let rms = |values: Vec<f64>| {
        let n = values.len() as f64;
        (values.iter().map(|v| v * v).sum::<f64>() / n).sqrt()
    };
    // Away from the step, whose motion is no straight line, and the edges of the block.
    let steady = |i: &usize| {
        let (x, y) = local(&site, &grid, *i);
        (x - site.step.0).hypot(y - site.step.1) > 130.0
            && in_block(&site, &grid, *i).is_some()
            && velocity[*i].is_finite()
    };
    let errors = (0..cells).filter(steady).map(|i| {
        let truth = site.motion(local(&site, &grid, i), 1.0) * 365.25 * up;
        f64::from(velocity[i]) - truth
    });
    let (count, error) = (errors.clone().count(), rms(errors.collect()));
    println!("velocity: rms error {error:.2} mm/yr in {count} cells");
    assert!(count > 100 && error < 4.0);
    let bottom = velocity[near(site.bowl)];
    assert!((-60.0..-35.0).contains(&bottom), "{bottom}");

    let mut worst = 0.0f64;
    for (k, (days, _)) in dates.iter().enumerate() {
        let errors: Vec<f64> = (0..cells)
            .filter(|&i| in_block(&site, &grid, i).is_some() && cube[k * cells + i].is_finite())
            .map(|i| {
                let truth = site.motion(local(&site, &grid, i), *days) * up;
                f64::from(cube[k * cells + i]) - truth
            })
            .collect();
        let error = rms(errors);
        println!("day {days}: displacement, rms error {error:.2} mm");
        worst = worst.max(error);
    }
    assert!(worst < 1.5);

    for block in [true, false] {
        let errors: Vec<f64> = (0..cells)
            .filter(|&i| in_block(&site, &grid, i) == Some(block) && height[i].is_finite())
            .map(|i| f64::from(height[i]) - site.seen(local(&site, &grid, i), rise).1)
            .collect();
        let mean = errors.iter().sum::<f64>() / errors.len() as f64;
        let error = rms(errors);
        println!("height, in the block {block}: mean error {mean:+.2} m, rms {error:.2} m");
        assert!(error < 1.5);
    }

    // Another grid is refused.
    let mut other = Product::read(names[1].as_ref()).unwrap();
    let shifted = other.description.parse::<f64>("first_latitude").unwrap() + 1e-6;
    other.description.set("first_latitude", shifted);
    let shifted = name("shifted");
    other.write(shifted.as_ref()).unwrap();
    let args = [
        "interferogram",
        "--first",
        first,
        "--second",
        &shifted,
        "--output",
        &pair,
    ];
    let (ok, text) = run(&args);
    assert!(
        !ok && text.contains("same grid") && text.contains("first_latitude"),
        "{text}"
    );
}
