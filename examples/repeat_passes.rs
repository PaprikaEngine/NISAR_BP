//! The larger simulation of `docs/insar.md`.
//!
//! ```sh
//! repeat_passes simulate <folder> clean|atmosphere|fast
//! nisar-bp sbas --list <folder>/images.txt --output <folder>/series ...
//! repeat_passes evaluate <folder> clean|atmosphere|fast <folder>/series
//! ```
//!
//! `simulate` makes images of ten passes over 3 x 3 km with hills, a bowl that sinks, a step
//! and a block for which the terrain model is too low. `evaluate` compares the maps with the
//! truth.

use std::{error::Error, f64::consts::PI, path::Path};

use nisar_bp::{
    geometry::Vec3,
    insar::{MapGrid, PassGeometry, rise},
    maps::{Scale, read_f32, write_map},
    orbit::{Geodetic, WGS84},
    product::{Description, file},
    repeat::{RepeatOrbit, RepeatRadar, Site, SiteModel, focus_pass, normal},
    utc::UtcTime,
};

/// Day, and place of the orbit to the right and up, m.
const PASSES: [(f64, (f64, f64)); 10] = [
    (0.0, (0.0, 0.0)),
    (12.0, (210.0, 35.0)),
    (24.0, (-320.0, -20.0)),
    (36.0, (95.0, 60.0)),
    (48.0, (-140.0, 15.0)),
    (60.0, (340.0, -45.0)),
    (72.0, (-60.0, -30.0)),
    (96.0, (160.0, 25.0)),
    (108.0, (-260.0, 50.0)),
    (120.0, (30.0, -10.0)),
];
const SCATTERERS: usize = 300_000;

struct Variant {
    bowl_speed: f64,
    radius: f64,
    /// Rms of the delay of the atmosphere, m one way.
    atmosphere: f64,
    /// Part of the power of the scatterers that is new on each date.
    change: f64,
    noise: f64,
}

fn variant(name: &str) -> Option<Variant> {
    let clean = Variant {
        bowl_speed: -45.0,
        radius: 400.0,
        atmosphere: 0.0,
        change: 0.0,
        noise: 0.05,
    };
    Some(match name {
        "clean" => clean,
        "atmosphere" => Variant {
            atmosphere: 0.004,
            change: 0.3,
            noise: 0.8,
            ..clean
        },
        "fast" => Variant {
            bowl_speed: -1500.0,
            radius: 200.0,
            change: 0.3,
            noise: 0.8,
            ..clean
        },
        _ => return None,
    })
}

fn site(v: &Variant) -> Site {
    Site {
        centre: RepeatOrbit::new(35.0, (0.0, 0.0), 0.0).ground(35f64.to_radians()),
        size: 3000.0,
        bowl: (-600.0, 500.0, v.radius),
        step: (700.0, 600.0, 250.0),
        block: (300.0, -700.0, 250.0),
        bowl_speed: v.bowl_speed,
        step_height: 10.0,
        step_day: 60.0,
        model_error: 20.0,
        relief: 150.0,
    }
}

/// Smooth, new on each `day`, m one way.
fn screen(place: (f64, f64), day: f64, rms: f64) -> f64 {
    let waves = (0..8).map(|k| {
        let random = |i: usize| normal(500 + day as u64, 10 * k + i);
        // From 1.5 to 6 km.
        let length = 1500.0 * 1.2f64.powi(k as i32);
        let (sin, cos) = (3.0 * random(0)).sin_cos();
        let along = (place.0 * cos + place.1 * sin) / length;
        (2.0 * PI * along + 3.0 * random(1)).sin()
    });
    rms * waves.sum::<f64>() / 2.0
}

fn simulate(folder: &Path, v: &Variant) -> Result<(), Box<dyn Error>> {
    std::fs::create_dir_all(folder)?;
    let site = site(v);
    let radar = RepeatRadar {
        azimuth_resolution: 10.0,
        noise: v.noise,
        ..RepeatRadar::default()
    };
    let first: UtcTime = "2026-12-08T19:56:48".parse()?;
    let grid = site.grid(5.0, 100.0);
    let mut names = String::new();
    for (day, offset) in PASSES {
        // Not quite parallel, so that baselines change over the image.
        let orbit = RepeatOrbit::new(35.0, offset, 1e-6 * offset.0);
        let targets = site.scatterers(SCATTERERS, day, v.change);
        let delay = |x: Vec3| {
            let g = WGS84.to_geodetic(x);
            screen(site.local(g.latitude, g.longitude), day, v.atmosphere)
        };
        let ground = (
            &grid,
            &SiteModel(&site) as &dyn nisar_bp::geolocation::Heights,
        );
        let time = first.plus(86_400.0 * day);
        let image = focus_pass(&orbit, time, &radar, &targets, &delay, ground)?;
        let name = folder.join(format!("day{day:03}"));
        image.write(&name)?;
        image.write_quicklook(&name, (2, 2), (false, false))?;
        println!("day {day}: {} x {} pixels", image.rows, image.columns);
        names += &format!("{}\n", name.display());
    }
    std::fs::write(folder.join("images.txt"), names)?;
    Ok(())
}

fn evaluate(folder: &Path, v: &Variant, series: &Path) -> Result<(), Box<dyn Error>> {
    let site = site(v);
    let first = Description::read(&file(&folder.join("day000"), ".txt"))?;
    let whole = MapGrid::of(&first)?;
    let node = PassGeometry::of(&first)
        .ok_or("no antenna positions")?
        .nodes[4];
    let g = Geodetic::from_degrees(
        whole.latitude + node.row as f64 * whole.latitude_step,
        whole.longitude + node.column as f64 * whole.longitude_step,
        node.height,
    );
    let x = WGS84.to_ecef(g);
    let up = (node.state.position - x).normalized().dot(g.up());
    let (sin, cos) = g.longitude.sin_cos();
    let east = Vec3::new(-sin, cos, 0.0);
    let rise = rise(x, &node.state);
    let rise = (rise.dot(east), rise.dot(g.up().cross(east)));

    let description = Description::read(&file(series, ".txt"))?;
    let grid = MapGrid::of(&description)?;
    let map = |name: &str| read_f32(&file(series, &format!(".{name}.f32")));
    let cells = grid.rows * grid.columns;
    let places: Vec<(f64, f64)> = (0..cells)
        .map(|i| {
            let latitude = grid.latitude + (i / grid.columns) as f64 * grid.latitude_step;
            let longitude = grid.longitude + (i % grid.columns) as f64 * grid.longitude_step;
            site.local(latitude.to_radians(), longitude.to_radians())
        })
        .collect();
    let seen: Vec<_> = places.iter().map(|&p| site.seen(p, rise)).collect();
    // Two cells at the edges of the block show both levels; layover is wider.
    let clear = |i: usize| {
        let ((x, y), (bx, by, half)) = (places[i], site.block);
        let edge = |d: f64, more: f64| d.abs() > half - 60.0 && d.abs() < half + 60.0 + more;
        let (dx, dy) = (x - bx, y - by);
        let near = dx.abs() < half + 90.0 && dy.abs() < half + 60.0;
        !(near && (edge(dx, 30.0) || edge(dy, 0.0)))
    };
    let steady = |i: usize| {
        let (x, y) = places[i];
        (x - site.step.0).hypot(y - site.step.1) > 2.2 * site.step.2
    };
    let summary = |what: &str, errors: Vec<f64>| {
        let n = errors.len().max(1) as f64;
        let mean = errors.iter().sum::<f64>() / n;
        let rms = (errors.iter().map(|e| e * e).sum::<f64>() / n).sqrt();
        println!(
            "{what}: {} cells, mean error {mean:+.3}, rms {rms:.3}",
            errors.len()
        );
    };
    let velocity = map("velocity")?;
    let truth = |i: usize| site.motion(seen[i].0, 1.0) * 365.25 * up;
    let error = |i: usize| f64::from(velocity[i]) - truth(i);
    let valid = |i: &usize| velocity[*i].is_finite() && clear(*i);
    let bowl = |i: usize| {
        let (x, y) = places[i];
        (x - site.bowl.0).hypot(y - site.bowl.1) < 1.5 * site.bowl.2
    };
    let part = |f: &dyn Fn(usize) -> bool| -> Vec<f64> {
        (0..cells)
            .filter(valid)
            .filter(|&i| f(i))
            .map(error)
            .collect()
    };
    summary("velocity, mm/yr, without the step", part(&steady));
    summary("... in the bowl", part(&bowl));
    let deepest = (0..cells)
        .filter(valid)
        .min_by(|&a, &b| truth(a).total_cmp(&truth(b)));
    if let Some(i) = deepest {
        println!("deepest: {:.1} mm/yr, true {:.1}", velocity[i], truth(i));
    }
    let cube = map("displacement")?;
    for (k, (day, _)) in PASSES.iter().enumerate() {
        let errors = (0..cells)
            .filter(valid)
            .map(|i| f64::from(cube[k * cells + i]) - site.motion(seen[i].0, *day) * up);
        summary(&format!("displacement on day {day}, mm"), errors.collect());
    }
    let height = map("dem_error")?;
    let of = |inside: bool| -> Vec<f64> {
        let all = (0..cells).filter(valid);
        all.filter(|&i| (site.model_error(places[i].0, places[i].1) != 0.0) == inside)
            .map(|i| f64::from(height[i]) - seen[i].1)
            .collect()
    };
    summary("height in the block, m", of(true));
    summary("height elsewhere, m", of(false));
    let picture = |name: &str, f: &dyn Fn(usize) -> f64, scale, unit| {
        let values: Vec<f32> = (0..cells).map(|i| f(i) as f32).collect();
        write_map(&file(series, name), &values, grid.columns, scale, unit, &[])
    };
    let top = Scale::Signed((v.bowl_speed.abs() / 10.0).ceil() as f32 * 10.0);
    picture(".velocity_true.png", &truth, top, "mm/yr")?;
    picture(
        ".velocity_same_scale.png",
        &|i| velocity[i].into(),
        top,
        "mm/yr",
    )?;
    picture(".velocity_error.png", &error, Scale::Signed(20.0), "mm/yr")?;
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let find = |name: &str| variant(name).ok_or("unknown variant");
    match args[..] {
        ["simulate", folder, name] => simulate(folder.as_ref(), &find(name)?),
        ["evaluate", folder, name, series] => {
            evaluate(folder.as_ref(), &find(name)?, series.as_ref())
        }
        _ => Err("see the first lines of the source for the usage".into()),
    }
}
