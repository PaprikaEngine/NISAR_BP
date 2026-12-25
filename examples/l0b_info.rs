//! Prints the metadata and the contents of a NISAR L0B (RRSD) file.
//!
//! ```text
//! cargo run --release --features hdf5 --example l0b_info -- FILE.h5 [--summary | --tree]
//! ```
//!
//! The summary shows what `nisar_bp::l0b` makes of the file, item by item, with
//! the reason for each item it cannot read, and decodes a small block of samples.
//! The tree lists every group, dataset and attribute as stored, whether or not
//! the reader knows it. Only a few values of large datasets are read.

use std::{error::Error, f64::consts::PI, fmt::Display, path::Path, process::ExitCode};

use hdf5::{
    Container, Group, H5Type, LocationType,
    types::{CompoundType, TypeDescriptor},
};
use nisar_bp::{
    l0b::{Channel, L0bError, L0bFile, SampleEncoding, paths, read_strings},
    orbit::WGS84,
};
use num_complex::{Complex32, Complex64};

/// Vectors up to this length are printed whole, of longer ones both ends.
const MAX_VALUES: usize = 8;
/// Longest string that is printed whole.
const MAX_TEXT: usize = 300;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (options, files): (Vec<&String>, Vec<&String>) =
        args.iter().partition(|a| a.starts_with("--"));
    let [file] = files[..] else {
        eprintln!("usage: l0b_info FILE.h5 [--summary | --tree]");
        return ExitCode::FAILURE;
    };
    let (mut summary, mut tree) = (true, true);
    for option in options {
        match option.as_str() {
            "--summary" => tree = false,
            "--tree" => summary = false,
            _ => {
                eprintln!("unknown option {option}");
                return ExitCode::FAILURE;
            }
        }
    }
    let mut result = Ok(());
    if summary {
        println!("=== What the reader understands ===\n");
        result = print_summary(file.as_ref());
        if let Err(error) = &result {
            println!("cannot go on: {error}");
        }
    }
    if tree {
        println!("\n=== Contents ===\n");
        // Independent of the reader, so that it works on files that one rejects.
        result = hdf5::File::open(file)
            .map_err(|e| format!("{file}: {e}").into())
            .map(|file| print_group(&file, "/"));
    }
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

// ---------------------------------------------------------------------------
// Summary

fn show<T: Display>(label: &str, value: Result<T, impl Display>) {
    match value {
        Ok(value) => println!("  {label:<28} {value}"),
        Err(error) => println!("  {label:<28} ERROR: {error}"),
    }
}

fn show_ok<T: Display>(label: &str, value: T) {
    show(label, Ok::<T, L0bError>(value));
}

fn or_absent<T: Display>(value: Option<T>) -> String {
    value.map_or("not in the file".into(), |v| v.to_string())
}

fn print_summary(path: &Path) -> Result<(), Box<dyn Error>> {
    let file = L0bFile::open(path)?;
    println!("Identification");
    for name in [
        "granuleId",
        "productType",
        "productVersion",
        "productSpecificationVersion",
        "processingDateTime",
        "platformName",
        paths::LOOK_DIRECTION,
        "orbitPassDirection",
        paths::START_TIME,
        paths::END_TIME,
        "isDithered",
        "isMixedMode",
        "boundingPolygon",
    ] {
        show(name, file.identification(name));
    }
    show("look side", file.look_side().map(|s| format!("{s:?}")));

    let mut orbit_epoch = None;
    for id in file.channels()? {
        println!("\nImage {id}");
        match file.channel(id) {
            Ok(channel) => {
                orbit_epoch.get_or_insert(channel.epoch());
                print_channel(&file, &channel);
            }
            Err(error) => println!("  ERROR: {error}"),
        }
    }

    println!("\nOrbit");
    let Some(epoch) = orbit_epoch else {
        println!("  not read, for want of an epoch");
        return Ok(());
    };
    match file.orbit(epoch) {
        Ok(orbit) => {
            show_ok("state vectors", orbit.state_vectors().len());
            show_ok("from", epoch.plus(orbit.start()));
            show_ok("to", epoch.plus(orbit.end()));
            let first = orbit.state_vectors()[0];
            let g = WGS84.to_geodetic(first.position);
            show_ok(
                "first position",
                format!(
                    "{:.4}° N, {:.4}° E, {:.1} km above WGS84",
                    g.latitude.to_degrees(),
                    g.longitude.to_degrees(),
                    g.height / 1e3
                ),
            );
            // Some 7.5 km/s; an inertial velocity would differ by up to 0.5 km/s.
            show_ok("speed", format!("{:.2} m/s", first.velocity.norm()));
            // The velocity has to be the derivative of the position: that of the
            // polynomial through five positions, at the middle one.
            if let Some([a, b, c, d, e]) = orbit.state_vectors().first_chunk::<5>() {
                let near = (d.position - b.position) * (8.0 / 12.0);
                let far = (e.position - a.position) * (1.0 / 12.0);
                let rate = (near - far) * (4.0 / (e.time - a.time));
                show_ok(
                    "position rate - velocity",
                    format!("{:.3} m/s", (rate - c.velocity).norm()),
                );
            }
        }
        Err(error) => println!("  ERROR: {error}"),
    }
    Ok(())
}

/// Mean frequency of a signal, Hz, from its autocorrelation at a lag of one sample.
fn centre_of_spectrum<'a>(rows: impl Iterator<Item = &'a [Complex32]>, sample_rate: f64) -> f64 {
    let sum: Complex64 = rows
        .flat_map(|row| row.windows(2))
        .map(|w| widen(w[1]) * widen(w[0]).conj())
        .sum();
    sum.arg() / (2.0 * PI) * sample_rate
}

fn widen(v: Complex32) -> Complex64 {
    Complex64::new(v.re.into(), v.im.into())
}

/// Compares the sampled chirp with the analytic one that is used for compression,
/// aligning their middles: the length of a pulse need not be a whole number of samples.
fn describe_waveform(c: &Channel, waveform: &[Complex32]) -> String {
    let fs = c.sample_rate();
    let mut text = format!(
        "{} samples, centred at {:.3} MHz",
        waveform.len(),
        centre_of_spectrum([waveform].into_iter(), fs) / 1e6
    );
    if let Ok(chirp) = c.chirp() {
        let replica = chirp.nisar_replica(fs).samples;
        let same = replica.len() == waveform.len();
        if !same {
            text += &format!(", the replica has {}", replica.len());
        }
        let (mut product, mut a, mut b) = (Complex64::ZERO, 0.0, 0.0);
        for (k, &w) in waveform.iter().enumerate() {
            // The replica can reach a little beyond the pulse, where the chirp is 0.
            let p = if same {
                replica[k]
            } else {
                chirp.value((k as f64 - 0.5 * (waveform.len() - 1) as f64) / fs)
            };
            product += widen(w) * p.conj();
            a += p.norm_sqr();
            b += widen(w).norm_sqr();
        }
        let correlation = product.norm() / (a * b).sqrt();
        text += &format!(", correlation with the analytic chirp {correlation:.4}");
        if correlation < 0.95 {
            text += " WARNING: they differ";
        }
    }
    text
}

fn print_channel(file: &L0bFile, c: &Channel) {
    let (n, m) = (c.n_pulses(), c.n_samples());
    show_ok("samples", c.samples_path());
    show_ok("size", format!("{n} pulses x {m} samples"));
    show_ok("stored in chunks of", format!("{:?}", c.chunk()));
    let encoding = match c.encoding() {
        SampleEncoding::Float => "complex floating point".into(),
        SampleEncoding::LookupTable(table) => {
            let finite = || table.iter().copied().filter(|v| v.is_finite());
            format!(
                "table of {} values from {} to {}, {} not finite",
                table.len(),
                finite().fold(f32::INFINITY, f32::min),
                finite().fold(f32::NEG_INFINITY, f32::max),
                table.len() - finite().count()
            )
        }
    };
    show_ok("encoding", encoding);
    show("receive only", c.receive_only().map(or_absent));
    show_ok(
        "centre frequency",
        format!("{} MHz", c.centre_frequency() / 1e6),
    );
    show_ok("range bandwidth", format!("{} MHz", c.bandwidth() / 1e6));
    show_ok("sampling rate", format!("{:.9} MHz", c.sample_rate() / 1e6));
    show_ok(
        "chirp",
        format!(
            "{} us, {} MHz/us ({:.6} MHz)",
            c.chirp_duration() * 1e6,
            c.chirp_slope() / 1e12,
            c.chirp_slope() * c.chirp_duration() / 1e6
        ),
    );
    let waveform = c
        .chirp_waveform()
        .map(|w| or_absent(w.map(|w| describe_waveform(c, &w))));
    show("sampled chirp", waveform);
    show_ok(
        "slant range",
        format!(
            "{:.3} km to {:.3} km",
            c.slant_range(0) / 1e3,
            c.slant_range(m - 1) / 1e3
        ),
    );
    show(
        "start of it off by",
        c.range_start_error().map(|e| match e {
            Some(e) => format!("{e:.3} m, inferred (docs/band-b.md)"),
            None => or_absent(None::<f64>),
        }),
    );
    show_ok("epoch", c.epoch());
    if let [first, .., last] = c.times() {
        show_ok("first pulse", c.epoch().plus(*first));
        show_ok("last pulse", c.epoch().plus(*last));
    }
    if let Some(p) = c.pulse_intervals() {
        show_ok(
            "PRF",
            format!(
                "mean {:.4} Hz, {:.4} Hz to {:.4} Hz, {} changes",
                1.0 / p.mean,
                1.0 / p.max,
                1.0 / p.min,
                p.changes
            ),
        );
    }
    show("nominal PRF", c.nominal_prf().map(or_absent));
    show("missing pulses", c.missing_pulses().map(or_absent));
    if n == 0 {
        return;
    }
    let middle = n / 2;
    show(
        "valid samples, first pulse",
        c.valid_samples(0..1).map(|v| format!("{:?}", v[0])),
    );
    show(
        "valid samples, middle pulse",
        c.valid_samples(middle..middle + 1)
            .map(|v| format!("{:?}", v[0])),
    );
    let noise = c.cal_types(0..n).map(|types| {
        or_absent(types.map(|types| {
            let noise = types.iter().filter(|t| t.is_noise_only()).count();
            format!("{noise} of {n}")
        }))
    });
    show("noise and calibration pulses", noise);
    let empty = c.valid_samples(0..n).map(|v| {
        let first = v.iter().position(|v| !v.is_empty());
        let count = v.iter().filter(|v| v.is_empty()).count();
        format!("{count} of {n}, first pulse with any: {first:?}")
    });
    show("pulses without valid samples", empty);
    if let Err(error) = file
        .orbit(c.epoch())
        .map_err(|e| e.to_string())
        .and_then(|orbit| {
            [c.times()[0], c.times()[n - 1]]
                .iter()
                .try_for_each(|&t| orbit.state(t).map(|_| ()).map_err(|e| e.to_string()))
        })
    {
        println!("  WARNING: the orbit does not cover the pulses: {error}");
    }

    // Decode some pulses from the middle.
    let pulses = middle..(middle + 64).min(n);
    let label = format!("samples of pulses {pulses:?}");
    match c.read(pulses.clone(), 0..m) {
        Ok(block) => {
            let mut rows: Vec<Vec<Complex32>> = Vec::new();
            let (mut valid, mut power, mut largest) = (0usize, 0.0, 0.0f32);
            for p in 0..block.raw.n_pulses() {
                let mut row = block.raw.pulse(p).to_vec();
                for gap in block.raw.invalid(p) {
                    row[gap.clone()].fill(Complex32::ZERO);
                }
                valid += m - block.raw.invalid(p).iter().map(|r| r.len()).sum::<usize>();
                rows.push(row);
                let row = &rows[p];
                power += row.iter().map(|v| f64::from(v.norm_sqr())).sum::<f64>();
                largest = row.iter().map(|v| v.norm()).fold(largest, f32::max);
            }
            // Must be near zero, as the analytic chirp is.
            let centre = centre_of_spectrum(rows.iter().map(Vec::as_slice), c.sample_rate());
            show_ok("their mean frequency", format!("{:.3} MHz", centre / 1e6));
            let share = valid as f64 / (pulses.len() * m) as f64;
            let rms = (power / valid.max(1) as f64).sqrt();
            show_ok(
                &label,
                format!(
                    "{:.1} % valid, RMS {rms:.4}, largest {largest:.4}",
                    100.0 * share
                ),
            );
        }
        Err(error) => println!("  {label:<28} ERROR: {error}"),
    }
}

// ---------------------------------------------------------------------------
// Tree

fn print_group(group: &Group, path: &str) {
    println!("{path}{}", if path == "/" { "" } else { "/" });
    print_attributes(group);
    let names = match group.member_names() {
        Ok(names) => names,
        Err(error) => return println!("    ERROR: {error}"),
    };
    let mut groups = Vec::new();
    for name in &names {
        let child = format!("{}/{name}", path.trim_end_matches('/'));
        match group.loc_type_by_name(name) {
            Ok(LocationType::Group) => groups.push((name, child)),
            Ok(LocationType::Dataset) => print_dataset(group, name, &child),
            Ok(_) => println!("{child}  named datatype"),
            Err(error) => println!("{child}  ERROR: {error}"),
        }
    }
    for (name, child) in groups {
        match group.group(name) {
            Ok(group) => print_group(&group, &child),
            Err(error) => println!("{child}/  ERROR: {error}"),
        }
    }
}

fn print_dataset(group: &Group, name: &str, path: &str) {
    let data = match group.dataset(name) {
        Ok(data) => data,
        Err(error) => return println!("{path}  ERROR: {error}"),
    };
    let mut line = format!("{path}  {:?} {}", data.shape(), type_name(&data));
    if let Some(chunk) = data.chunk() {
        line += &format!(", chunks {chunk:?}");
    }
    let filters = data.filters();
    if !filters.is_empty() {
        line += &format!(", {filters:?}");
    }
    println!("{line}");
    println!("    = {}", values(&data, false));
    print_attributes(&data);
}

fn print_attributes(location: &hdf5::Location) {
    let names = match location.attr_names() {
        Ok(names) => names,
        Err(error) => return println!("    @ ERROR: {error}"),
    };
    for name in names {
        match location.attr(&name) {
            Ok(a) => println!("    @{name} ({}) = {}", type_name(&a), values(&a, true)),
            Err(error) => println!("    @{name}  ERROR: {error}"),
        }
    }
}

fn type_name(data: &Container) -> String {
    match data.dtype().and_then(|t| t.to_descriptor()) {
        Ok(TypeDescriptor::Compound(CompoundType { fields, .. })) => {
            let fields: Vec<_> = fields
                .iter()
                .map(|f| format!("{}: {}", f.name, f.ty))
                .collect();
            format!("{{{}}}", fields.join(", "))
        }
        Ok(TypeDescriptor::Enum(e)) => {
            let members: Vec<_> = e
                .members
                .iter()
                .map(|m| format!("{} = {}", m.name, m.value))
                .collect();
            format!("enum{{{}}}", members.join(", "))
        }
        Ok(other) => other.to_string(),
        Err(error) => format!("unknown type ({error})"),
    }
}

/// The values, or some of them.
fn values(data: &Container, whole: bool) -> String {
    let result = match data.dtype().and_then(|t| t.to_descriptor()) {
        Ok(TypeDescriptor::Integer(_)) => numbers::<i64>(data, whole),
        Ok(TypeDescriptor::Unsigned(_) | TypeDescriptor::Enum(_)) => numbers::<u64>(data, whole),
        Ok(TypeDescriptor::Float(_)) => numbers::<f64>(data, whole),
        Ok(TypeDescriptor::Boolean) => numbers::<bool>(data, whole),
        Ok(TypeDescriptor::Compound(c)) => {
            let names: Vec<_> = c.fields.iter().map(|f| f.name.as_str()).collect();
            if names != ["r", "i"] {
                return "(not shown)".into();
            }
            numbers::<Complex64>(data, whole)
        }
        Ok(
            TypeDescriptor::FixedAscii(_)
            | TypeDescriptor::FixedUnicode(_)
            | TypeDescriptor::VarLenAscii
            | TypeDescriptor::VarLenUnicode,
        ) => {
            if data.size() > 1000 {
                return "(not shown)".into();
            }
            read_strings(data).map(|all| {
                let shown: Vec<_> = all.iter().take(MAX_VALUES).map(|s| shorten(s)).collect();
                let more = if all.len() > MAX_VALUES { ", ..." } else { "" };
                format!("{}{more}", shown.join(", "))
            })
        }
        _ => return "(not shown)".into(),
    };
    result.unwrap_or_else(|error| format!("ERROR: {error}"))
}

fn shorten(text: &str) -> String {
    let n = text.chars().count();
    if n <= MAX_TEXT {
        return format!("{text:?}");
    }
    let start: String = text.chars().take(MAX_TEXT).collect();
    format!("{start:?}... ({n} characters)")
}

/// `whole` is for attributes, of which HDF5 cannot read a part (nor are they large).
fn numbers<T: H5Type + std::fmt::Debug>(data: &Container, whole: bool) -> hdf5::Result<String> {
    let list = |v: &[T]| {
        v.iter()
            .map(|v| format!("{v:?}"))
            .collect::<Vec<_>>()
            .join(", ")
    };
    let shape = data.shape();
    if data.size() <= MAX_VALUES || whole {
        return Ok(list(&data.read_raw()?));
    }
    // The first row of the last dimension, and in vectors the other end too.
    let row = shape[shape.len() - 1];
    let count = row.min(MAX_VALUES / 2);
    let read = |columns: std::ops::Range<usize>| -> hdf5::Result<Vec<T>> {
        let mut selection: Vec<hdf5::SliceOrIndex> = vec![0.into(); shape.len() - 1];
        selection.push(columns.into());
        let values = data.read_slice_1d(hdf5::Hyperslab::from(selection))?;
        Ok(values.into_iter().collect())
    };
    if shape.len() == 1 {
        let (first, last) = (read(0..count)?, read(row - count..row)?);
        return Ok(format!("{}, ..., {}", list(&first), list(&last)));
    }
    Ok(format!("{}, ...", list(&read(0..count)?)))
}
