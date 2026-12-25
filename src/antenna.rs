//! Elevation pattern of NISAR's L-band antenna, as it was during an acquisition.
//!
//! The antenna has 12 feeds, each with a beam at another elevation. All of them transmit,
//! with amplitudes and phases that the radar measures and records. On receive, the radar
//! combines the channels digitally, following the echo across the swath with weights from
//! tables (*SweepSAR*). The gain and *phase* of what results vary along the range by
//! several dB and radians; focused data have to be divided by them.
//!
//! This follows `nisar/antenna/pattern.py`, `beamformer.py` and
//! `rx_channel_imbalance_helpers.py` of isce3 0.25.21, with which NISAR's RSLC products
//! are made. The two-way pattern at elevation `e` and range `r` is
//!
//! ```text
//! (Σ t[c] at[c] g[c](e)) (Σ w[c](r) i[c] ar[c] g[c](e))
//! ```
//!
//! with, for each channel `c`,
//! - `g`, the measured beam (`ANTPAT` file),
//! - `t`, the weight on transmit: the loop-back measurement of each pulse, relative to
//!   that of the path without amplifier (L0B),
//! - `w`, the weight on receive: which one the radar used at a time after the pulse
//!   follows from the recorded timing (L0B) and two tables (`INT_CAL` file),
//! - `i`, the imbalance of the receivers: gain of the low-noise amplifiers relative to
//!   the calibration tone (L0B),
//! - `at` and `ar`, adjustments determined on ground (`INT_CAL` file).

use std::{f64::consts::TAU, ops::Range, path::Path};

use hdf5::{File, H5Type};
use num_complex::{Complex32, Complex64};
use rayon::prelude::*;

use crate::{
    geometry::SPEED_OF_LIGHT,
    l0b::{self, CalType, ChannelId, L0bError, L0bFile, Result, unexpected},
    rslc::DopplerTable,
};

/// Time by which the radar applies its weights later than the recorded timing says, s;
/// `delay_ofs_dbf` in isce3's `focus.py`, which calls it a property of the instrument.
const BEAMFORMING_DELAY: f64 = -2.1474e-6;
/// Clock of the analogue-digital converters, Hz.
const ADC_CLOCK: f64 = 240e6;
/// Amplitude of the calibration tone that isce3 takes as 1 (`CALTONE_NORM`).
const TONE_AMPLITUDE: f64 = 2082.0;
/// Local oscillator, Hz.
const LOCAL_OSCILLATOR: f64 = 1200e6;
/// Channels of a digital processor (qFSP), of which there are three.
const PER_PROCESSOR: usize = 4;

/// Patterns of the 12 beams over elevation, on a common grid.
#[derive(Debug, Clone, PartialEq)]
struct Beams {
    /// First angle and spacing, rad.
    first: f64,
    spacing: f64,
    patterns: Vec<Vec<Complex64>>,
}

/// Linear interpolation in increasing `x`, zero outside.
fn interpolate(x: &[f64], y: &[Complex64], at: f64) -> Complex64 {
    if !(x[0]..=x[x.len() - 1]).contains(&at) {
        return Complex64::ZERO;
    }
    let after = x.partition_point(|&v| v <= at).clamp(1, x.len() - 1);
    let share = (at - x[after - 1]) / (x[after] - x[after - 1]);
    y[after - 1] * (1.0 - share) + y[after] * share
}

impl Beams {
    /// Puts beams on the grid isce3 uses, that of the first beam, from where that has
    /// fallen by 10 dB to where the last one has.
    fn new(cuts: &[(Vec<f64>, Vec<Complex64>)]) -> Self {
        /// Samples on both sides of the peak about 10 dB down, at least if possible.
        fn ends(pattern: &[Complex64]) -> (usize, usize) {
            let amplitude: Vec<f64> = pattern.iter().map(|v| v.norm()).collect();
            let peak = (0..amplitude.len()).fold(0, |best, i| {
                if amplitude[i] > amplitude[best] {
                    i
                } else {
                    best
                }
            });
            let level = amplitude[peak] * 10f64.powf(-0.5);
            let closest = |range: Range<usize>| {
                let off = |i: usize| (amplitude[i] - level).abs();
                range.reduce(|a, b| if off(b) < off(a) { b } else { a })
            };
            let mut left = closest(0..peak).unwrap_or(0);
            if left > 0 && amplitude[left] > level && amplitude[left - 1] <= level {
                left -= 1;
            }
            let mut right = closest(peak..amplitude.len()).unwrap_or(peak);
            if right + 1 < amplitude.len()
                && amplitude[right] > level
                && amplitude[right + 1] <= level
            {
                right += 1;
            }
            (left, right)
        }
        let (head, tail) = (&cuts[0], &cuts[cuts.len() - 1]);
        let first = head.0[ends(&head.1).0];
        let last = tail.0[ends(&tail.1).1];
        let steps = ((last - first) / (head.0[1] - head.0[0])).ceil();
        let spacing = (last - first) / steps;
        let resample = |(x, y): &(Vec<f64>, Vec<Complex64>)| {
            (0..=steps as usize)
                .map(|i| interpolate(x, y, first + i as f64 * spacing))
                .collect()
        };
        Self {
            first,
            spacing,
            patterns: cuts.iter().map(resample).collect(),
        }
    }

    /// The beams at `angle`, or at the end of the grid if that is outside.
    fn at(&self, angle: f64) -> impl Iterator<Item = Complex64> {
        let last = self.patterns[0].len() - 1;
        let place = ((angle - self.first) / self.spacing).clamp(0.0, last as f64);
        let i = (place as usize).min(last - 1);
        let share = place - i as f64;
        let value = move |p: &Vec<Complex64>| p[i] * (1.0 - share) + p[i + 1] * share;
        self.patterns.iter().map(value)
    }
}

/// Tables by which the radar chooses its weights on receive.
#[derive(Debug, Clone, PartialEq)]
struct ReceiveTables {
    /// Clock at which weights change, Hz.
    clock: f64,
    /// Per channel, the times (ticks after the window opens at `RD`) up to which each
    /// of the weights applies.
    switches: Vec<Vec<u32>>,
    weights: Vec<Vec<Complex64>>,
}

/// Position of the receive window of one channel, in ticks of the clock for windows.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Window {
    /// Time after the pulse at which the tables start.
    delay: i64,
    /// From there to the first sample.
    skip: i64,
    length: i64,
}

/// Weights on receive, over range.
#[derive(Debug, Clone, PartialEq)]
struct ReceiveWeights {
    near: f64,
    spacing: f64,
    /// `[range][channel]`, normalised over the channels.
    weights: Vec<Vec<Complex64>>,
}

impl ReceiveWeights {
    fn new(tables: &ReceiveTables, windows: &[Window], window_clock: f64) -> Self {
        let ticks = |v: i64| (v as f64 * (tables.clock / window_clock)).round_ties_even() as i64;
        // Positions are rounded, not lengths.
        let bounds: Vec<[i64; 3]> = windows
            .iter()
            .map(|w| {
                let start = w.delay + w.skip;
                [w.delay, start, start + w.length].map(ticks)
            })
            .collect();
        let first = bounds.iter().map(|b| b[1]).min().unwrap_or(0);
        let last = bounds.iter().map(|b| b[2]).max().unwrap_or(0).max(first);
        let weights = (first..last)
            .map(|tick| {
                let weight = |(c, &[origin, start, end]): (usize, &[i64; 3])| {
                    if !(start..end).contains(&tick) {
                        return Complex64::ZERO;
                    }
                    let since = tick - origin;
                    let index = tables.switches[c].partition_point(|&s| i64::from(s) < since);
                    tables.weights[c][index.min(tables.weights[c].len() - 1)]
                };
                let mut row: Vec<Complex64> = bounds.iter().enumerate().map(weight).collect();
                let norm = row.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt();
                if norm > 0.0 {
                    row.iter_mut().for_each(|v| *v /= norm);
                }
                row
            })
            .collect();
        let spacing = 0.5 * SPEED_OF_LIGHT / tables.clock;
        Self {
            near: first as f64 * spacing,
            spacing,
            weights,
        }
    }

    /// Those used for echoes from `range`; the first or last ones outside.
    fn at(&self, range: f64) -> Option<&Vec<Complex64>> {
        let last = self.weights.len().checked_sub(1)?;
        let index = ((range - self.near) / self.spacing).round_ties_even();
        self.weights.get(index.clamp(0.0, last as f64) as usize)
    }
}

/// Weights on transmit of all pulses, from the loop-back measurements `taps`
/// (`[pulse][channel]`).
fn transmit_weights(taps: &[Vec<Complex64>], cal_types: &[CalType]) -> Option<Vec<Vec<Complex64>>> {
    let of = |kind: CalType| -> Vec<usize> {
        (0..taps.len()).filter(|&i| cal_types[i] == kind).collect()
    };
    let (normal, bypass) = (of(CalType::Hpa), of(CalType::Bypass));
    let zero = |v: Complex64| v.norm() <= 1e-8;
    // The one of the sorted `from` nearest to `i`, the earlier one if there are two.
    let nearest = |from: &[usize], i: usize| -> Option<usize> {
        let after = from.partition_point(|&p| p < i);
        let candidates = [after.checked_sub(1), Some(after)].into_iter().flatten();
        let candidates = candidates.filter_map(|k| from.get(k).copied());
        candidates.min_by_key(|p| p.abs_diff(i))
    };

    let mut weights = taps.to_vec();
    for c in 0..taps.first()?.len() {
        let sound: Vec<usize> = (normal.iter().copied())
            .filter(|&i| !zero(taps[i][c]))
            .collect();
        for &i in normal.iter().filter(|&&i| zero(taps[i][c])) {
            weights[i][c] = taps[nearest(&sound, i)?][c];
        }
    }
    for (i, row) in weights.iter_mut().enumerate() {
        // The last measurement before, or the first one.
        let last = bypass.partition_point(|&p| p <= i).saturating_sub(1);
        if let Some(&reference) = bypass.get(last) {
            let reference = &taps[reference];
            if reference.iter().any(|&v| zero(v)) {
                return None;
            }
            for (w, r) in row.iter_mut().zip(reference) {
                *w /= r / reference[0];
            }
        }
    }
    let measured = weights.clone();
    for (i, kind) in cal_types.iter().enumerate() {
        if kind.is_noise_only() {
            weights[i].clone_from(&measured[nearest(&normal, i)?]);
        }
    }
    for row in &mut weights {
        let norm = row.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt();
        if !zero(norm.into()) {
            row.iter_mut().for_each(|v| *v /= norm);
        }
    }
    Some(weights)
}

/// Loop-back measurements and kinds of the pulses of one transmitted polarisation, if pulses in
/// H and V alternate (quad-pol). The telemetry then has a row for every pulse of either;
/// `own` are the rows of the pulses in question, `other` those of the pulses in the other
/// polarisation next to them. This is `chirpcorrelator_caltype_from_raw` of isce3.
///
/// Pulses without transmission are only among those of V in NISAR's products. The measurements
/// made then hold for both polarisations, so a pulse whose neighbour is one takes its row.
///
/// In the one product read, the receivers of the transmitted polarisation see a signal at `own`
/// that is 8 dB *weaker* than at `other`. It is `own` that is right nevertheless: with these the
/// cross-sections of corner reflectors agree to 0.2 or 0.3 dB, with the others they scatter by 1.5
/// (HH) and 4.7 dB (VV); see `docs/reflectors.md`.
fn deinterleave(
    taps: &[Vec<Complex64>],
    kinds: &[CalType],
    own: &[usize],
    other: &[usize],
) -> (Vec<Vec<Complex64>>, Vec<CalType>) {
    let row = |(i, &r): (usize, &usize)| {
        let silent = other.get(i).filter(|&&r| kinds[r].is_noise_only());
        let row = *silent.unwrap_or(&r);
        (taps[row].clone(), kinds[row])
    };
    own.iter().enumerate().map(row).unzip()
}

/// Mean over time of each channel of `rows` (`[pulse][channel]`), of the middle 90 %.
///
/// isce3 means to drop the pulses with the 5 % smallest and largest amplitudes. What it
/// does is drop the first and last 5 % *in time* (`_mean_2d` sorts the amplitudes, but
/// not the values it then selects from). The same is done here.
fn robust_mean(rows: &[Vec<Complex64>]) -> Vec<Complex64> {
    let (n, channels) = (rows.len(), rows.first().map_or(0, Vec::len));
    (0..channels)
        .map(|c| {
            let mut amplitude: Vec<f64> = rows.iter().map(|r| r[c].norm()).collect();
            amplitude.sort_unstable_by(f64::total_cmp);
            let quantile = |q: f64| {
                let place = q * (n - 1) as f64;
                let i = place as usize;
                let next = amplitude[(i + 1).min(n - 1)];
                amplitude[i] + (next - amplitude[i]) * (place - i as f64)
            };
            let (low, high) = (quantile(0.05), quantile(0.95));
            // Of the sorted amplitudes, so that `i` is not the row it belongs to.
            let chosen = (0..n).filter(|&i| (low..=high).contains(&amplitude[i]));
            let (sum, count) = chosen.fold((Complex64::ZERO, 0usize), |(sum, count), i| {
                (sum + rows[i][c], count + 1)
            });
            sum / count.max(1) as f64
        })
        .collect()
}

/// Removes jumps of more than half a turn.
fn unwrap(phases: &mut [f64]) {
    for i in 1..phases.len() {
        let step = phases[i] - phases[i - 1];
        phases[i] -= TAU * (step / TAU).round();
    }
}

fn median(values: &[f64]) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_unstable_by(f64::total_cmp);
    let n = sorted.len();
    0.5 * (sorted[(n - 1) / 2] + sorted[n / 2])
}

/// Delay of the data of each channel, s, from a phase between the processors that
/// differs by whole clock cycles. `offset` is the frequency at which the amplifiers were
/// measured minus that of the tone.
fn processor_delays(ratio: &[Complex64], offset: f64) -> Vec<f64> {
    if ratio.len() != 3 * PER_PROCESSOR {
        return vec![0.0; ratio.len()];
    }
    let mut phases: Vec<f64> = ratio
        .chunks(PER_PROCESSOR)
        .map(|four| {
            let mut phases: Vec<f64> = four.iter().map(|v| v.arg()).collect();
            unwrap(&mut phases);
            median(&phases)
        })
        .collect();
    unwrap(&mut phases);
    let reference = median(&phases);
    let per_tick = TAU * offset / ADC_CLOCK;
    let ticks = |p: &f64| ((p - reference) / per_tick).round_ties_even();
    let delays = phases.iter().map(|p| ticks(p) / ADC_CLOCK);
    delays
        .flat_map(|d| std::iter::repeat_n(d, PER_PROCESSOR))
        .collect()
}

/// The pattern at each time and range of one image.
#[derive(Debug, Clone, PartialEq)]
pub struct AntennaPattern {
    /// Beams for the transmitted and the received polarisation, active ones only.
    transmit: Beams,
    receive: Beams,
    /// `[pulse][channel]`, including the adjustments.
    transmit_weights: Vec<Vec<Complex64>>,
    receive_weights: Vec<ReceiveWeights>,
    /// Pulse from which each of `receive_weights` applies.
    changes: Vec<usize>,
    /// Imbalance times adjustment.
    receivers: Vec<Complex64>,
    /// Elevation angle over time and range, rad.
    elevation: DopplerTable,
}

/// Dataset with rows of 12 or another number of channels.
fn table<T: H5Type + Clone>(file: &File, path: &str, rows: usize) -> Result<Vec<Vec<T>>> {
    let data = l0b::dataset(file, path)?;
    let shape = data.shape();
    if shape.len() != 2 || shape[0] != rows || shape[1] == 0 {
        return Err(unexpected(path, format!("unexpected shape {shape:?}")));
    }
    let values: Vec<T> = data.read_raw().map_err(l0b::failed(path))?;
    Ok(values.chunks(shape[1]).map(<[T]>::to_vec).collect())
}

fn open(path: &Path) -> Result<File> {
    let name = path.display().to_string();
    File::open(path).map_err(l0b::failed(&name))
}

/// Beams of one polarisation from an `ANTPAT` file.
fn read_beams(file: &File, polarisation: char, active: &[usize]) -> Result<Beams> {
    let mut cuts = Vec::new();
    for channel in 1..=12 {
        let group = format!("/RX{channel:02}{polarisation}/elevation");
        let angles: Vec<f64> = l0b::vector(file, &format!("{group}/angle"), None)?;
        let path = format!("{group}/copol_pattern");
        let pattern: Vec<Complex64> = l0b::vector(file, &path, Some(angles.len()))?;
        if angles.len() < 2 || !angles.windows(2).all(|w| w[0] < w[1]) {
            return Err(unexpected(&path, "angles are not increasing"));
        }
        cuts.push((angles, pattern));
    }
    let mut beams = Beams::new(&cuts);
    beams.patterns = active.iter().map(|&c| beams.patterns[c].clone()).collect();
    Ok(beams)
}

/// Tables for all channels of one polarisation from an `INT_CAL` file.
fn read_tables(file: &File, polarisation: char) -> Result<ReceiveTables> {
    let group = format!("/{polarisation}POL");
    let (mut switches, mut weights) = (Vec::new(), Vec::new());
    for set in 1..=3 {
        let path = format!("{group}/timeToAngle/switchIndexSet{set}");
        let times: Vec<u32> = l0b::vector(file, &path, None)?;
        let path = format!("{group}/angleToCoefficient/coefSet{set}");
        let rows: Vec<Vec<Complex32>> = table(file, &path, PER_PROCESSOR)?;
        if rows[0].len() != times.len() {
            return Err(unexpected(&path, "does not match the time table"));
        }
        for row in rows {
            switches.push(times.clone());
            weights.push(
                row.iter()
                    .map(|v| Complex64::new(v.re.into(), v.im.into()))
                    .collect(),
            );
        }
    }
    let clock = l0b::number(file, &format!("{group}/timeToAngle/samplingRate"))?;
    Ok(ReceiveTables {
        clock,
        switches,
        weights,
    })
}

/// Loop-back measurements of the 12 channels at one of the three taps (1 to 3) of the
/// correlator.
fn read_taps(file: &L0bFile, id: ChannelId, tap: usize) -> Result<Vec<Vec<Complex64>>> {
    let group = file.path(&format!("RRSD/highRateTelemetry/tx{}/rx{}", id.tx, id.rx));
    let mut rows: Vec<Vec<Complex64>> = Vec::new();
    for channel in 0..12 {
        let part = |letter: char| -> Result<Vec<i16>> {
            let name = format!("CHIRP_CORRELATOR_{letter}{tap}_{}{:02}", id.rx, channel + 1);
            let path = format!("{group}/QFSP{}/{name}", channel / PER_PROCESSOR);
            let length = (!rows.is_empty()).then_some(rows.len());
            l0b::vector(file.hdf5(), &path, length)
        };
        let (re, im) = (part('I')?, part('Q')?);
        rows.resize(re.len(), Vec::new());
        for ((row, re), im) in rows.iter_mut().zip(re).zip(im) {
            row.push(Complex64::new(re.into(), im.into()));
        }
    }
    Ok(rows)
}

fn read_cal_types(file: &L0bFile, id: ChannelId) -> Result<Vec<CalType>> {
    let group = file.path(&format!("RRSD/highRateTelemetry/tx{}/rx{}", id.tx, id.rx));
    let path = format!("{group}/QFSP0/CP_CAL_TYPE_{}0", id.rx);
    let codes: Vec<u8> = l0b::vector(file.hdf5(), &path, None)?;
    Ok(codes.into_iter().map(CalType::from_code).collect())
}

/// Rows of the telemetry of all `total` pulses that belong to those of the polarisation `id.tx`
/// and to those of the other one, from the counters of the pulses. `None` if these are not two
/// sets that make up all rows.
fn alternating_rows(
    file: &L0bFile,
    id: ChannelId,
    total: usize,
) -> Result<Option<(Vec<usize>, Vec<usize>)>> {
    let counters = |tx: char| -> Result<Option<Vec<u32>>> {
        let path = format!(
            "RRSD/swaths/frequency{}/tx{tx}/rangeLineIndex",
            id.frequency
        );
        l0b::optional(l0b::vector(file.hdf5(), &file.path(&path), None))
    };
    let other = if id.tx == 'H' { 'V' } else { 'H' };
    let (Some(own), Some(other)) = (counters(id.tx)?, counters(other)?) else {
        return Ok(None);
    };
    Ok(rows_of(&own, &other, total))
}

/// See [`alternating_rows`].
fn rows_of(own: &[u32], other: &[u32], total: usize) -> Option<(Vec<usize>, Vec<usize>)> {
    let first = *own.iter().chain(other).min()?;
    let rows = |counters: &[u32]| -> Vec<usize> {
        counters.iter().map(|&c| (c - first) as usize).collect()
    };
    let (own, other) = (rows(own), rows(other));
    let mut all: Vec<usize> = own.iter().chain(&other).copied().collect();
    all.sort_unstable();
    all.into_iter().eq(0..total).then_some((own, other))
}

/// Frequency of the tone the radar feeds into its receivers, Hz, from telemetry.
pub fn calibration_tone(file: &L0bFile, id: ChannelId) -> Result<f64> {
    let name = format!("DRT/MISC/CP_IFSW_CALTONE_PHASE_STEP_{}", id.rx);
    let path = file.path(&format!("RRSD/lowRateTelemetry/{name}"));
    let steps: Vec<u32> = l0b::vector(file.hdf5(), &path, None)?;
    if steps.is_empty() {
        return Err(unexpected(&path, "is empty"));
    }
    let steps: Vec<f64> = steps.into_iter().map(f64::from).collect();
    Ok(median(&steps) / 2f64.powi(32) * ADC_CLOCK + LOCAL_OSCILLATOR)
}

/// Rows of the listed channels (counted from 0).
fn select(rows: &[Vec<Complex64>], channels: &[usize]) -> Vec<Vec<Complex64>> {
    let row = |r: &Vec<Complex64>| channels.iter().map(|&c| r[c]).collect();
    rows.iter().map(row).collect()
}

/// Gains of all receivers relative to each other.
fn receiver_imbalance(
    file: &L0bFile,
    id: ChannelId,
    tone: &[Complex64],
    active: &[usize],
    second_band: bool,
) -> Result<Vec<Complex64>> {
    let kinds = read_cal_types(file, id)?;
    let chosen = [CalType::Lna, CalType::Bypass]
        .map(|kind| (0..kinds.len()).filter(|&i| kinds[i] == kind).collect());
    let [amplifier, bypass]: [Vec<usize>; 2] = chosen;
    let chosen = if amplifier.is_empty() {
        bypass
    } else {
        amplifier
    };
    if chosen.is_empty() {
        let reason = format!("{id} has no measurement of the receivers");
        return Err(L0bError::Request(reason));
    }
    let mut taps = Vec::new();
    for tap in 1..=3 {
        let rows = read_taps(file, id, tap)?;
        let rows: Vec<_> = chosen
            .iter()
            .filter_map(|&i| rows.get(i).cloned())
            .collect();
        taps.push(robust_mean(&rows));
    }
    let gain: Vec<Complex64> = (0..tone.len())
        .map(|c| {
            let strongest = taps.iter().map(|t| t[c].norm()).fold(0.0, f64::max);
            Complex64::from_polar(strongest, taps[1][c].arg())
        })
        .collect();
    let mut ratio: Vec<Complex64> = gain.iter().zip(tone).map(|(g, t)| g / t).collect();
    if second_band {
        // The amplifiers are measured at the frequency of the first band only.
        let centre = |frequency| -> Result<f64> {
            Ok(file
                .channel(ChannelId { frequency, ..id })?
                .centre_frequency())
        };
        let (first, second) = (centre('A')?, centre('B')?);
        let delays = processor_delays(&ratio, first - calibration_tone(file, id)?);
        for (r, delay) in ratio.iter_mut().zip(delays) {
            *r *= Complex64::cis(TAU * (second - first) * delay);
        }
    }
    let count = active.len() as f64;
    let tone_power = active.iter().map(|&c| tone[c].norm_sqr()).sum::<f64>() / count;
    let mut phases: Vec<f64> = active.iter().map(|&c| gain[c].arg()).collect();
    unwrap(&mut phases);
    let largest = ratio.iter().map(|r| r.norm()).fold(0.0, f64::max);
    let amplitude = tone_power.sqrt() / TONE_AMPLITUDE * largest;
    let scale = Complex64::from_polar(amplitude, phases.iter().sum::<f64>() / count);
    if !(scale.norm() > 0.0 && scale.is_finite()) {
        let reason = format!("the measurements of the receivers of {id} are not usable");
        return Err(L0bError::Request(reason));
    }
    Ok(ratio.into_iter().map(|r| r / scale).collect())
}

impl AntennaPattern {
    /// Pattern for the image `id` of `file`, from the files `ANTPAT` and `INT_CAL`.
    /// `elevation` is the table from [`crate::pointing::Geometry::elevation`].
    pub fn open(
        file: &L0bFile,
        id: ChannelId,
        antenna: &Path,
        instrument: &Path,
        elevation: DopplerTable,
    ) -> Result<Self> {
        if !"HV".contains(id.tx) {
            let reason = format!("no antenna pattern for the polarisation of {id}");
            return Err(L0bError::Request(reason));
        }
        let (antenna, instrument) = (open(antenna)?, open(instrument)?);
        let channel = file.channel(id)?;
        let n = channel.n_pulses();
        // With two bands, their pulses are sent one after the other.
        let first_band = ChannelId {
            frequency: 'A',
            ..id
        };
        let second_band = id.frequency == 'B' && file.channels()?.contains(&first_band);
        let between = if second_band {
            let first = file.channel(first_band)?;
            2.0 * (channel.slant_range(0) - first.slant_range(0)) / SPEED_OF_LIGHT
        } else {
            0.0
        };

        let h5 = file.hdf5();
        let sent = file.path(&format!(
            "RRSD/swaths/frequency{}/tx{}",
            id.frequency, id.tx
        ));
        let received = format!("{sent}/rx{}", id.rx);
        let active = |path: String| -> Result<Vec<usize>> {
            let list: Vec<i8> = l0b::vector(h5, &path, None)?;
            let valid = !list.is_empty() && list.iter().all(|c| (1..=12).contains(c));
            if !valid {
                return Err(unexpected(&path, format!("channels {list:?}")));
            }
            Ok(list.into_iter().map(|c| c as usize - 1).collect())
        };
        let senders = active(format!("{sent}/listOfTxTRMs"))?;
        let listeners = active(format!("{received}/listOfRxTRMs"))?;
        let adjustment = |side: &str, polarisation: char| -> Result<Vec<Complex64>> {
            let group = format!("/{polarisation}POL/channelAdjustment/{side}");
            let own = format!("{group}/amplitudeB");
            let common = format!("{group}/amplitude");
            let own = if second_band {
                l0b::optional(l0b::vector(&instrument, &own, Some(12)))?
            } else {
                None
            };
            let own = match own {
                Some(own) => Some(own),
                None => l0b::optional(l0b::vector(&instrument, &common, Some(12)))?,
            };
            Ok(own.unwrap_or_else(|| vec![Complex64::ONE; 12]))
        };

        // What was sent is measured with the co-polarised receivers.
        let copolar = ChannelId { rx: id.tx, ..id };
        let mut taps = select(&read_taps(file, copolar, 2)?, &senders);
        let mut kinds = read_cal_types(file, copolar)?;
        if taps.len() != n && kinds.len() == taps.len() {
            let alternating = alternating_rows(file, id, taps.len())?;
            if let Some((own, other)) = alternating {
                (taps, kinds) = deinterleave(&taps, &kinds, &own, &other);
            }
        }
        let mut sent_weights = Some(taps)
            .filter(|t| t.len() == n && kinds.len() == n)
            .and_then(|taps| transmit_weights(&taps, &kinds))
            .ok_or_else(|| {
                let reason = format!("the measurements of the transmitters of {id} are not usable");
                L0bError::Request(reason)
            })?;
        let adjust = adjustment("tx", id.tx)?;
        for row in &mut sent_weights {
            for (w, &c) in row.iter_mut().zip(&senders) {
                *w *= adjust[c];
            }
        }

        let path = format!("{received}/caltone");
        let tone: Vec<Vec<Complex32>> = table(h5, &path, n)?;
        let wide = |v: &Complex32| Complex64::new(v.re.into(), v.im.into());
        let tone: Vec<Vec<Complex64>> = tone.iter().map(|r| r.iter().map(wide).collect()).collect();
        let tone = robust_mean(&tone);
        if tone.len() != 12 {
            return Err(unexpected(&path, "not 12 channels"));
        }
        let imbalance = receiver_imbalance(file, id, &tone, &listeners, second_band)?;
        let adjust = adjustment("rx", id.rx)?;
        let receivers = listeners.iter().map(|&c| imbalance[c] * adjust[c]);

        let tables = read_tables(&instrument, id.rx)?;
        let window_clock = l0b::number(h5, &format!("{received}/sampleRateDBF"))?;
        let late = ((between + BEAMFORMING_DELAY) * window_clock).round_ties_even() as i64;
        let timing = |name: &str| table::<u32>(h5, &format!("{received}/{name}"), n);
        let (rd, wd, wl) = (timing("RD")?, timing("WD")?, timing("WL")?);
        let mut changes = Vec::new();
        for i in 0..n {
            let same = |t: &Vec<Vec<u32>>| i > 0 && t[i] == t[i - 1];
            if !(same(&rd) && same(&wd) && same(&wl)) {
                changes.push(i);
            }
        }
        let active_tables = ReceiveTables {
            clock: tables.clock,
            switches: listeners
                .iter()
                .map(|&c| tables.switches[c].clone())
                .collect(),
            weights: listeners
                .iter()
                .map(|&c| tables.weights[c].clone())
                .collect(),
        };
        let receive_weights = changes
            .iter()
            .map(|&i| {
                let window = |&c: &usize| Window {
                    delay: i64::from(rd[i][c]) + late,
                    skip: wd[i][c].into(),
                    length: wl[i][c].into(),
                };
                let windows: Vec<Window> = listeners.iter().map(window).collect();
                // Pulses that were not received properly have nonsense here.
                let longest = 0.02 * window_clock;
                let sound = |w: &Window| {
                    let end = w.delay + w.skip + w.length;
                    w.delay >= 0 && w.length > 0 && (end as f64) < longest
                };
                if windows.iter().all(sound) {
                    ReceiveWeights::new(&active_tables, &windows, window_clock)
                } else {
                    ReceiveWeights {
                        near: 0.0,
                        spacing: 1.0,
                        weights: Vec::new(),
                    }
                }
            })
            .collect();
        Ok(Self {
            transmit: read_beams(&antenna, id.tx, &senders)?,
            receive: read_beams(&antenna, id.rx, &listeners)?,
            transmit_weights: sent_weights,
            receive_weights,
            changes,
            receivers: receivers.collect(),
            elevation,
        })
    }

    /// Weights on receive of a pulse.
    fn weights_for(&self, pulse: usize) -> &ReceiveWeights {
        let after = self.changes.partition_point(|&p| p <= pulse);
        &self.receive_weights[after.max(1) - 1]
    }

    /// Two-way pattern of `pulse`, sent at `time`, for echoes from `ranges`. `None` if
    /// the timing of the pulse was not recorded properly.
    pub fn two_way(&self, pulse: usize, time: f64, ranges: &[f64]) -> Option<Vec<Complex64>> {
        let sent = &self.transmit_weights[pulse];
        let weights = self.weights_for(pulse);
        let value = |&range: &f64| {
            let angle = self.elevation.value(time, range);
            let outward: Complex64 = self.transmit.at(angle).zip(sent).map(|(g, t)| g * t).sum();
            let weights = weights.at(range)?;
            let back = self.receive.at(angle).zip(weights).zip(&self.receivers);
            let back: Complex64 = back.map(|((g, w), i)| g * w * i).sum();
            Some(outward * back)
        };
        ranges.iter().map(value).collect()
    }

    /// Divides range-compressed pulses by the pattern. `row` holds the echoes from
    /// ranges `near + i spacing` of each of the given pulses, one after the other.
    pub(crate) fn remove(
        &self,
        pulses: &[(usize, f64)],
        (near, spacing): (f64, f64),
        data: &mut [Complex32],
    ) {
        /// Pulses over which the elevation of a range hardly changes: 0.02 s.
        const TOGETHER: usize = 32;
        let len = data.len() / pulses.len().max(1);
        data.par_chunks_mut(TOGETHER * len)
            .zip(pulses.par_chunks(TOGETHER))
            .for_each(|(rows, pulses)| {
                let time = pulses[pulses.len() / 2].1;
                let ranges: Vec<f64> = (0..len).map(|i| near + i as f64 * spacing).collect();
                let angles = ranges.iter().map(|&r| self.elevation.value(time, r));
                let beams: Vec<(Vec<Complex64>, Vec<Complex64>)> = angles
                    .map(|a| {
                        let back = self.receive.at(a).zip(&self.receivers);
                        (
                            self.transmit.at(a).collect(),
                            back.map(|(g, i)| g * i).collect(),
                        )
                    })
                    .collect();
                for (row, &(pulse, _)) in rows.chunks_mut(len).zip(pulses) {
                    let sent = &self.transmit_weights[pulse];
                    let weights = self.weights_for(pulse);
                    for ((v, range), (outward, back)) in row.iter_mut().zip(&ranges).zip(&beams) {
                        let Some(weights) = weights.at(*range) else {
                            *v = Complex32::ZERO;
                            continue;
                        };
                        let dot = |a: &[Complex64], b: &[Complex64]| -> Complex64 {
                            a.iter().zip(b).map(|(a, b)| a * b).sum()
                        };
                        let gain = dot(outward, sent) * dot(back, weights);
                        let inverse = if gain.norm_sqr() > 0.0 {
                            gain.inv()
                        } else {
                            Complex64::ZERO
                        };
                        *v *= Complex32::new(inverse.re as f32, inverse.im as f32);
                    }
                }
            });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: Complex64, b: Complex64) -> bool {
        (a - b).norm() < 1e-9
    }

    /// Beams 2 degrees wide at -3, 0 and 3 degrees, each with a phase of its own.
    fn cuts() -> Vec<(Vec<f64>, Vec<Complex64>)> {
        let beam = |c: usize| {
            let angles: Vec<f64> = (-100..=100).map(|i| f64::from(i) * 0.1).collect();
            let centre = 3.0 * c as f64 - 3.0;
            let value = |a: &f64| Complex64::from_polar(f64::exp(-(a - centre).powi(2)), c as f64);
            let pattern = angles.iter().map(value).collect();
            (angles, pattern)
        };
        (0..3).map(beam).collect()
    }

    #[test]
    fn beams_share_a_grid_between_the_10_db_points() {
        let cuts = cuts();
        let beams = Beams::new(&cuts);
        // The amplitude is down by 10 dB at 1.073 from the centre.
        let last = beams.first + beams.spacing * (beams.patterns[0].len() - 1) as f64;
        assert!((beams.first + 4.1).abs() < 1e-9, "{}", beams.first);
        assert!((last - 4.1).abs() < 1e-9, "{last}");
        for angle in [-3.0, 0.25, 2.0] {
            for (value, (x, y)) in beams.at(angle).zip(&cuts) {
                // Twice interpolated, as the new grid need not hit the old one.
                assert!((value - interpolate(x, y, angle)).norm() < 5e-3);
            }
        }
        // Constant beyond the ends.
        let mut ends = beams.at(-20.0).zip(beams.at(beams.first));
        assert!(ends.all(|(a, b)| close(a, b)));
    }

    #[test]
    fn transmitters_are_relative_to_the_path_without_them() {
        use CalType::{Bypass, Hpa, Lna, Unknown};
        let c = |re: f64, im: f64| Complex64::new(re, im);
        let bypass = vec![c(0.0, 2.0), c(2.0, 0.0)];
        let sent = vec![c(3.0, 0.0), c(0.0, 4.0)];
        let taps = [
            bypass,
            sent.clone(),
            vec![c(9.0, 0.0), c(9.0, 0.0)],
            vec![c(0.0, 0.0), c(0.0, 4.0)],
            vec![c(4.0, 0.0), c(0.0, 3.0)],
        ];
        let kinds = [Bypass, Hpa, Lna, Hpa, Unknown(255)];
        let weights = transmit_weights(&taps, &kinds).unwrap();
        // The second channel relative to the first is -j in the bypass.
        let expected = [c(0.6, 0.0), c(-0.8, 0.0)];
        // A pulse without transmission takes the weights of the nearest, and a zero is
        // replaced by the nearest measurement of the channel.
        for row in &weights[..4] {
            assert!(close(row[0], expected[0]) && close(row[1], expected[1]));
        }
        assert!(close(weights[4][1], c(-0.6, 0.0)));
        assert!(transmit_weights(&taps[2..3], &[Lna]).is_none());
    }

    /// Telemetry of pulses that alternate between V and H, as in a quad-pol product.
    #[test]
    fn alternating_pulses_are_told_apart() {
        use CalType::{Bypass, Hpa, Lna};
        let c = |v: f64| vec![Complex64::new(v, 0.0)];
        // Rows 0, 2, ... are counted as those of V. Row 2 is a measurement without
        // transmission, and so is row 6.
        let (v, h) = (vec![7, 9, 11, 13, 15], vec![8, 10, 12, 14]);
        let (own, other) = rows_of(&h, &v, 9).unwrap();
        assert_eq!(
            (&own[..], &other[..]),
            (&[1, 3, 5, 7][..], &[0, 2, 4, 6, 8][..])
        );
        assert_eq!(rows_of(&h, &v, 8), None);
        assert_eq!(rows_of(&h, &h, 8), None);
        let kinds = [Hpa, Hpa, Bypass, Hpa, Hpa, Hpa, Lna, Hpa, Hpa];
        let taps: Vec<_> = (0..9).map(|i| c(f64::from(i))).collect();
        let (rows, found) = deinterleave(&taps, &kinds, &own, &other);
        assert_eq!(rows, [1.0, 2.0, 5.0, 6.0].map(c));
        assert_eq!(found, [Hpa, Bypass, Hpa, Lna]);
        // The pulses of V, of which there is one more.
        let (rows, found) = deinterleave(&taps, &kinds, &other, &own);
        assert_eq!(rows, [0.0, 2.0, 4.0, 6.0, 8.0].map(c));
        assert_eq!(found, [Hpa, Bypass, Hpa, Lna, Hpa]);
    }

    #[test]
    fn receive_weights_follow_the_timing() {
        // Weights change at ticks 3 and 6 after the tables start.
        let weight = |c: usize| (1..=3).map(move |k| Complex64::new((10 * c + k) as f64, 0.0));
        let tables = ReceiveTables {
            clock: 1e6,
            switches: vec![vec![3, 6, 100]; 2],
            weights: (0..2).map(|c| weight(c).collect()).collect(),
        };
        // In ticks of 0.2 µs. The second channel is on later.
        let window = |delay, skip, length| Window {
            delay,
            skip,
            length,
        };
        let windows = [window(500, 10, 40), window(520, 10, 40)];
        let w = ReceiveWeights::new(&tables, &windows, 5e6);
        let tick = 0.5 * SPEED_OF_LIGHT / 1e6;
        assert!((w.near - 102.0 * tick).abs() < 1e-6);
        assert_eq!(w.weights.len(), 12);
        let ratio = |i: usize| {
            let row = w.at((100 + i) as f64 * tick).unwrap();
            assert!((row.iter().map(|v| v.norm_sqr()).sum::<f64>() - 1.0).abs() < 1e-12);
            row[1].re / row[0].re
        };
        // Until its window opens, the second channel does not count.
        assert_eq!(ratio(3), 0.0);
        assert!((ratio(6) - 11.0 / 2.0).abs() < 1e-12);
        assert!((ratio(7) - 11.0 / 3.0).abs() < 1e-12);
        assert!((ratio(8) - 12.0 / 3.0).abs() < 1e-12);
        // Outside, the nearest.
        assert_eq!(w.at(0.0), w.at(102.0 * tick));
    }

    #[test]
    fn delays_between_processors_are_whole_cycles() {
        let offset = 14.1e6;
        let ratio: Vec<Complex64> = (0..12)
            .map(|c| {
                let late = if c / 4 == 1 { 2.0 } else { 0.0 };
                Complex64::cis(TAU * offset * late / ADC_CLOCK + 0.02 * f64::from(c))
            })
            .collect();
        let delays = processor_delays(&ratio, offset);
        assert_eq!(delays[..4], [0.0; 4]);
        assert_eq!(delays[4..8], [2.0 / ADC_CLOCK; 4]);
        assert_eq!(delays[8..], [0.0; 4]);
    }

    #[test]
    fn means_leave_out_both_ends() {
        let mut rows: Vec<Vec<Complex64>> = (0..101)
            .map(|i| vec![Complex64::new(1.0 + 1e-6 * f64::from(i), 0.0)])
            .collect();
        rows[0][0] = Complex64::new(1e6, 0.0);
        assert!((robust_mean(&rows)[0].re - 1.0).abs() < 1e-3);
    }
}
