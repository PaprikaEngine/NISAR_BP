//! Removal of narrow-band signals from raw data: the radar's own calibration tone, and
//! interference from transmitters on the ground.
//!
//! These are the methods, with their parameters, that NISAR's RSLC products of 2026 are
//! made with (isce3 0.25.21): `isce3/focus/caltone.py` for the tone, and
//! `isce3/signal/rfi_tone_rank.py`, called `tone-rank` there, for interference.
//!
//! *Tone rank* looks at the spectra of short pieces (1024 samples) of each pulse. The
//! power of radar echoes in a spectral bin, over a block of 512 pulses, is distributed
//! exponentially, with a mean that the median tells even if some bins are disturbed. What
//! is too loud to belong to that distribution is replaced by the same bin of the
//! neighbouring pulses.
//!
//! Blocks lie at fixed places in the image. A part of it is therefore cleaned exactly as
//! it would be with the whole.

use std::{f64::consts::TAU, ops::Range, sync::Arc};

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;
use rustfft::{Fft, FftPlanner};

/// Window for the calibration tone, samples.
const TONE_WINDOW: usize = 64;

/// Half-overlapping windows of `2 half` samples over `total` samples. Window `j` is
/// centred at sample `j half`; those at the ends are cut off.
#[derive(Debug, Clone, Copy)]
struct Windows {
    half: usize,
    total: usize,
}

impl Windows {
    /// Window `j`.
    fn get(self, j: usize) -> Range<usize> {
        let centre = j * self.half;
        centre.saturating_sub(self.half)..(centre + self.half).min(self.total)
    }

    /// Weight of sample `i` in window `j`; those of all windows add up to 1.
    fn weight(self, j: usize, i: usize) -> f64 {
        let from_centre = i as f64 - (j * self.half) as f64;
        0.5 + 0.5 * (0.5 * TAU * from_centre / self.half as f64).cos()
    }

    /// The windows that contain any of `samples`.
    fn over(self, samples: &Range<usize>) -> Range<usize> {
        samples.start / self.half..(samples.end - 1) / self.half + 2
    }

    /// All samples of [`Self::over`].
    #[cfg(any(test, feature = "hdf5"))]
    fn span(self, samples: &Range<usize>) -> Range<usize> {
        let windows = self.over(samples);
        self.get(windows.start).start..self.get(windows.end - 1).end
    }
}

/// Samples needed to clean `samples` of the tone.
#[cfg(any(test, feature = "hdf5"))]
fn tone_span(samples: &Range<usize>, total: usize) -> Range<usize> {
    Windows {
        half: TONE_WINDOW / 2,
        total,
    }
    .span(samples)
}

/// Subtracts a tone of slowly varying amplitude from the piece `samples` of a pulse of
/// `total` samples. `frequency` is in cycles per sample.
///
/// The amplitude is the mean over windows of 64 samples. Only samples whose windows are
/// all within the piece come out as they would from the whole pulse.
pub fn remove_tone(pulse: &mut [Complex32], samples: Range<usize>, total: usize, frequency: f64) {
    assert_eq!(pulse.len(), samples.len());
    if pulse.is_empty() {
        return;
    }
    let windows = Windows {
        half: TONE_WINDOW / 2,
        total,
    };
    // A real tone turns with exp(+j 2π f i).
    let tone: Vec<Complex64> = samples
        .clone()
        .map(|i| Complex64::cis(TAU * (frequency * i as f64).fract()))
        .collect();
    let mut model = vec![Complex64::ZERO; pulse.len()];
    for j in windows.over(&samples) {
        let window = windows.get(j);
        let part = window.start.max(samples.start)..window.end.min(samples.end);
        let (mut sum, mut weights) = (Complex64::ZERO, 0.0);
        for i in part.clone() {
            let (k, w) = (i - samples.start, windows.weight(j, i));
            let v = Complex64::new(pulse[k].re.into(), pulse[k].im.into());
            sum += v * tone[k].conj() * w;
            weights += w;
        }
        if weights > 0.0 {
            for i in part {
                let k = i - samples.start;
                model[k] += sum / weights * tone[k] * windows.weight(j, i);
            }
        }
    }
    for (v, m) in pulse.iter_mut().zip(model) {
        *v -= Complex32::new(m.re as f32, m.im as f32);
    }
}

/// Parameters of the detection of interference. The default is that of NISAR's RSLC
/// products.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ToneRank {
    /// Pulses and samples of a block. The number of samples has to be even.
    pub pulses: usize,
    pub samples: usize,
    /// Share of undisturbed bins that are taken for disturbed.
    pub false_positive_rate: f64,
    /// Rank, from 0 to 1, of the power that the mean is estimated from.
    pub quantile: f64,
    /// Share of the spectrum that contains echoes.
    pub bandwidth: f64,
    /// Pulses that miss more than this share of a block are not used to repair others.
    pub largest_gap: f64,
}

impl Default for ToneRank {
    fn default() -> Self {
        Self {
            pulses: 512,
            samples: 1024,
            false_positive_rate: 0.0005,
            quantile: 0.5,
            bandwidth: 5.0 / 6.0,
            largest_gap: 0.5,
        }
    }
}

/// What was found in one block.
#[derive(Debug, Clone, PartialEq)]
pub struct Interference {
    /// Samples of the block.
    pub samples: Range<usize>,
    /// Estimated mean power of a spectral bin without interference.
    pub mean: f64,
    /// Power of the interference relative to the rest.
    pub ratio: f64,
    /// Share of pulses disturbed, by frequency, in the order of the transform.
    pub hits: Vec<f32>,
}

/// Some pulses that are cleaned together.
pub struct Pulses<'a> {
    pub times: &'a [f64],
    /// Valid samples of each pulse, counted from the start of the image.
    pub valid: &'a [Vec<Range<usize>>],
    /// Samples the data hold, and samples of the image.
    pub samples: Range<usize>,
    pub total: usize,
}

impl ToneRank {
    fn windows(&self, total: usize) -> Windows {
        Windows {
            half: self.samples / 2,
            total,
        }
    }

    /// Repairs a block of pulses, the rows of `data`, in place, and reports on each
    /// block of samples in it. `doppler(time, sample)` is the Doppler centroid, Hz.
    ///
    /// Only samples whose windows are all within `pulses.samples` are meaningful
    /// afterwards.
    ///
    /// # Panics
    /// If the dimensions do not fit together.
    pub fn clean(
        &self,
        data: &mut [Complex32],
        pulses: &Pulses,
        doppler: impl Fn(f64, usize) -> f64 + Sync,
    ) -> Vec<Interference> {
        let (n, width) = (pulses.times.len(), pulses.samples.len());
        assert!(n >= 2 && width > 0 && self.samples >= 2 && self.samples.is_multiple_of(2));
        assert_eq!(pulses.valid.len(), n);
        assert_eq!(data.len(), n * width);
        let windows = self.windows(pulses.total);
        let mut planner = FftPlanner::new();
        let (forward, inverse) = (
            planner.plan_fft_forward(self.samples),
            planner.plan_fft_inverse(self.samples),
        );
        let time = pulses.times.iter().sum::<f64>() / n as f64;
        let input = &*data;
        let blocks: Vec<(Interference, Vec<Complex32>)> = windows
            .over(&pulses.samples)
            .into_par_iter()
            .map(|j| {
                let window = windows.get(j);
                let part =
                    window.start.max(pulses.samples.start)..window.end.min(pulses.samples.end);
                let weights: Vec<f32> = part.clone().map(|i| windows.weight(j, i) as f32).collect();
                let mut block = vec![Complex32::ZERO; n * self.samples];
                let from = part.start - pulses.samples.start;
                for (out, row) in block
                    .chunks_exact_mut(self.samples)
                    .zip(input.chunks_exact(width))
                {
                    for ((o, v), w) in out.iter_mut().zip(&row[from..]).zip(&weights) {
                        *o = v * w;
                    }
                }
                let usable: Vec<bool> = (pulses.valid.iter())
                    .map(|valid| {
                        let inside = |r: &Range<usize>| {
                            r.end.min(part.end).saturating_sub(r.start.max(part.start))
                        };
                        let missing = part.len() - valid.iter().map(inside).sum::<usize>();
                        missing as f64 / part.len() as f64 <= self.largest_gap
                    })
                    .collect();
                let hertz = doppler(time, (part.start + part.end) / 2);
                let found = self.repair(&mut block, pulses.times, &usable, hertz, &forward);
                inverse.process(&mut block);
                (
                    Interference {
                        samples: part,
                        ..found
                    },
                    block,
                )
            })
            .collect();
        data.fill(Complex32::ZERO);
        let scale = 1.0 / self.samples as f32;
        for (found, block) in &blocks {
            let from = found.samples.start - pulses.samples.start;
            let len = found.samples.len();
            for (row, repaired) in data
                .chunks_exact_mut(width)
                .zip(block.chunks_exact(self.samples))
            {
                for (o, v) in row[from..][..len].iter_mut().zip(repaired) {
                    *o += v * scale;
                }
            }
        }
        blocks.into_iter().map(|(found, _)| found).collect()
    }

    /// Transforms the rows of `block` and replaces what is too loud.
    fn repair(
        &self,
        block: &mut [Complex32],
        times: &[f64],
        usable: &[bool],
        doppler: f64,
        forward: &Arc<dyn Fft<f32>>,
    ) -> Interference {
        let (n, bins) = (times.len(), self.samples);
        forward.process(block);
        let mut power: Vec<f32> = block.iter().map(|v| v.norm_sqr()).collect();
        let rank = (self.quantile * power.len() as f64).round_ties_even() as usize;
        let mut sorted = power.clone();
        let (_, &mut typical, _) = sorted.select_nth_unstable_by(rank, f32::total_cmp);
        let mut found = Interference {
            samples: 0..0,
            mean: 0.0,
            ratio: 0.0,
            hits: vec![0.0; bins],
        };
        if typical == 0.0 {
            return found;
        }
        // Power, in units of the mean, exceeded by the share `p` of all bins.
        let exceeded = |p: f64| -(p / self.bandwidth).ln();
        found.mean = f64::from(typical) / exceeded(1.0 - self.quantile);
        let threshold = (found.mean * exceeded(self.false_positive_rate)) as f32;
        let (mut loud, mut count, mut rest) = (0.0, 0usize, 0.0);
        for &p in &power {
            if p >= threshold {
                loud += f64::from(p);
                count += 1;
            } else {
                rest += f64::from(p);
            }
        }
        // Echoes are there as well where it is loud.
        let hidden = count as f64 * found.mean;
        found.ratio = (loud - hidden) / (rest + hidden);

        // From here on, `power` only tells which bins can serve to repair others.
        let phasors: Vec<Complex32> = (times.iter())
            .map(|t| Complex64::cis(-TAU * (doppler * (t - times[0])).fract()))
            .map(|v| Complex32::new(v.re as f32, v.im as f32))
            .collect();
        for (i, row) in power.chunks_exact_mut(bins).enumerate() {
            for (p, hits) in row.iter_mut().zip(&mut found.hits) {
                let hit = *p >= threshold;
                *hits += f32::from(u8::from(hit)) / n as f32;
                // 0: replace. 1: keep, but do not use. 2: may be used.
                *p = if hit {
                    0.0
                } else {
                    1.0 + f32::from(u8::from(usable[i]))
                };
            }
        }
        for i in 0..n {
            // At the ends, the only neighbour takes the place of both.
            let before = if i == 0 { 1 } else { i - 1 };
            let after = if i == n - 1 { i - 1 } else { i + 1 };
            let intervals = [before, after].map(|k| (times[i] - times[k]).abs());
            let share = (intervals[1] / (intervals[0] + intervals[1])) as f32;
            for bin in 0..bins {
                if power[i * bins + bin] != 0.0 {
                    continue;
                }
                let neighbour = |k: usize| {
                    let at = k * bins + bin;
                    let turned = phasors[i].conj() * phasors[k];
                    (power[at] == 2.0).then(|| block[at] * turned)
                };
                block[i * bins + bin] = match (neighbour(before), neighbour(after)) {
                    (Some(a), Some(b)) => a * share + b * (1.0 - share),
                    (Some(v), None) | (None, Some(v)) => v,
                    (None, None) => Complex32::ZERO,
                };
            }
        }
        found
    }
}

#[cfg(feature = "hdf5")]
mod reader {
    use super::*;
    use crate::{
        geometry::SPEED_OF_LIGHT,
        l0b::{Channel, L0bError, RawBlock, Result},
        rangecomp::{RawData, ReceiveWindow},
        rslc::DopplerTable,
    };

    /// What to remove from raw data.
    #[derive(Debug, Clone, PartialEq)]
    pub struct Cleaning {
        /// Frequency of the calibration tone, Hz; see
        /// [`crate::antenna::calibration_tone`].
        pub tone: Option<f64>,
        pub interference: Option<ToneRank>,
        /// For the phase between a pulse and its neighbours.
        pub doppler: DopplerTable,
    }

    /// Decoded samples of some pulses.
    struct Rows {
        pulses: Range<usize>,
        samples: Range<usize>,
        data: Vec<Complex32>,
        invalid: Vec<Vec<Range<usize>>>,
        window: ReceiveWindow,
    }

    impl Cleaning {
        /// Like [`Channel::read`], and removes the tone and the interference. What the
        /// radar did not record as valid is zero.
        pub fn read(
            &self,
            channel: &Channel,
            pulses: Range<usize>,
            samples: Range<usize>,
        ) -> Result<RawBlock> {
            Ok(self.read_with_report(channel, pulses, samples)?.0)
        }

        /// Also tells what was found in each block of pulses, given by its first one.
        /// The last block of an image overlaps with the one before, so some pulses are
        /// cleaned twice. That is so in isce3, too.
        #[allow(clippy::type_complexity)]
        pub fn read_with_report(
            &self,
            channel: &Channel,
            pulses: Range<usize>,
            samples: Range<usize>,
        ) -> Result<(RawBlock, Vec<(usize, Vec<Interference>)>)> {
            let total = channel.n_pulses();
            let mut found = Vec::new();
            let mut parts = Vec::new();
            match &self.interference {
                None => parts.push(self.raw(channel, pulses.clone(), samples.clone())?),
                Some(_) if pulses.is_empty() || samples.is_empty() => {
                    return Err(L0bError::Request("nothing to read".into()));
                }
                Some(rank) => {
                    let regular = total / rank.pulses * rank.pulses;
                    let tail = total.saturating_sub(rank.pulses);
                    if pulses.start < tail || regular == total {
                        for k in pulses.start / rank.pulses..pulses.end.div_ceil(rank.pulses) {
                            let block = k * rank.pulses..(k + 1) * rank.pulses;
                            if block.end <= regular {
                                let (rows, report) =
                                    self.block(channel, rank, block, &samples, None)?;
                                parts.push(rows);
                                found.push((k * rank.pulses, report));
                            }
                        }
                    }
                    if regular < total && pulses.end > tail {
                        let block = tail..total;
                        let earlier = if regular > tail {
                            let before = regular - rank.pulses..regular;
                            let wide = rank.windows(channel.n_samples()).span(&samples);
                            Some(self.block(channel, rank, before, &wide, None)?.0)
                        } else {
                            None
                        };
                        let (rows, report) =
                            self.block(channel, rank, block, &samples, earlier.as_ref())?;
                        parts.push(rows);
                        found.push((tail, report));
                    }
                }
            }

            let mut data = vec![Complex32::ZERO; pulses.len() * samples.len()];
            let mut invalid = vec![Vec::new(); pulses.len()];
            let first = &parts[0];
            let window = ReceiveWindow {
                start: first.window.time(samples.start - first.samples.start),
                len: samples.len(),
                ..first.window
            };
            // Later parts replace earlier ones.
            for part in &parts {
                let width = part.samples.len();
                let from = samples.start - part.samples.start;
                for pulse in pulses.start.max(part.pulses.start)..pulses.end.min(part.pulses.end) {
                    let (out, row) = (pulse - pulses.start, pulse - part.pulses.start);
                    data[out * samples.len()..][..samples.len()]
                        .copy_from_slice(&part.data[row * width + from..][..samples.len()]);
                    invalid[out] = (part.invalid[row].iter())
                        .map(|r| r.start.saturating_sub(from)..r.end.saturating_sub(from))
                        .collect();
                }
            }
            let wavelength = SPEED_OF_LIGHT / channel.centre_frequency();
            let mut raw = RawData::new(data, window, wavelength);
            for (n, ranges) in invalid.iter().enumerate() {
                raw.set_invalid(n, ranges);
            }
            let block = RawBlock {
                raw,
                times: channel.times()[pulses.clone()].to_vec(),
                pulses,
                samples,
            };
            Ok((block, found))
        }

        /// Reads, zeroes the gaps and removes the tone.
        fn raw(
            &self,
            channel: &Channel,
            pulses: Range<usize>,
            samples: Range<usize>,
        ) -> Result<Rows> {
            let total = channel.n_samples();
            let wide = match self.tone {
                Some(_) if !samples.is_empty() && samples.end <= total => {
                    tone_span(&samples, total)
                }
                _ => samples.clone(),
            };
            let block = channel.read(pulses.clone(), wide.clone())?;
            let valid = channel.valid_samples(pulses.clone())?;
            let frequency = self
                .tone
                .map(|f| (f - channel.centre_frequency()) / channel.sample_rate());
            let from = samples.start - wide.start;
            let mut data = vec![Complex32::ZERO; pulses.len() * samples.len()];
            data.par_chunks_mut(samples.len())
                .enumerate()
                .for_each(|(n, out)| {
                    let mut row = vec![Complex32::ZERO; wide.len()];
                    for r in &valid[n] {
                        let r = r.start.max(wide.start)..r.end.min(wide.end);
                        if !r.is_empty() {
                            let r = r.start - wide.start..r.end - wide.start;
                            row[r.clone()].copy_from_slice(&block.raw.pulse(n)[r]);
                        }
                    }
                    if let Some(frequency) = frequency {
                        remove_tone(&mut row, wide.clone(), total, frequency);
                    }
                    out.copy_from_slice(&row[from..][..samples.len()]);
                });
            let shift = |r: &Range<usize>| r.start.saturating_sub(from)..r.end.saturating_sub(from);
            let window = block.raw.window();
            Ok(Rows {
                invalid: (0..pulses.len())
                    .map(|n| block.raw.invalid(n).iter().map(shift).collect())
                    .collect(),
                window: ReceiveWindow {
                    start: window.time(from),
                    len: samples.len(),
                    ..*window
                },
                pulses,
                samples,
                data,
            })
        }

        /// Cleans one block of pulses, some of which may have been cleaned before.
        fn block(
            &self,
            channel: &Channel,
            rank: &ToneRank,
            pulses: Range<usize>,
            samples: &Range<usize>,
            earlier: Option<&Rows>,
        ) -> Result<(Rows, Vec<Interference>)> {
            let total = channel.n_samples();
            if samples.end > total {
                let reason = format!("samples {samples:?} of {total}");
                return Err(L0bError::Request(reason));
            }
            let wide = rank.windows(total).span(samples);
            let mut rows = self.raw(channel, pulses.clone(), wide.clone())?;
            let width = wide.len();
            if let Some(earlier) = earlier {
                let from = wide.start - earlier.samples.start;
                for pulse in pulses.start..earlier.pulses.end {
                    let source = (pulse - earlier.pulses.start) * earlier.samples.len() + from;
                    rows.data[(pulse - pulses.start) * width..][..width]
                        .copy_from_slice(&earlier.data[source..][..width]);
                }
            }
            let valid = channel.valid_samples(pulses.clone())?;
            let together = Pulses {
                times: &channel.times()[pulses],
                valid: &valid,
                samples: wide,
                total,
            };
            let doppler = |time, sample| self.doppler.value(time, channel.slant_range(sample));
            let mut found = rank.clean(&mut rows.data, &together, doppler);
            // The outermost windows were cut off.
            found.retain(|f| f.samples.start < samples.end && f.samples.end > samples.start);
            Ok((rows, found))
        }
    }
}

#[cfg(feature = "hdf5")]
pub use reader::Cleaning;

#[cfg(test)]
mod tests {
    use super::*;

    /// Reproducible, uniform in ±1.
    fn noise(seed: &mut u64) -> f32 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        (*seed >> 40) as f32 / (1u64 << 23) as f32 - 1.0
    }

    /// Complex Gaussian noise of power 1, by adding up uniform numbers.
    fn echoes(n: usize) -> Vec<Complex32> {
        let mut seed = 0x9E37_79B9_7F4A_7C15;
        let mut gauss = || (0..12).map(|_| noise(&mut seed)).sum::<f32>() / 8f32.sqrt();
        (0..n).map(|_| Complex32::new(gauss(), gauss())).collect()
    }

    fn power(v: impl Iterator<Item = Complex32>) -> f64 {
        v.map(|v| f64::from(v.norm_sqr())).sum()
    }

    #[test]
    fn windows_add_up_to_one() {
        let windows = Windows {
            half: 32,
            total: 150,
        };
        let whole = 0..windows.total;
        assert_eq!(windows.span(&whole), whole);
        assert_eq!(windows.get(0), 0..32);
        assert_eq!(windows.span(&(40..41)), 0..96);
        for i in whole.clone() {
            let covering = windows
                .over(&whole)
                .filter(|&j| windows.get(j).contains(&i));
            let sum: f64 = covering.map(|j| windows.weight(j, i)).sum();
            assert!((sum - 1.0).abs() < 1e-12, "{i}: {sum}");
        }
    }

    #[test]
    fn tones_vanish_and_pieces_agree_with_the_whole() {
        let (n, frequency) = (1000, -0.17);
        let tone = |i: usize| Complex64::from_polar(3.0, TAU * frequency * i as f64 + 0.4);
        let narrow = |v: Complex64| Complex32::new(v.re as f32, v.im as f32);
        let mut pure: Vec<Complex32> = (0..n).map(|i| narrow(tone(i))).collect();
        remove_tone(&mut pure, 0..n, n, frequency);
        assert!(pure.iter().all(|v| v.norm() < 1e-5));

        let echoes = echoes(n);
        let mixed: Vec<Complex32> = (0..n).map(|i| echoes[i] + narrow(tone(i))).collect();
        let mut whole = mixed.clone();
        remove_tone(&mut whole, 0..n, n, frequency);
        // Takes little of anything else: one bin of 64, if somewhat wide.
        let lost = power(whole.iter().zip(&echoes).map(|(a, b)| a - b)) / n as f64;
        assert!(lost < 0.04, "{lost}");
        for part in [100..333, 0..10, 900..n] {
            let wide = tone_span(&part, n);
            let mut piece = mixed[wide.clone()].to_vec();
            remove_tone(&mut piece, wide.clone(), n, frequency);
            for i in part {
                assert!((piece[i - wide.start] - whole[i]).norm() < 1e-6);
            }
        }
    }

    #[test]
    fn interference_is_replaced_and_echoes_are_kept() {
        let rank = ToneRank {
            pulses: 64,
            samples: 256,
            ..ToneRank::default()
        };
        let (n, width) = (64, 1500);
        // White noise fills the whole spectrum.
        let rank = ToneRank {
            bandwidth: 1.0,
            ..rank
        };
        let times: Vec<f64> = (0..n).map(|i| i as f64 / 1700.0).collect();
        let valid = vec![vec![0..700, 760..width]; n];
        let clean = echoes(n * width);
        let mut data = clean.clone();
        // A strong pulsed signal in every third pulse.
        for (i, row) in data.chunks_exact_mut(width).enumerate() {
            if i % 3 == 0 {
                for (k, v) in row.iter_mut().enumerate() {
                    let phase = TAU * 0.2031 * k as f64 + i as f64;
                    let tone = Complex64::from_polar(5.0, phase);
                    *v += Complex32::new(tone.re as f32, tone.im as f32);
                }
            }
        }
        let error = |data: &[Complex32]| {
            power(data.iter().zip(&clean).map(|(a, b)| a - b)) / clean.len() as f64
        };
        assert!(error(&data) > 8.0);
        let pulses = Pulses {
            times: &times,
            valid: &valid,
            samples: 0..width,
            total: width,
        };
        let disturbed = data.clone();
        let found = rank.clean(&mut data, &pulses, |_, _| 0.0);
        // What remains is what was replaced: a few bins of 256.
        assert!(error(&data) < 0.03, "{}", error(&data));
        let middle = &found[5];
        assert_eq!(middle.samples, 512..768);
        assert!(middle.ratio > 5.0, "{}", middle.ratio);
        // The mean power of a bin is that of the noise times the squared window.
        assert!((middle.mean / (256.0 * 0.375) - 1.0).abs() < 0.03);
        assert!((middle.hits[52] - 22.0 / 64.0).abs() < 0.02);
        assert!(middle.hits[100] < 0.05);

        // A piece comes out like the whole.
        let part = 520..530;
        let wide = rank.windows(width).span(&part);
        let mut piece: Vec<Complex32> = disturbed
            .chunks_exact(width)
            .flat_map(|row| row[wide.clone()].to_vec())
            .collect();
        let pulses = Pulses {
            samples: wide.clone(),
            ..pulses
        };
        rank.clean(&mut piece, &pulses, |_, _| 0.0);
        for row in 0..n {
            for i in part.clone() {
                let a = piece[row * wide.len() + i - wide.start];
                assert!((a - data[row * width + i]).norm() < 1e-4);
            }
        }
    }

    #[test]
    fn repairs_follow_the_doppler_frequency() {
        let rank = ToneRank {
            pulses: 32,
            samples: 64,
            bandwidth: 1.0,
            ..ToneRank::default()
        };
        // Echoes that differ between pulses by the Doppler phase only.
        let (n, width, doppler) = (32, 64, 400.0);
        let times: Vec<f64> = (0..n)
            .map(|i| i as f64 / 1600.0 + 1e-5 * f64::from(i as u32 % 3))
            .collect();
        let echo = echoes(width);
        let clean: Vec<Complex32> = (0..n * width)
            .map(|i| {
                let turn = Complex64::cis(TAU * doppler * times[i / width]);
                echo[i % width] * Complex32::new(turn.re as f32, turn.im as f32)
            })
            .collect();
        let mut data = clean.clone();
        for v in &mut data[10 * width..11 * width] {
            *v += Complex32::new(50.0, 0.0);
        }
        let pulses = Pulses {
            times: &times,
            valid: &vec![vec![0..width]; n],
            samples: 0..width,
            total: width,
        };
        rank.clean(&mut data, &pulses, |_, _| doppler);
        for (a, b) in data.iter().zip(&clean) {
            assert!((a - b).norm() < 2e-2, "{a} {b}");
        }
    }
}
