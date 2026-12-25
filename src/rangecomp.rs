//! Range compression of raw chirp echoes by matched filtering.
//!
//! # Time and range
//!
//! All fast times are measured from the *time reference* of the transmitted
//! pulse, on the same clock for the echoes and the reference replica. The
//! replica is `p(t_k)` at `t_k = t_r + k / fs`, `k = 0..M`, and the raw samples
//! are taken at `t_i = t_0 + i / fs`, `i = 0..N`. A target whose echo is delayed
//! by `τ = 2R/c` contributes `s_i = a p(t_i - τ) exp(-j 2π f0 τ)`.
//!
//! The matched filter is the correlation `y_m = Σ_k s_{m+k} conj(p(t_k))`. Its
//! magnitude is largest when the two arguments of `p` agree, `t_0 + (m + k)/fs
//! - τ = t_r + k/fs`, that is at
//!
//! ```text
//! τ_m = t_0 - t_r + m / fs,    R_m = c τ_m / 2,
//! ```
//!
//! so the range axis starts at `c (t_0 - t_r) / 2` and has spacing `c / (2 fs)`.
//! Where in the pulse the time reference lies (its centre, its leading edge) does
//! not matter, as long as `t_0` and `t_r` refer to the same one.
//!
//! # Phase
//!
//! At `τ_m = τ` the sum is `a exp(-j 2π f0 τ) Σ_k |p(t_k)|²`, so the peak has the
//! phase `-4π R / λ` of the carrier and nothing else. Next to the peak the
//! autocorrelation of a linear FM chirp with a symmetric replica is real, so no
//! phase ramp across the response arises either.
//!
//! # Normalisation
//!
//! The output is divided by the zero-lag value of the replica compressed with the
//! same filter, `(1/L) Σ_f |P(f)|² W(f)` over the `L` FFT bins (`Σ_k |p(t_k)|²`
//! without a window). A target of amplitude `a` therefore peaks at `a`, as in
//! [`crate::sim::simulate`], up to the sampling of the ends of the pulse.
//!
//! # Coverage of the output
//!
//! Only lags at which the whole replica lies inside the receive window are
//! output: `m = 0..=N - M`. Echoes that overlap the window only partly, at ranges
//! up to one pulse length outside the output axis on either side, are discarded.
//!
//! # Upsampling
//!
//! With [`Compressor::upsampling`] the output has a multiple of the samples, as interpolation by the
//! zero-padded inverse FFT gives them, for a kernel of few taps
//! ([`crate::interp::Interpolation`]). Between the samples of the receiver the filter
//! is a little longer than the replica: it dies away as `1 / (π k)` over `k` samples
//! beyond both ends. So at the very ends of the output some of the energy is missing
//! from the samples between the original ones. 40 samples from them no effect was found:
//! an echo there differs by 3e-6 from that of the 32-tap kernel, as anywhere else
//! (`tests/interpolation.rs`).
//!
//! Invalid samples (see [`RawData::set_invalid`]) are zeroed before filtering.
//! Output samples are *not* rescaled for what was lost;
//! [`Compressed::coverage`] reports it.

use std::{f64::consts::PI, ops::Range, sync::Arc};

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;
use rustfft::{Fft, FftPlanner};

use crate::{
    data::{RangeAxis, RangeCompressedData},
    geometry::SPEED_OF_LIGHT,
    interp::Interpolation,
    math::bessel_i0,
    sim::RangeWindow,
};

/// Default pulse duration, s. NISAR-like from memory, **not** yet checked against
/// the product specification.
pub const DEFAULT_PULSE_DURATION: f64 = 25e-6;

/// Least `|P(f)|²` that [`compress_equalised`] divides by, relative to the mean
/// over the passband. It bounds the gain where the replica has next to no
/// energy. Inside the band a linear FM pulse of large time-bandwidth product
/// stays far above it.
const EQUALISATION_FLOOR: f64 = 0.01;

/// Sense of the frequency sweep of a linear FM pulse.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ChirpDirection {
    #[default]
    Up,
    Down,
}

/// Analytic baseband linear FM pulse, `rect(t / T) exp(±jπ (B/T) t²)`.
///
/// Its time reference is the centre of the pulse.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Chirp {
    /// Swept bandwidth, Hz.
    pub bandwidth: f64,
    /// Pulse duration, s.
    pub duration: f64,
    pub direction: ChirpDirection,
}

impl Chirp {
    /// Up-chirp of [`DEFAULT_PULSE_DURATION`].
    pub fn new(bandwidth: f64) -> Self {
        Self {
            bandwidth,
            duration: DEFAULT_PULSE_DURATION,
            direction: ChirpDirection::Up,
        }
    }

    /// Frequency rate `K`, Hz/s, negative for a down-chirp.
    pub fn rate(&self) -> f64 {
        let rate = self.bandwidth / self.duration;
        match self.direction {
            ChirpDirection::Up => rate,
            ChirpDirection::Down => -rate,
        }
    }

    /// Value at `t` seconds from the centre of the pulse; zero outside it.
    pub fn value(&self, t: f64) -> Complex64 {
        // The tolerance keeps samples that fall exactly on an end of the pulse.
        if t.abs() <= 0.5 * self.duration * (1.0 + 1e-9) {
            Complex64::cis(PI * self.rate() * t * t)
        } else {
            Complex64::ZERO
        }
    }

    /// Samples at `k / sample_rate`, symmetric about the centre of the pulse.
    pub fn replica(&self, sample_rate: f64) -> Replica {
        let half = (0.5 * self.duration * sample_rate * (1.0 + 1e-9)).floor() as i64;
        Replica {
            samples: (-half..=half)
                .map(|k| self.value(k as f64 / sample_rate))
                .collect(),
            start: -half as f64 / sample_rate,
            sample_rate,
        }
    }

    /// Like [`Self::replica`], but with the number of samples that the pulse has in
    /// NISAR's products (`chirpWaveform`) and in isce3 (`formLinearChirp`): its length
    /// in samples, rounded to an odd number. The ends may therefore lie up to half a
    /// sample outside the pulse, where the sweep goes on.
    ///
    /// NISAR's range delays refer to the first of these samples, so one sample more or
    /// less on either side moves an image by a whole one.
    pub fn nisar_replica(&self, sample_rate: f64) -> Replica {
        let half = nisar_half_length(self.duration, sample_rate) as i64;
        let sample = |k: i64| {
            let t = k as f64 / sample_rate;
            Complex64::cis(PI * self.rate() * t * t)
        };
        Replica {
            samples: (-half..=half).map(sample).collect(),
            start: -half as f64 / sample_rate,
            sample_rate,
        }
    }
}

/// Samples on either side of the middle one in [`Chirp::nisar_replica`].
pub(crate) fn nisar_half_length(duration: f64, sample_rate: f64) -> usize {
    let samples = duration * sample_rate * (1.0 + 1e-9);
    (samples + 1.0).floor() as usize / 2
}

/// Sampled reference pulse, at baseband.
#[derive(Debug, Clone, PartialEq)]
pub struct Replica {
    pub samples: Vec<Complex64>,
    /// Time of sample 0 relative to the time reference of the pulse, s.
    pub start: f64,
    /// Sampling rate, Hz; it must equal that of the raw data.
    pub sample_rate: f64,
}

impl Replica {
    /// The pulse tapered in time by a Kaiser window of parameter `beta` over its
    /// samples. As a linear FM pulse sweeps the band at a constant rate, this shapes
    /// its spectrum, and with it the compressed response, in much the same way. NISAR's
    /// RSLC products are focused with a replica of this kind (`apply_window` in
    /// isce3's `focus.py`), with `beta` 1.6.
    pub fn with_kaiser_taper(mut self, beta: f64) -> Self {
        let last = self.samples.len().saturating_sub(1).max(1) as f64;
        for (k, sample) in self.samples.iter_mut().enumerate() {
            let x = 2.0 * k as f64 / last - 1.0;
            *sample *= bessel_i0(beta * (1.0 - x * x).max(0.0).sqrt()) / bessel_i0(beta);
        }
        self
    }
}

/// Weighting of the range spectrum, with the semantics of [`RangeWindow`]: the
/// filter is tapered over `|f| <= bandwidth / 2` and zero outside.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpectralWindow {
    pub shape: RangeWindow,
    /// Width of the passband, Hz, centred on zero frequency.
    pub bandwidth: f64,
}

impl SpectralWindow {
    /// Weight at baseband frequency `f`, Hz.
    pub fn weight(&self, f: f64) -> f64 {
        let x = f / self.bandwidth;
        if x.abs() > 0.5 {
            return 0.0;
        }
        self.shape.weight(x)
    }
}

/// Sampling of the fast time, the same for every pulse.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReceiveWindow {
    /// Time of sample 0 relative to the time reference of the pulse whose echo is
    /// recorded, s. (The echo may arrive several pulse intervals later.)
    pub start: f64,
    /// Complex sampling rate, Hz.
    pub sample_rate: f64,
    /// Number of samples per pulse.
    pub len: usize,
}

impl ReceiveWindow {
    /// Window whose compression with `replica` gives (to rounding) `axis`.
    ///
    /// # Panics
    /// If the axis spacing is not that of the replica's sampling rate.
    pub fn for_axis(axis: &RangeAxis, replica: &Replica) -> Self {
        let spacing = SPEED_OF_LIGHT / (2.0 * replica.sample_rate);
        assert!(
            (axis.spacing / spacing - 1.0).abs() < 1e-12,
            "axis spacing does not match the sampling rate"
        );
        Self {
            start: 2.0 * axis.start / SPEED_OF_LIGHT + replica.start,
            sample_rate: replica.sample_rate,
            len: axis.len + replica.samples.len() - 1,
        }
    }

    /// Time of sample `i`, s.
    pub fn time(&self, i: usize) -> f64 {
        self.start + i as f64 / self.sample_rate
    }
}

/// Raw (uncompressed), basebanded pulses, with their invalid samples.
#[derive(Debug, Clone, PartialEq)]
pub struct RawData {
    /// Row-major samples, `[pulse][fast time]`.
    samples: Vec<Complex32>,
    window: ReceiveWindow,
    wavelength: f64,
    /// Per pulse, the invalid sample ranges, sorted and disjoint.
    invalid: Vec<Vec<Range<usize>>>,
}

impl RawData {
    /// All samples valid. `wavelength` is that of the carrier removed by
    /// basebanding, m.
    ///
    /// # Panics
    /// If `samples` is not a whole number of pulses, or the wavelength or
    /// sampling rate is not positive.
    pub fn new(samples: Vec<Complex32>, window: ReceiveWindow, wavelength: f64) -> Self {
        assert!(window.len > 0 && window.sample_rate > 0.0);
        assert!(wavelength > 0.0);
        assert!(
            samples.len().is_multiple_of(window.len),
            "samples must be a whole number of pulses"
        );
        let invalid = vec![Vec::new(); samples.len() / window.len];
        Self {
            samples,
            window,
            wavelength,
            invalid,
        }
    }

    /// Declares which samples of pulse `n` are invalid, replacing any earlier
    /// declaration. The ranges may be unsorted and overlapping; parts beyond the
    /// window are ignored. The stored samples are left as they are, and their
    /// values do not matter.
    ///
    /// # Panics
    /// If `n` is out of bounds.
    pub fn set_invalid(&mut self, n: usize, ranges: &[Range<usize>]) {
        let len = self.window.len;
        let mut sorted: Vec<Range<usize>> = ranges
            .iter()
            .map(|r| r.start.min(len)..r.end.min(len))
            .filter(|r| !r.is_empty())
            .collect();
        sorted.sort_by_key(|r| r.start);
        let mut merged: Vec<Range<usize>> = Vec::with_capacity(sorted.len());
        for r in sorted {
            match merged.last_mut() {
                Some(last) if r.start <= last.end => last.end = last.end.max(r.end),
                _ => merged.push(r),
            }
        }
        self.invalid[n] = merged;
    }

    /// Invalid sample ranges of pulse `n`, sorted and disjoint.
    pub fn invalid(&self, n: usize) -> &[Range<usize>] {
        &self.invalid[n]
    }

    pub fn n_pulses(&self) -> usize {
        self.invalid.len()
    }

    pub fn window(&self) -> &ReceiveWindow {
        &self.window
    }

    pub fn wavelength(&self) -> f64 {
        self.wavelength
    }

    /// Samples of pulse `n`, including invalid ones.
    pub fn pulse(&self, n: usize) -> &[Complex32] {
        &self.samples[n * self.window.len..][..self.window.len]
    }
}

/// Result of [`compress`].
#[derive(Debug, Clone, PartialEq)]
pub struct Compressed {
    pub data: RangeCompressedData,
    invalid: Vec<Vec<Range<usize>>>,
    /// `cumulative[k]` is the share of the peak that replica samples `0..k`
    /// provide; it goes from 0 to 1.
    cumulative: Vec<f64>,
    /// Output samples per sample of the receiver.
    factor: usize,
}

impl Compressed {
    /// Invalid raw sample ranges of pulse `n`.
    pub fn invalid(&self, n: usize) -> &[Range<usize>] {
        &self.invalid[n]
    }

    /// For each output sample of pulse `n` that is at a sample of the receiver (all of
    /// them unless upsampled), the expected peak amplitude of a
    /// target there relative to that with no invalid samples: 1 where nothing
    /// was lost, 0 where everything was.
    ///
    /// Each replica sample is weighted by its contribution to the filtered peak,
    /// so a spectral window counts the middle of a chirp for more than its ends.
    /// The value is exact for a delay on an output sample. It says nothing about
    /// the shape of the response, which a gap also distorts.
    pub fn coverage(&self, n: usize) -> Vec<f32> {
        self.coverage_with(&self.invalid[n])
    }

    /// [`Self::coverage`] of a pulse whose invalid raw samples are `invalid`.
    pub(crate) fn coverage_with(&self, invalid: &[Range<usize>]) -> Vec<f32> {
        let taps = self.cumulative.len() - 1;
        let len = (self.data.range_axis().len - 1) / self.factor + 1;
        let mut coverage = vec![1.0f64; len];
        for gap in invalid {
            // Lags whose replica, at raw samples m..m + taps, meets the gap.
            let first = gap.start.saturating_sub(taps - 1);
            for (m, value) in coverage.iter_mut().enumerate().take(gap.end).skip(first) {
                let lost = self.cumulative[(gap.end - m).min(taps)]
                    - self.cumulative[gap.start.saturating_sub(m).min(taps)];
                *value -= lost;
            }
        }
        coverage.into_iter().map(|v| v as f32).collect()
    }
}

/// Compresses every pulse of `raw` with the matched filter of `replica`,
/// optionally weighted by `window`. See the module docs for the range axis,
/// normalisation and treatment of the window edges and invalid samples.
///
/// Without a window this is the plain matched filter. Its response to a chirp of
/// time-bandwidth product `B T` is the autocorrelation
/// `(1 - |δ|/T) sinc(K δ (T - |δ|))` at delay `δ`, close to the sinc of
/// [`RangeWindow::Rectangular`]. A window also cuts the spectrum off at
/// `±bandwidth / 2`, where that of a finite chirp has not yet fallen to zero and
/// ripples about its nominal value, so the response departs from the ideal one of
/// the window by an amount that shrinks as `B T` grows. At `B T = 500` the
/// unweighted (rectangular) response is 1.2 % wider than a sinc, and the
/// Hamming sidelobes are 1 dB higher than ideal. The spectrum is not equalised;
/// [`compress_equalised`] does that.
///
/// # Panics
/// If the sampling rates differ, the replica is empty, has no energy in the
/// passband or is longer than the receive window.
pub fn compress(raw: &RawData, replica: &Replica, window: Option<SpectralWindow>) -> Compressed {
    Compressor::new(*raw.window(), replica, window, false).compress(raw)
}

/// Like [`compress`], but equalising the spectrum of the replica within the
/// passband, so that the response approaches that of the window itself.
///
/// The filter is `conj(P(f)) W(f) / |P(f)|²` for `|f| <= bandwidth / 2` and zero
/// outside, which makes the compressed spectrum of an echo `W(f)` instead of
/// `|P(f)|² W(f)`. Where `|P(f)|²` is below 1 % of its mean over the passband,
/// that floor is divided by instead. Range axis, normalisation, phase and
/// [`Compressed::coverage`] are as for [`compress`].
///
/// **This is not the matched filter**, which alone maximises the signal-to-noise
/// ratio: equalisation raises the gain where the pulse has little energy, at the
/// edges of the band, and the noise there with it. For a pulse of 20 MHz and
/// 25 µs sampled at 24 MHz the signal-to-white-noise ratio of a peak, relative
/// to that after the plain matched filter, is -0.19 dB with a rectangular window
/// (-0.04 dB for [`compress`] with the same window) and -1.36 dB with a Hamming
/// window (-1.36 dB: there the window's own loss dominates, and it tapers the
/// edges where equalisation would amplify).
///
/// The equalisation is that of the sampled replica. It is exact for an echo
/// delayed by a whole number of samples. In between, the samples of the echo are
/// not quite a shifted copy of the replica, because the pulse ends abruptly and
/// so is not band-limited, which leaves a small residue.
///
/// The impulse response of this filter has longer tails than the replica. Near
/// the two ends of the output, where those reach beyond the receive window, the
/// response is therefore slightly less well equalised.
///
/// # Panics
/// As [`compress`].
pub fn compress_equalised(raw: &RawData, replica: &Replica, window: SpectralWindow) -> Compressed {
    Compressor::new(*raw.window(), replica, Some(window), true).compress(raw)
}

/// Puts the spectrum of a signal in `buffer`, as by a forward FFT of `len` points, in
/// the places it has in one of the whole length of `buffer`, a multiple of `len`.
fn stretch_spectrum(buffer: &mut [Complex64], len: usize) {
    let total = buffer.len();
    if total == len {
        return;
    }
    let half = len / 2;
    buffer[len..].fill(Complex64::ZERO);
    // Negative frequencies. Those not overwritten here are cleared.
    for i in (half + 1..len).rev() {
        buffer[total - len + i] = buffer[i];
        buffer[i] = Complex64::ZERO;
    }
    // The highest frequency stands for both signs.
    let shared = buffer[half] * 0.5;
    buffer[half] = shared;
    buffer[total - half] = shared;
}

/// Makes compressed data finer for the kernel of `interpolation`. Data that are range
/// compressed here had better come from [`Compressor::upsampling`]: this cannot know what
/// lies beyond the ends, takes it for zero, and so is less accurate near them.
///
/// # Panics
/// If the interpolation is not valid.
pub fn upsample(data: &RangeCompressedData, interpolation: Interpolation) -> RangeCompressedData {
    assert!(interpolation.is_valid());
    let factor = interpolation.factor();
    if factor == 1 {
        return data.clone();
    }
    let axis = *data.range_axis();
    let fft_len = (2 * axis.len).next_power_of_two();
    let long = factor * fft_len;
    let mut planner = FftPlanner::<f64>::new();
    let forward = planner.plan_fft_forward(fft_len);
    let inverse = planner.plan_fft_inverse(long);
    let gain: Vec<f64> = (0..fft_len)
        .map(|i| interpolation.correction(signed_bin(i, fft_len) / fft_len as f64))
        .map(|gain| gain / fft_len as f64)
        .collect();
    let len = factor * (axis.len - 1) + 1;
    let mut samples = vec![Complex32::ZERO; data.n_pulses() * len];
    samples
        .par_chunks_mut(len)
        .enumerate()
        .for_each(|(n, out)| {
            let mut buffer = vec![Complex64::ZERO; long];
            for (b, s) in buffer.iter_mut().zip(data.pulse(n)) {
                *b = Complex64::new(s.re.into(), s.im.into());
            }
            forward.process(&mut buffer[..fft_len]);
            for (b, gain) in buffer.iter_mut().zip(&gain) {
                *b *= gain;
            }
            stretch_spectrum(&mut buffer, fft_len);
            inverse.process(&mut buffer);
            for (o, b) in out.iter_mut().zip(&buffer) {
                *o = Complex32::new(b.re as f32, b.im as f32);
            }
        });
    let axis = RangeAxis {
        start: axis.start,
        spacing: axis.spacing / factor as f64,
        len,
    };
    RangeCompressedData::new(samples, axis, data.wavelength())
}

/// Frequency of bin `i` of an FFT, in bins.
fn signed_bin(i: usize, len: usize) -> f64 {
    if i <= len / 2 {
        i as f64
    } else {
        i as f64 - len as f64
    }
}

/// The filter of [`compress`] or [`compress_equalised`], ready to use for any number of
/// blocks of pulses with the same receive window.
pub struct Compressor {
    receive: ReceiveWindow,
    /// Time of the first sample of the replica, and number of samples.
    start: f64,
    taps: usize,
    /// Frequency response, with the scale of the unnormalised inverse FFT.
    filter: Vec<Complex64>,
    /// See [`Compressed`].
    cumulative: Vec<f64>,
    interpolation: Interpolation,
    forward: Arc<dyn Fft<f64>>,
    inverse: Arc<dyn Fft<f64>>,
}

impl Compressor {
    /// With `equalise` as [`compress_equalised`], else as [`compress`].
    ///
    /// # Panics
    /// As these, or when equalising without a window.
    pub fn new(
        receive: ReceiveWindow,
        replica: &Replica,
        window: Option<SpectralWindow>,
        equalise: bool,
    ) -> Self {
        assert!(window.is_some() || !equalise, "equalising needs a passband");
        let fs = receive.sample_rate;
        assert!(
            (replica.sample_rate / fs - 1.0).abs() < 1e-12,
            "replica and raw data differ in sampling rate"
        );
        let (n, taps) = (receive.len, replica.samples.len());
        assert!(
            (1..=n).contains(&taps),
            "replica must be non-empty and fit in the receive window"
        );
        // Lags 0..len are free of circular wrap-around for any FFT length of at
        // least n. The extra room is for the long tails of a band-limited filter.
        let fft_len = (n + 2 * taps).next_power_of_two();
        let mut planner = FftPlanner::<f64>::new();
        let forward = planner.plan_fft_forward(fft_len);
        let inverse = planner.plan_fft_inverse(fft_len);

        let mut spectrum = vec![Complex64::ZERO; fft_len];
        spectrum[..taps].copy_from_slice(&replica.samples);
        forward.process(&mut spectrum);
        let frequency = |i: usize| signed_bin(i, fft_len) * fs / fft_len as f64;
        let mut weights: Vec<f64> = (0..fft_len)
            .map(|i| window.map_or(1.0, |w| w.weight(frequency(i))))
            .collect();
        if let (true, Some(w)) = (equalise, window) {
            let (sum, count) = (0..fft_len)
                .filter(|&i| frequency(i).abs() <= 0.5 * w.bandwidth)
                .fold((0.0, 0usize), |(sum, count), i| {
                    (sum + spectrum[i].norm_sqr(), count + 1)
                });
            let floor = EQUALISATION_FLOOR * sum / count as f64;
            for (weight, p) in weights.iter_mut().zip(&spectrum) {
                *weight /= p.norm_sqr().max(floor);
            }
        }
        let zero_lag = spectrum
            .iter()
            .zip(&weights)
            .map(|(p, &w)| p.norm_sqr() * w)
            .sum::<f64>()
            / fft_len as f64;
        assert!(zero_lag > 0.0, "replica has no energy in the passband");

        // The share of each replica sample in the zero-lag value, for `coverage`.
        let mut filtered: Vec<Complex64> =
            spectrum.iter().zip(&weights).map(|(p, &w)| p * w).collect();
        inverse.process(&mut filtered);
        let mut cumulative = Vec::with_capacity(taps + 1);
        let mut sum = 0.0;
        cumulative.push(sum);
        for (p, g) in replica.samples.iter().zip(&filtered) {
            sum += (p * g.conj()).re / fft_len as f64 / zero_lag;
            cumulative.push(sum);
        }

        // Includes the 1 / fft_len of the unnormalised inverse transform.
        let filter: Vec<Complex64> = spectrum
            .iter()
            .zip(&weights)
            .map(|(p, &w)| p.conj() * (w / (zero_lag * fft_len as f64)))
            .collect();

        Self {
            receive,
            start: replica.start,
            taps,
            filter,
            cumulative,
            interpolation: Interpolation::REFERENCE,
            forward,
            inverse,
        }
    }

    /// Also gives the samples that the kernel of `interpolation` needs. For
    /// [`Interpolation::Sinc`] these are the same.
    ///
    /// # Panics
    /// If the interpolation is not valid, or this has been called before.
    pub fn upsampling(mut self, interpolation: Interpolation) -> Self {
        assert!(interpolation.is_valid());
        assert!(self.interpolation.factor() == 1, "already upsampling");
        let fft_len = self.filter.len();
        for (i, h) in self.filter.iter_mut().enumerate() {
            *h *= interpolation.correction(signed_bin(i, fft_len) / fft_len as f64);
        }
        let long = interpolation.factor() * fft_len;
        self.inverse = FftPlanner::new().plan_fft_inverse(long);
        self.interpolation = interpolation;
        self
    }

    /// Compresses every pulse of `raw`.
    ///
    /// # Panics
    /// If its receive window is another one.
    pub fn compress(&self, raw: &RawData) -> Compressed {
        assert!(*raw.window() == self.receive, "another receive window");
        let factor = self.interpolation.factor();
        let (forward, inverse, filter) = (&self.forward, &self.inverse, &self.filter);
        let fft_len = filter.len();
        // Finer by the factor, up to the last lag.
        let long = factor * fft_len;
        let output_len = factor * (self.receive.len - self.taps) + 1;
        let mut samples = vec![Complex32::ZERO; raw.n_pulses() * output_len];
        let scratch_len = forward
            .get_inplace_scratch_len()
            .max(inverse.get_inplace_scratch_len());
        samples
            .par_chunks_mut(output_len)
            .enumerate()
            .for_each_init(
                || {
                    (
                        vec![Complex64::ZERO; long],
                        vec![Complex64::ZERO; scratch_len],
                    )
                },
                |(buffer, scratch), (pulse, out)| {
                    buffer.fill(Complex64::ZERO);
                    for (b, s) in buffer.iter_mut().zip(raw.pulse(pulse)) {
                        *b = Complex64::new(f64::from(s.re), f64::from(s.im));
                    }
                    for gap in raw.invalid(pulse) {
                        buffer[gap.clone()].fill(Complex64::ZERO);
                    }
                    forward.process_with_scratch(&mut buffer[..fft_len], scratch);
                    for (b, h) in buffer.iter_mut().zip(filter) {
                        *b *= h;
                    }
                    stretch_spectrum(buffer, fft_len);
                    inverse.process_with_scratch(buffer, scratch);
                    for (o, b) in out.iter_mut().zip(buffer.iter()) {
                        *o = Complex32::new(b.re as f32, b.im as f32);
                    }
                },
            );

        let axis = RangeAxis {
            start: SPEED_OF_LIGHT * (self.receive.start - self.start) / 2.0,
            spacing: SPEED_OF_LIGHT / (2.0 * self.receive.sample_rate) / factor as f64,
            len: output_len,
        };
        Compressed {
            data: RangeCompressedData::new(samples, axis, raw.wavelength()),
            invalid: raw.invalid.clone(),
            cumulative: self.cumulative.clone(),
            factor,
        }
    }
}
