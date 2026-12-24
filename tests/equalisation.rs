//! Range compression with spectrum equalisation,
//! [`nisar_bp::rangecomp::compress_equalised`], against the ideal responses of
//! the windows.
//!
//! Run with `cargo test --test equalisation -- --nocapture` to see the values.

use std::f64::consts::PI;

use nisar_bp::{
    analysis::{IdealResponse, measure_profile},
    geometry::{SPEED_OF_LIGHT, Trajectory, Vec3},
    interp::SincInterpolator,
    params::RadarParams,
    rangecomp::{
        Chirp, ChirpDirection, Compressed, RawData, ReceiveWindow, SpectralWindow, compress,
        compress_equalised,
    },
    raw_sim::{RawSimConfig, simulate_raw},
    sim::{AzimuthPattern, PointTarget, RangeWindow},
};
use num_complex::{Complex32, Complex64};

const RECT: RangeWindow = RangeWindow::Rectangular;
const HAMMING: RangeWindow = RangeWindow::RaisedCosine { alpha: 0.54 };

/// Largest deviations of a single-pulse response from the ideal of the window.
#[derive(Debug, Default)]
struct Deviation {
    /// m
    position: f64,
    /// rad, from `-4π R / λ`
    phase: f64,
    amplitude: f64,
    /// relative
    width: f64,
    /// dB
    pslr: f64,
    /// dB
    islr: f64,
}

/// The worst of ten target ranges, `step` samples apart from a sample of the
/// output, with a 20 MHz, 25 µs pulse (`B T = 500`).
fn deviation(
    shape: RangeWindow,
    direction: ChirpDirection,
    offset: f64,
    step: f64,
    filter: fn(&RawData, &nisar_bp::rangecomp::Replica, SpectralWindow) -> Compressed,
) -> Deviation {
    let params = RadarParams::default();
    let fs = params.range_oversampling * params.range_bandwidth;
    let chirp = Chirp {
        direction,
        ..Chirp::new(params.range_bandwidth)
    };
    let replica = chirp.replica(fs);
    let window = SpectralWindow {
        shape,
        bandwidth: params.range_bandwidth,
    };
    let spacing = params.range_spacing();
    let cell = params.range_resolution();
    let ideal = IdealResponse::of(shape);
    let trajectory = Trajectory::new(vec![0.0], vec![Vec3::ZERO]);
    // The same for every target, so that they move against the samples.
    let first = 900e3 - 72.0 * spacing;
    let receive = ReceiveWindow {
        start: 2.0 * first / SPEED_OF_LIGHT + replica.start,
        sample_rate: fs,
        len: replica.samples.len() + 144,
    };
    let config = RawSimConfig {
        wavelength: params.wavelength(),
        chirp,
        pattern: AzimuthPattern::Isotropic,
    };
    let interpolator = SincInterpolator::default();

    let mut worst = Deviation::default();
    for k in 0..10 {
        let range = 900e3 + (offset + step * f64::from(k)) * spacing;
        let target = PointTarget::unit(Vec3::new(0.0, 0.0, -range));
        let raw = simulate_raw(&trajectory, &[target], receive, &config);
        let out = filter(&raw, &replica, window).data;
        let axis = *out.range_axis();
        let at = |r: f64| {
            interpolator
                .interpolate(out.pulse(0), axis.index(r))
                .unwrap()
        };
        let value = at(range);
        // 30 cells on each side: the Hamming sidelobe extent is about 20.
        let fine = cell / 200.0;
        let magnitude: Vec<f64> = (-6000..=6000)
            .map(|i| at(range + f64::from(i) * fine).norm())
            .collect();
        let m = measure_profile(&magnitude, fine).unwrap();
        let phase = (value * Complex64::cis(4.0 * PI * range / params.wavelength())).arg();
        let max = |a: &mut f64, b: f64| *a = a.max(b.abs());
        max(&mut worst.position, m.peak - 6000.0 * fine);
        max(&mut worst.phase, phase);
        max(&mut worst.amplitude, value.norm() - 1.0);
        max(&mut worst.width, m.width / (ideal.width * cell) - 1.0);
        max(&mut worst.pslr, m.pslr_db - ideal.pslr_db);
        max(&mut worst.islr, m.islr_db - ideal.islr_db);
    }
    worst
}

fn matched(
    raw: &RawData,
    replica: &nisar_bp::rangecomp::Replica,
    window: SpectralWindow,
) -> Compressed {
    compress(raw, replica, Some(window))
}

/// For a delay of a whole number of samples the echo is a shifted copy of the
/// replica, and the filter leaves exactly the window as its spectrum. What is
/// left of the deviation is that of the interpolation and the measurement.
#[test]
fn exact_for_echoes_on_a_sample() {
    for shape in [RECT, HAMMING] {
        let d = deviation(shape, ChirpDirection::Up, 0.0, 1.0, compress_equalised);
        println!("{shape:?}, on samples: {d:?}");
        assert!(d.position < 1e-6 && d.phase < 1e-6 && d.amplitude < 1e-6);
        assert!(d.width < 5e-4);
        assert!(d.pslr < 0.005 && d.islr < 0.005);
    }
}

/// Echoes between samples, at ten positions from one sample to the next.
///
/// The pulse ends abruptly, so its samples at a fractional delay are not quite a
/// shifted copy of the replica (600 samples of the pulse rather than 601, and a
/// little aliasing). The equalised filter leaves that difference, seen above to
/// be the only source of deviation. Largest values measured, and the tolerances:
///
/// | | rectangular | Hamming | tolerance | without equalisation |
/// |---|---|---|---|---|
/// | width | 0.10 % | 0.04 % | 0.2 % | 1.2 %, 0.3 % |
/// | PSLR | 0.004 dB | 0.016 dB | 0.05 dB | 0.11 dB, 1.0 dB |
/// | ISLR | 0.02 dB | 0.17 dB | 0.2 dB | 0.29 dB, 1.4 dB |
///
/// The Hamming ISLR (-35.6 dB, ideal -35.44) is the most sensitive, its
/// sidelobes being the weakest. It comes out lower than ideal, not higher, by an
/// amount that halves at twice the sampling rate. The tolerance is that of the
/// end-to-end tests. Position, phase and amplitude are as good as after the
/// matched filter or better.
#[test]
fn reaches_the_ideal_window_responses() {
    for shape in [RECT, HAMMING] {
        for direction in [ChirpDirection::Up, ChirpDirection::Down] {
            let d = deviation(shape, direction, 0.0137, 0.1, compress_equalised);
            let without = deviation(shape, direction, 0.0137, 0.1, matched);
            println!("{shape:?} {direction:?}\n  equalised {d:?}\n  matched   {without:?}");
            assert!(d.position < 1e-3, "position");
            assert!(d.phase < 1e-4, "phase");
            assert!(d.amplitude < 2e-3, "amplitude");
            assert!(d.width < 2e-3, "width");
            assert!(d.pslr < 0.05, "PSLR");
            assert!(d.islr < 0.2, "ISLR");
            // The tolerances do tell the two filters apart.
            assert!(without.width > 2e-3 && without.pslr > 0.05 && without.islr > 0.2);
        }
    }
}

/// The signal-to-noise figures of the documentation. A single unit sample as raw
/// data gives the impulse response of the filter, whose energy is the gain for
/// white noise. Every filter here passes a target's peak with gain 1.
#[test]
fn costs_signal_to_noise_ratio() {
    let params = RadarParams::default();
    let fs = params.range_oversampling * params.range_bandwidth;
    let replica = Chirp::new(params.range_bandwidth).replica(fs);
    let taps = replica.samples.len();
    let receive = ReceiveWindow {
        start: 6e-3,
        sample_rate: fs,
        len: 6 * taps,
    };
    let mut samples = vec![Complex32::ZERO; receive.len];
    samples[3 * taps] = Complex32::ONE;
    let raw = RawData::new(samples, receive, params.wavelength());
    let gain = |out: Compressed| -> f64 {
        let samples = out.data.samples();
        samples.iter().map(|v| f64::from(v.norm_sqr())).sum()
    };
    let plain = gain(compress(&raw, &replica, None));
    // Expected: (equalised, matched with the same window), dB.
    for (shape, expected) in [(RECT, (-0.19, -0.04)), (HAMMING, (-1.36, -1.36))] {
        let window = SpectralWindow {
            shape,
            bandwidth: params.range_bandwidth,
        };
        let db = |out| 10.0 * (plain / gain(out)).log10();
        let got = (
            db(compress_equalised(&raw, &replica, window)),
            db(matched(&raw, &replica, window)),
        );
        println!("{shape:?}: SNR {:.3} dB, matched {:.3} dB", got.0, got.1);
        assert!((got.0 - expected.0).abs() < 0.01 && (got.1 - expected.1).abs() < 0.01);
    }
}

/// [`Compressed::coverage`] is the loss of the peak with this filter too.
#[test]
fn coverage_is_the_loss_of_peak_amplitude() {
    let params = RadarParams::default();
    let fs = params.range_oversampling * params.range_bandwidth;
    let chirp = Chirp::new(params.range_bandwidth);
    let replica = chirp.replica(fs);
    let lag = 150;
    let receive = ReceiveWindow {
        start: 2.0 * 899_000.0 / SPEED_OF_LIGHT + replica.start,
        sample_rate: fs,
        len: replica.samples.len() + 299,
    };
    let trajectory = Trajectory::new(vec![0.0], vec![Vec3::ZERO]);
    let range = 899_000.0 + lag as f64 * params.range_spacing();
    let config = RawSimConfig {
        wavelength: params.wavelength(),
        chirp,
        pattern: AzimuthPattern::Isotropic,
    };
    let target = PointTarget::unit(Vec3::new(0.0, range, 0.0));
    let clean = simulate_raw(&trajectory, &[target], receive, &config);
    let mut dirty = clean.clone();
    // At the start of the pulse, where equalisation has the most gain.
    dirty.set_invalid(0, std::slice::from_ref(&(lag..lag + 90)));
    let window = SpectralWindow {
        shape: HAMMING,
        bandwidth: params.range_bandwidth,
    };
    let full = compress_equalised(&clean, &replica, window);
    let out = compress_equalised(&dirty, &replica, window);
    let ratio = out.data.pulse(0)[lag].norm() / full.data.pulse(0)[lag].norm();
    let coverage = out.coverage(0)[lag];
    println!("peak ratio {ratio:.5}, coverage {coverage:.5}");
    assert!((ratio - coverage).abs() < 1e-4);
}
