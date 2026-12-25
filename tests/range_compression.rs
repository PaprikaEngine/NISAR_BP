//! Raw chirp echoes through range compression, checked against the analytic
//! chirp response, the range-compressed simulator and, after back-projection,
//! the impulse-response theory.
//!
//! Run with `cargo test --test range_compression -- --nocapture` to see the
//! values.

use std::f64::consts::PI;

use nisar_bp::{
    analysis::{
        AxisResponse, CutSpec, IdealResponse, ImpulseResponse, ResolutionCells,
        measure_point_target, measure_profile,
    },
    bp_cpu::backproject,
    data::RangeAxis,
    geometry::{SPEED_OF_LIGHT, Trajectory, Vec3},
    interp::SincInterpolator,
    math::sinc,
    params::RadarParams,
    rangecomp::{
        Chirp, ChirpDirection, Compressed, RawData, ReceiveWindow, Replica, SpectralWindow,
        compress,
    },
    raw_sim::{RawSimConfig, simulate_raw},
    scene::Scene,
    sim::{AzimuthPattern, PointTarget, RangeWindow, SimConfig, simulate},
};
use num_complex::{Complex32, Complex64};
use rustfft::FftPlanner;

/// As in `impulse_response.rs`.
const TARGET: (f64, f64) = (7.3, -11.9);
const PEAK_TOL: f64 = 0.02; // m
const WIDTH_TOL: f64 = 0.01; // relative
const PSLR_TOL: f64 = 0.2; // dB
const ISLR_TOL: f64 = 0.2; // dB

const RECT: RangeWindow = RangeWindow::Rectangular;
const HAMMING: RangeWindow = RangeWindow::RaisedCosine { alpha: 0.54 };

fn params(bandwidth: f64) -> RadarParams {
    RadarParams {
        range_bandwidth: bandwidth,
        ..RadarParams::default()
    }
}

fn sample_rate(params: &RadarParams) -> f64 {
    params.range_oversampling * params.range_bandwidth
}

fn raw_config(params: &RadarParams, chirp: Chirp) -> RawSimConfig {
    RawSimConfig {
        wavelength: params.wavelength(),
        chirp,
        pattern: AzimuthPattern::Isotropic,
    }
}

/// Raw echoes of `targets`, compressed onto `axis`.
fn process(
    params: &RadarParams,
    trajectory: &Trajectory,
    targets: &[PointTarget],
    axis: RangeAxis,
    window: Option<RangeWindow>,
) -> Compressed {
    let chirp = Chirp::new(params.range_bandwidth);
    let replica = chirp.replica(sample_rate(params));
    let receive = ReceiveWindow::for_axis(&axis, &replica);
    let raw = simulate_raw(trajectory, targets, receive, &raw_config(params, chirp));
    compress(&raw, &replica, spectral(params, window))
}

fn spectral(params: &RadarParams, window: Option<RangeWindow>) -> Option<SpectralWindow> {
    window.map(|shape| SpectralWindow {
        shape,
        bandwidth: params.range_bandwidth,
    })
}

// ---------------------------------------------------------------------------
// Independent models of the compressed range response. `x` is the distance from
// the peak in resolution cells, `δ B`.

/// Plain matched filter: the autocorrelation of the continuous chirp.
fn matched_filter_response(chirp: &Chirp, x: f64) -> f64 {
    let delta = x.abs() / chirp.bandwidth;
    let rest = (chirp.duration - delta).max(0.0);
    rest / chirp.duration * sinc(chirp.bandwidth / chirp.duration * delta * rest)
}

/// Matched filter with a spectral window: the Fourier transform of
/// `|P(f)|² W(f)` over the band, with the chirp spectrum `P` from Fresnel
/// integrals. Sampling (aliasing) is ignored.
struct BandModel {
    /// Frequencies `f / B` in (0, 1/2) and `|P|² W` there, normalised.
    spectrum: Vec<(f64, f64)>,
}

impl BandModel {
    fn new(chirp: &Chirp, window: RangeWindow) -> Self {
        let (b, t) = (chirp.bandwidth, chirp.duration);
        let k = b / t;
        // F(x) = ∫0^x exp(jπu²/2) du, tabulated by Simpson's rule.
        const H: f64 = 5e-4;
        let f = |u: f64| Complex64::cis(0.5 * PI * u * u);
        let simpson = |a: f64, h: f64| (f(a) + f(a + 0.5 * h) * 4.0 + f(a + h)) * (h / 6.0);
        let x_max = (2.0 * k).sqrt() * t + 1.0;
        let mut table = vec![Complex64::ZERO];
        for i in 0..(x_max / H) as usize {
            table.push(table[i] + simpson(i as f64 * H, H));
        }
        let fresnel = |x: f64| {
            let i = (x.abs() / H) as usize;
            let value = table[i] + simpson(i as f64 * H, x.abs() - i as f64 * H);
            value * x.signum()
        };
        // Several points per ripple of the spectrum, of period about 1 / T.
        let n = (8.0 * b * t) as usize;
        let mut spectrum: Vec<(f64, f64)> = (0..n)
            .map(|i| {
                let nu = 0.5 * (i as f64 + 0.5) / n as f64;
                let centre = nu * b / k;
                let p = fresnel((2.0 * k).sqrt() * (0.5 * t - centre))
                    - fresnel((2.0 * k).sqrt() * (-0.5 * t - centre));
                let w = SpectralWindow {
                    shape: window,
                    bandwidth: 1.0,
                };
                (nu, p.norm_sqr() * w.weight(nu))
            })
            .collect();
        let total: f64 = spectrum.iter().map(|s| s.1).sum();
        spectrum.iter_mut().for_each(|s| s.1 /= total);
        Self { spectrum }
    }

    fn response(&self, x: f64) -> f64 {
        self.spectrum
            .iter()
            .map(|&(nu, s)| s * (2.0 * PI * nu * x).cos())
            .sum()
    }

    /// The figures of the response, by the definitions of the analysis module.
    fn ideal(&self) -> IdealResponse {
        const STEP: f64 = 0.01;
        const HALF: i32 = 2500; // 25 cells.
        let right: Vec<f64> = (0..=HALF)
            .map(|i| self.response(f64::from(i) * STEP).abs())
            .collect();
        let magnitude: Vec<f64> = right.iter().rev().chain(&right[1..]).copied().collect();
        let m = measure_profile(&magnitude, STEP).unwrap();
        let null = right.windows(2).position(|w| w[1] > w[0]).unwrap();
        IdealResponse {
            width: m.width,
            first_null: null as f64 * STEP,
            pslr_db: m.pslr_db,
            islr_db: m.islr_db,
        }
    }
}

// ---------------------------------------------------------------------------
// One target, one pulse.

/// Largest errors over ten sub-sample positions of the target in a receive window
/// that stays the same: position (m), phase (rad), amplitude, width (relative) and
/// PSLR (dB). With `band_limited` the echo passes an ideal filter of the width of
/// the sampling rate before it is sampled.
fn single_pulse_errors(
    params: &RadarParams,
    chirp: Chirp,
    window: Option<RangeWindow>,
    band_limited: bool,
) -> [f64; 5] {
    let fs = sample_rate(params);
    let replica = chirp.replica(fs);
    let cell = params.range_resolution();
    let trajectory = Trajectory::new(vec![0.0], vec![Vec3::ZERO]);
    let interpolator = SincInterpolator::default();
    let receive = ReceiveWindow {
        start: 2.0 * (900e3 - 40.0 * cell) / SPEED_OF_LIGHT - 0.5 * chirp.duration - 0.37 / fs,
        sample_rate: fs,
        len: replica.samples.len() + 100,
    };
    let mut worst = [0.0f64; 5];
    let mut positions = Vec::new();
    for k in 0..10 {
        let range = 900e3 + (0.0137 + 0.1 * f64::from(k)) * params.range_spacing();
        let target = PointTarget::unit(Vec3::new(0.0, 0.0, -range));
        let config = raw_config(params, chirp);
        let raw = if band_limited {
            const FINER: usize = 16;
            // Twice as long, for the filter not to wrap around into the echo.
            let len = 2 * receive.len;
            let fine = ReceiveWindow {
                sample_rate: fs * FINER as f64,
                len: len * FINER,
                ..receive
            };
            let fine = simulate_raw(&trajectory, &[target], fine, &config);
            decimate(fine.pulse(0), receive, FINER, params.wavelength())
        } else {
            simulate_raw(&trajectory, &[target], receive, &config)
        };
        let out = compress(&raw, &replica, spectral(params, window)).data;
        let axis = *out.range_axis();
        let at = |r: f64| {
            interpolator
                .interpolate(out.pulse(0), axis.index(r))
                .unwrap()
        };

        let value = at(range);
        let phase = (value * Complex64::cis(4.0 * PI * range / params.wavelength())).arg();
        let step = cell / 200.0;
        let magnitude: Vec<f64> = (-2400..=2400)
            .map(|i| at(range + f64::from(i) * step).norm())
            .collect();
        let m = measure_profile(&magnitude, step).unwrap();
        let errors = [
            m.peak - 2400.0 * step,
            phase,
            value.norm() - 1.0,
            m.width / (0.885_893 * cell) - 1.0,
            m.pslr_db + 13.261,
        ];
        positions.push(format!("{:+.2}", 1e3 * errors[0]));
        for (w, e) in worst.iter_mut().zip(errors) {
            *w = w.max(e.abs());
        }
    }
    println!(
        "{} MHz {:?}, {window:?}, band-limited {band_limited}: position {:.1e} m, phase \
         {:.1e} rad, amplitude {:.1e}, width {:+.3} %, PSLR {:.3} dB (largest errors)\n  \
         position errors, mm: {}",
        params.range_bandwidth / 1e6,
        chirp.direction,
        worst[0],
        worst[1],
        worst[2],
        100.0 * worst[3],
        worst[4],
        positions.join(" "),
    );
    worst
}

/// Low-pass filters `fine` to `window.sample_rate` and keeps every `factor`-th
/// sample.
fn decimate(fine: &[Complex32], window: ReceiveWindow, factor: usize, wavelength: f64) -> RawData {
    let mut planner = FftPlanner::<f64>::new();
    let mut spectrum: Vec<Complex64> = fine
        .iter()
        .map(|v| Complex64::new(v.re.into(), v.im.into()))
        .collect();
    planner.plan_fft_forward(fine.len()).process(&mut spectrum);
    let len = fine.len() / factor;
    spectrum.drain(len / 2..fine.len() - (len - len / 2));
    planner.plan_fft_inverse(len).process(&mut spectrum);
    let samples = spectrum[..window.len]
        .iter()
        .map(|v| v / fine.len() as f64)
        .map(|v| Complex32::new(v.re as f32, v.im as f32))
        .collect();
    RawData::new(samples, window, wavelength)
}

/// Bound on the position error due to the sampling of the ends of the pulse, m, for
/// a filter that passes frequencies up to `cutoff`.
///
/// The chirp starts and ends abruptly. Its samples stand for the integral over the
/// pulse, except at the ends: if the first sample lies `a` intervals after the start
/// of an echo, `0 <= a < 1`, the last lies `1 - a` before its end (`T fs` is whole
/// here), and there are `1/2 - a` samples too many at the start and too few at the
/// end. After compression these two impulses are the filtered pulse itself, near
/// its start and its end. With `h` the slope of the filtered pulse at its start, and
/// `M = T fs`, they add up to a slope of the response of at most `(1 - 2a) |h| / M`.
/// The magnitude of a sinc falls off as `1 - (π B δ)² / 6`, so its peak moves by
/// `δ = 3 |h| / (M (π B)²)`, or `c δ / 2` in range.
fn pulse_end_shift(params: &RadarParams, chirp: &Chirp, cutoff: f64) -> f64 {
    let samples = chirp.duration * sample_rate(params);
    // Convolution of the pulse with the derivative of the ideal low-pass filter.
    let n = 32 * samples.round() as usize;
    let step = chirp.duration / n as f64;
    let slope: Complex64 = (1..=n)
        .map(|k| {
            let x = k as f64 * step;
            let phase = 2.0 * PI * cutoff * x;
            let filter = 2.0 * cutoff * (phase.sin() / (phase * x) - phase.cos() / x);
            let weight = if k == n { 0.5 } else { 1.0 };
            chirp.value((x - 0.5 * chirp.duration).min(0.5 * chirp.duration))
                * (weight * filter * step)
        })
        .sum();
    let curvature = (PI * chirp.bandwidth).powi(2) / 3.0;
    0.5 * SPEED_OF_LIGHT * slope.norm() / samples / curvature
}

/// Position, phase, amplitude and shape of the plain matched-filter response, for
/// ten sub-sample positions of the target.
#[test]
fn single_pulse_peak_and_shape() {
    for bandwidth in [20e6, 40e6, 80e6] {
        for direction in [ChirpDirection::Up, ChirpDirection::Down] {
            let params = params(bandwidth);
            let chirp = Chirp {
                direction,
                ..Chirp::new(bandwidth)
            };
            let worst = single_pulse_errors(&params, chirp, None, false);
            // The echo may hold one sample more or less than the replica's 601
            // or more, which sets all these errors. The next test looks into that of
            // the position, 7.4 mm at 20 MHz and in proportion to 1 / B² otherwise.
            assert!(worst[0] < 0.01, "position");
            assert!(worst[1] < 2e-3, "phase");
            assert!(worst[2] < 4e-3, "amplitude");
            assert!(worst[3] < 3e-3, "width");
            assert!(worst[4] < 0.05, "PSLR");
        }
    }
}

/// The position errors come from sampling a pulse that is not band-limited, and are
/// as large as that explains. If the echo is filtered before it is sampled, only
/// the errors of the interpolator are left. These are small with a spectral window,
/// but not without, as the interpolator is not accurate beyond the band.
#[test]
fn position_errors_come_from_the_ends_of_the_pulse() {
    for bandwidth in [20e6, 40e6, 80e6] {
        let params = params(bandwidth);
        let chirp = Chirp::new(bandwidth);
        for window in [None, Some(RECT)] {
            let cutoff = 0.5 * window.map_or(sample_rate(&params), |_| bandwidth);
            let bound = pulse_end_shift(&params, &chirp, cutoff);
            let sampled = single_pulse_errors(&params, chirp, window, false)[0];
            let filtered = single_pulse_errors(&params, chirp, window, true)[0];
            println!(
                "{} MHz, {window:?}: position error {:.3} mm, {:.3} mm if band-limited, \
                 bound for the difference {:.3} mm",
                bandwidth / 1e6,
                1e3 * sampled,
                1e3 * filtered,
                1e3 * bound
            );
            assert!(sampled < bound + filtered);
            assert!(sampled > 0.7 * bound);
            if window.is_some() {
                assert!(filtered < 0.1 * sampled);
            }
        }
    }
}

/// The range axis does not depend on where in the pulse time is counted from:
/// an arbitrary sampled replica whose time reference is its leading edge, with a
/// receive window on the same clock, gives the same result.
#[test]
fn sampled_replica_with_another_time_reference() {
    let params = params(20e6);
    let chirp = Chirp::new(20e6);
    let centred = chirp.replica(sample_rate(&params));
    let shift = -centred.start;
    let leading = Replica {
        start: 0.0,
        ..centred.clone()
    };
    let axis = RangeAxis {
        start: 899_000.0,
        spacing: params.range_spacing(),
        len: 300,
    };
    let receive = ReceiveWindow::for_axis(&axis, &centred);
    let trajectory = Trajectory::new(vec![0.0], vec![Vec3::ZERO]);
    let target = PointTarget::unit(Vec3::new(0.0, 900e3, 0.0));
    let raw = simulate_raw(&trajectory, &[target], receive, &raw_config(&params, chirp));
    let shifted = RawData::new(
        raw.pulse(0).to_vec(),
        ReceiveWindow {
            start: receive.start + shift,
            ..receive
        },
        params.wavelength(),
    );
    let a = compress(&raw, &centred, None).data;
    let b = compress(&shifted, &leading, None).data;
    assert_eq!(a.range_axis().len, axis.len);
    assert!((a.range_axis().start - axis.start).abs() < 1e-6);
    assert!((b.range_axis().start - axis.start).abs() < 1e-6);
    assert_eq!(a.samples(), b.samples());
}

/// Replicas of the length of `chirpWaveform` in NISAR's products: 495, 1571 and 27
/// samples in the modes of 20, 40 and 5 MHz. They give the same positions as others.
#[test]
fn replica_of_the_length_of_nisar_products() {
    for (bandwidth, duration, rate, samples, same) in [
        (20e6, 20.6e-6, 24e6, 495, true),
        (40e6, 32.7e-6, 48e6, 1571, false),
        (5e6, 4.4e-6, 6e6, 27, true),
        (20e6, 25e-6, 24e6, 601, true),
    ] {
        let chirp = Chirp {
            duration,
            ..Chirp::new(bandwidth)
        };
        let (plain, replica) = (chirp.replica(rate), chirp.nisar_replica(rate));
        assert_eq!(replica.samples.len(), samples);
        assert_eq!(replica.start, -((samples / 2) as f64) / rate);
        // Only the length differs, if anything.
        assert_eq!(plain == replica, same);
        let first = (samples - plain.samples.len()) / 2;
        assert_eq!(
            plain.samples,
            replica.samples[first..][..plain.samples.len()]
        );
        assert!(
            replica
                .samples
                .iter()
                .all(|v| (v.norm() - 1.0).abs() < 1e-12)
        );

        let params = params(bandwidth);
        let axis = RangeAxis {
            start: 900e3 - 40.0 * SPEED_OF_LIGHT / (2.0 * rate),
            spacing: SPEED_OF_LIGHT / (2.0 * rate),
            len: 81,
        };
        let receive = ReceiveWindow::for_axis(&axis, &replica);
        let trajectory = Trajectory::new(vec![0.0], vec![Vec3::ZERO]);
        let target = PointTarget::unit(Vec3::new(0.0, 900e3, 0.0));
        let raw = simulate_raw(&trajectory, &[target], receive, &raw_config(&params, chirp));
        let compressed = compress(&raw, &replica, None).data;
        let peak = (0..81).max_by(|&a, &b| {
            let level = |i: usize| compressed.samples()[i].norm();
            level(a).total_cmp(&level(b))
        });
        assert_eq!(peak, Some(40));
    }
}

/// Only lags with the whole replica inside the window are output.
#[test]
fn output_covers_only_fully_compressed_lags() {
    let params = params(20e6);
    let replica = Chirp::new(20e6).replica(sample_rate(&params));
    let taps = replica.samples.len();
    let receive = ReceiveWindow {
        start: 6e-3,
        sample_rate: replica.sample_rate,
        len: taps + 9,
    };
    let raw = RawData::new(
        vec![Complex32::ZERO; receive.len],
        receive,
        params.wavelength(),
    );
    let axis = *compress(&raw, &replica, None).data.range_axis();
    assert_eq!(axis.len, 10);
    let start = SPEED_OF_LIGHT * (6e-3 - replica.start) / 2.0;
    assert!((axis.start - start).abs() < 1e-6);
}

// ---------------------------------------------------------------------------
// Against the range-compressed simulator.

/// Largest and RMS magnitude of `a - b`.
fn difference(a: &[Complex32], b: &[Complex32]) -> (f64, f64) {
    let norms: Vec<f64> = a
        .iter()
        .zip(b)
        .map(|(a, b)| f64::from((a - b).norm()))
        .collect();
    let rms = (norms.iter().map(|d| d * d).sum::<f64>() / norms.len() as f64).sqrt();
    (norms.into_iter().fold(0.0, f64::max), rms)
}

/// Sample-wise comparison with [`simulate`] on the same three targets.
///
/// The two differ mainly because of the finite time-bandwidth product of the
/// chirp. Unweighted, its response is `sinc(x (1 - |x| / BT))` rather than
/// `sinc(x)` at `x` cells, so the sidelobes are displaced. The difference grows
/// as `x / BT` near the peak and is limited by the `1 / (π x)` envelope further
/// out, at most about `sqrt(2 / (π BT))` for one target; twice that is allowed
/// for three. A Hamming window has much lower sidelobes, and so less to
/// displace. The model of the chirp response, unlike a bound, has to match
/// closely: what is left then is the sampling of the pulse ends and aliasing.
#[test]
fn agrees_with_the_compressed_simulator() {
    let cases = [
        (20e6, None),
        (20e6, Some(RECT)),
        (20e6, Some(HAMMING)),
        (40e6, None),
        (80e6, None),
        (80e6, Some(HAMMING)),
    ];
    for (bandwidth, window) in cases {
        let params = params(bandwidth);
        let scene = Scene::straight_line(&params, Some(32));
        let targets = [(0.0, 0.0), (20.0, 60.0), (-30.0, -90.5)]
            .map(|(a, c)| PointTarget::unit(scene.ground.point(a, c)));
        let positions = scene.trajectory.positions();
        let points = targets.map(|t| t.position);
        let axis = RangeAxis::covering(positions, &points, params.range_spacing(), 48);

        let got = process(&params, &scene.trajectory, &targets, axis, window).data;
        let axis = *got.range_axis();
        let config = SimConfig {
            window: window.unwrap_or_default(),
            ..SimConfig::new(&params)
        };
        let direct = simulate(&scene.trajectory, &targets, axis, &config);

        // The chirp model, tabulated finely in cells.
        let chirp = Chirp::new(bandwidth);
        let cells_per_metre = 2.0 * bandwidth / SPEED_OF_LIGHT;
        const STEP: f64 = 0.005;
        let reach = axis.len as f64 * axis.spacing * cells_per_metre;
        let band = window.map(|w| BandModel::new(&chirp, w));
        let table: Vec<f64> = (0..(reach / STEP) as usize + 2)
            .map(|i| {
                let x = i as f64 * STEP;
                band.as_ref()
                    .map_or_else(|| matched_filter_response(&chirp, x), |m| m.response(x))
            })
            .collect();
        let mut model = Vec::with_capacity(got.samples().len());
        for &position in positions {
            for i in 0..axis.len {
                let mut sum = Complex64::ZERO;
                for target in &targets {
                    let range = position.distance(target.position);
                    let x = ((axis.range(i) - range) * cells_per_metre).abs() / STEP;
                    let (j, f) = (x as usize, x.fract());
                    let envelope = table[j] * (1.0 - f) + table[j + 1] * f;
                    sum += envelope * Complex64::cis(-4.0 * PI * range / params.wavelength());
                }
                model.push(Complex32::new(sum.re as f32, sum.im as f32));
            }
        }

        let (max, rms) = difference(got.samples(), direct.samples());
        let (model_max, model_rms) = difference(got.samples(), &model);
        println!(
            "{} MHz, B T = {}, {window:?}, {reach:.0} cells: from simulate max {max:.2e} \
             rms {rms:.2e}; from the chirp model max {model_max:.2e} rms {model_rms:.2e}",
            bandwidth / 1e6,
            bandwidth * chirp.duration,
        );
        let bt = bandwidth * chirp.duration;
        let unweighted = 2.0 * (2.0 / (PI * bt)).sqrt();
        let bound = match window {
            Some(HAMMING) => 0.15 * unweighted,
            _ => unweighted,
        };
        assert!(max < bound, "{max} exceeds {bound}");
        // Each of three targets can be off by the sampling of its pulse ends.
        assert!(model_max < 6e-3, "{model_max}");
    }
}

// ---------------------------------------------------------------------------
// End to end.

/// Raw echoes of [`TARGET`], compressed, back-projected and measured, as in
/// `impulse_response.rs`.
fn measure(
    params: &RadarParams,
    scene: &Scene,
    window: Option<RangeWindow>,
    cells: ResolutionCells,
) -> ImpulseResponse {
    let first_null = IdealResponse::of(window.unwrap_or_default()).first_null;
    let along = CutSpec::for_first_null(cells.along);
    let cross = CutSpec::for_first_null(first_null * cells.cross);
    let positions = scene.trajectory.positions();
    let nominal = (TARGET.0 - 0.3 * cells.along, TARGET.1 + 0.3 * cells.cross);
    let ends: Vec<Vec3> = along
        .extremes()
        .map(|a| scene.ground.point(nominal.0 + a, TARGET.1))
        .into_iter()
        .chain(
            cross
                .extremes()
                .map(|c| scene.ground.point(TARGET.0, nominal.1 + c)),
        )
        .collect();
    let axis = RangeAxis::covering(
        positions,
        &ends,
        params.range_spacing(),
        SincInterpolator::default().taps() + 16,
    );
    let target = PointTarget::unit(scene.ground.point(TARGET.0, TARGET.1));
    let data = process(params, &scene.trajectory, &[target], axis, window).data;
    measure_point_target(&data, positions, &scene.ground, nominal, along, cross).unwrap()
}

fn cells(params: &RadarParams, scene: &Scene) -> ResolutionCells {
    ResolutionCells::new(
        &scene.trajectory,
        &scene.ground,
        TARGET,
        params.wavelength(),
        params.range_bandwidth,
    )
}

fn check_axis(label: &str, r: AxisResponse, position: f64, cell: f64, ideal: IdealResponse) {
    let width = ideal.width * cell;
    println!(
        "{label}: peak error {:+.4} m, width {:.3} m (theory {width:.3}, {:+.3} %), \
         PSLR {:.3} (theory {:.3}), ISLR {:.3} (theory {:.3})",
        r.peak - position,
        r.width,
        100.0 * (r.width / width - 1.0),
        r.pslr_db,
        ideal.pslr_db,
        r.islr_db,
        ideal.islr_db,
    );
    assert!((r.peak - position).abs() < PEAK_TOL, "{label}: peak");
    assert!((r.width / width - 1.0).abs() < WIDTH_TOL, "{label}: width");
    assert!(
        (r.pslr_db - ideal.pslr_db).abs() < PSLR_TOL,
        "{label}: PSLR"
    );
    assert!(
        (r.islr_db - ideal.islr_db).abs() < ISLR_TOL,
        "{label}: ISLR"
    );
}

fn check(params: &RadarParams, window: Option<RangeWindow>, range: IdealResponse) {
    let scenes = [
        ("line", Scene::straight_line(params, None)),
        ("orbit", Scene::circular_orbit(params, None)),
    ];
    for (name, scene) in scenes {
        let cells = cells(params, &scene);
        println!("{name}, {} MHz, {window:?}", params.range_bandwidth / 1e6);
        let r = measure(params, &scene, window, cells);
        let sinc = IdealResponse::of(RECT);
        check_axis("  along", r.along, TARGET.0, cells.along, sinc);
        check_axis("  cross", r.cross, TARGET.1, cells.cross, range);
    }
}

/// The plain matched filter meets the textbook sinc figures.
#[test]
fn matched_filter_end_to_end() {
    for bandwidth in [20e6, 40e6, 80e6] {
        check(&params(bandwidth), None, IdealResponse::of(RECT));
    }
}

/// With a spectral window the finite time-bandwidth product shows: at `B T =
/// 500` the response misses the window's ideal figures by more than the
/// tolerances. The expected figures are therefore those of the independent
/// Fresnel-integral model of the chirp spectrum, with the same tolerances.
#[test]
fn windowed_compression_end_to_end() {
    let params = params(20e6);
    for window in [RECT, HAMMING] {
        let chirp = Chirp::new(params.range_bandwidth);
        let model = BandModel::new(&chirp, window).ideal();
        let ideal = IdealResponse::of(window);
        println!("{window:?}: ideal {ideal:?}\n  chirp model {model:?}");
        // The departure from the ideal is real and outside the tolerances.
        assert!((model.islr_db - ideal.islr_db).abs() > ISLR_TOL);
        check(&params, Some(window), model);
    }
}

// ---------------------------------------------------------------------------
// Irregular pulse times and invalid samples.

/// Pseudo-random number in [0, 1), a fixed function of `n`.
fn noise(n: usize) -> f64 {
    ((n as f64 + 1.0) * 0.618_033_988_749_895 * 7919.0).fract()
}

/// The orbit of [`Scene::circular_orbit`] with every pulse interval dithered by
/// up to ±20 % and the rate drifting by ±5 % across the aperture.
#[test]
fn irregular_pulse_times() {
    let params = params(20e6);
    let mut scene = Scene::circular_orbit(&params, None);
    let n = scene.trajectory.len();
    let mut time = 0.0;
    let mut times: Vec<f64> = (0..n)
        .map(|i| {
            let drift = 0.05 * (i as f64 / n as f64 - 0.5) * 2.0;
            time += (1.0 + drift + 0.4 * (noise(i) - 0.5)) / params.prf;
            time
        })
        .collect();
    let middle = 0.5 * (times[0] + times[n - 1]);
    times.iter_mut().for_each(|t| *t -= middle);
    let radius = params.earth_radius + params.altitude;
    let positions = times
        .iter()
        .map(|t| {
            let (sin, cos) = (params.platform_speed * t / radius).sin_cos();
            Vec3::new(sin, 0.0, cos) * radius
        })
        .collect();
    scene.trajectory = Trajectory::new(times, positions);

    let cells = cells(&params, &scene);
    let r = measure(&params, &scene, None, cells);
    let ideal = IdealResponse::of(RECT);
    check_axis("irregular along", r.along, TARGET.0, cells.along, ideal);
    check_axis("irregular cross", r.cross, TARGET.1, cells.cross, ideal);
}

/// Echoes of one target with a gap in some of the pulses. `gap` gives, for pulse
/// `n` and the echo's first raw sample and length, the invalid range.
fn gapped(
    params: &RadarParams,
    scene: &Scene,
    axis: RangeAxis,
    gap: impl Fn(usize, usize, usize) -> Option<std::ops::Range<usize>>,
) -> RawData {
    let chirp = Chirp::new(params.range_bandwidth);
    let replica = chirp.replica(sample_rate(params));
    let receive = ReceiveWindow::for_axis(&axis, &replica);
    let position = scene.ground.point(TARGET.0, TARGET.1);
    let mut raw = simulate_raw(
        &scene.trajectory,
        &[PointTarget::unit(position)],
        receive,
        &raw_config(params, chirp),
    );
    for (n, antenna) in scene.trajectory.positions().iter().enumerate() {
        let delay = 2.0 * antenna.distance(position) / SPEED_OF_LIGHT;
        let first = (delay - 0.5 * chirp.duration - receive.start) * receive.sample_rate;
        if let Some(range) = gap(n, first.ceil() as usize, replica.samples.len()) {
            raw.set_invalid(n, &[range]);
        }
    }
    raw
}

/// 40 % of the pulses lose 30 % of the target's echo, either at a position that
/// jumps from pulse to pulse or always the middle of the chirp.
#[test]
fn gapped_pulses_still_focus() {
    let params = params(20e6);
    let scene = Scene::circular_orbit(&params, None);
    let cells = cells(&params, &scene);
    let ideal = IdealResponse::of(RECT);
    let along = CutSpec::for_first_null(cells.along);
    let cross = CutSpec::for_first_null(cells.cross);
    let positions = scene.trajectory.positions();
    let target = scene.ground.point(TARGET.0, TARGET.1);
    let ends: Vec<Vec3> = along
        .extremes()
        .map(|a| scene.ground.point(TARGET.0 + a, TARGET.1))
        .into_iter()
        .chain(
            cross
                .extremes()
                .map(|c| scene.ground.point(TARGET.0, TARGET.1 + c)),
        )
        .collect();
    let axis = RangeAxis::covering(positions, &ends, params.range_spacing(), 56);
    let interpolator = SincInterpolator::default();
    let replica = Chirp::new(params.range_bandwidth).replica(sample_rate(&params));

    // Without gaps the peak is 0.25 % low: T fs is a whole number here, so an
    // echo between samples holds one sample less than the replica (0.17 %), and
    // the interpolator is inexact for what the plain matched filter passes
    // beyond the band.
    let mut clean = 1.0;
    for (name, moving) in [
        ("no gaps", None),
        ("moving gaps", Some(true)),
        ("fixed gaps", Some(false)),
    ] {
        let raw = gapped(&params, &scene, axis, |n, first, len| {
            let moving = moving?;
            let gap = len * 3 / 10;
            let offset = if moving {
                (noise(n + 7777) * (len - gap) as f64) as usize
            } else {
                (len - gap) / 2
            };
            (noise(n) < 0.4).then(|| first + offset..first + offset + gap)
        });
        let out = compress(&raw, &replica, None);
        let n = positions.len() as f64;
        let expected = (0..positions.len())
            .map(|p| {
                let x = axis.index(positions[p].distance(target)).round() as usize;
                f64::from(out.coverage(p)[x])
            })
            .sum::<f64>()
            / n;
        let peak =
            backproject(&out.data, positions, &[target], &interpolator)[0] / Complex64::from(n);
        let r = measure_point_target(&out.data, positions, &scene.ground, TARGET, along, cross)
            .unwrap();
        println!(
            "{name}: peak amplitude {:.4} ({:+.2} dB; coverage predicts {expected:.4}), \
             phase {:.1e} rad",
            peak.norm(),
            20.0 * peak.norm().log10(),
            peak.arg()
        );
        for (axis_name, a, position, cell) in [
            ("along", r.along, TARGET.0, cells.along),
            ("cross", r.cross, TARGET.1, cells.cross),
        ] {
            println!(
                "  {axis_name}: peak error {:+.4} m, width {:+.3} %, PSLR {:.3}, ISLR {:.3}",
                a.peak - position,
                100.0 * (a.width / (ideal.width * cell) - 1.0),
                a.pslr_db,
                a.islr_db
            );
            // Focusing stays in place; the shape is reported, not asserted.
            assert!((a.peak - position).abs() < PEAK_TOL, "{name} {axis_name}");
        }
        if moving.is_none() {
            clean = peak.norm();
            assert!((clean - 1.0).abs() < 4e-3, "{clean}");
        }
        assert!((peak.norm() / clean - expected).abs() < 1e-3, "{name}");
        assert!(peak.arg().abs() < 2e-3, "{name}");
        if moving.is_some() {
            assert!((0.85..0.91).contains(&expected), "{expected}");
        }
    }
}

/// What is in the invalid samples does not matter, and the reported coverage is
/// the loss of the peak, with or without a spectral window.
#[test]
fn coverage_is_the_loss_of_peak_amplitude() {
    let params = params(20e6);
    let chirp = Chirp::new(20e6);
    let replica = chirp.replica(sample_rate(&params));
    let taps = replica.samples.len();
    let axis = RangeAxis {
        start: 899_000.0,
        spacing: params.range_spacing(),
        len: 300,
    };
    let receive = ReceiveWindow::for_axis(&axis, &replica);
    // Exactly on output sample 150.
    let lag = 150;
    let trajectory = Trajectory::new(vec![0.0], vec![Vec3::ZERO]);
    let target = PointTarget::unit(Vec3::new(0.0, axis.range(lag), 0.0));
    let clean = simulate_raw(&trajectory, &[target], receive, &raw_config(&params, chirp));
    // An unsorted, overlapping pair at the start of the pulse, and one inside it.
    let gaps = [
        lag + 50..lag + 90,
        lag.saturating_sub(10)..lag + 60,
        lag + taps - 100..lag + taps - 70,
    ];
    let mut samples = clean.pulse(0).to_vec();
    for gap in &gaps {
        samples[gap.clone()].fill(Complex32::new(f32::NAN, 1e30));
    }
    let mut dirty = RawData::new(samples, receive, params.wavelength());
    dirty.set_invalid(0, &gaps);
    assert_eq!(dirty.invalid(0), [gaps[1].start..lag + 90, gaps[2].clone()]);

    for window in [None, Some(HAMMING)] {
        let window = spectral(&params, window);
        let full = compress(&clean, &replica, window);
        let out = compress(&dirty, &replica, window);
        assert!(out.data.samples().iter().all(|v| v.norm().is_finite()));
        let coverage = out.coverage(0);
        let ratio = out.data.pulse(0)[lag].norm() / full.data.pulse(0)[lag].norm();
        println!(
            "{window:?}: peak ratio {ratio:.5}, coverage {:.5}",
            coverage[lag]
        );
        assert!((ratio - coverage[lag]).abs() < 1e-4);
        // Lags whose replica misses every gap are untouched.
        assert_eq!(coverage.len(), axis.len);
        assert!(full.coverage(0).iter().all(|&c| c == 1.0));
        // Unweighted, the coverage is the fraction of replica samples left.
        if window.is_none() {
            for (m, &c) in coverage.iter().enumerate() {
                let valid = (m..m + taps)
                    .filter(|i| !gaps.iter().any(|g| g.contains(i)))
                    .count();
                assert!((f64::from(c) - valid as f64 / taps as f64).abs() < 1e-6);
            }
        }
    }
}
