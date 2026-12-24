//! Comparison of two complex images of the same scene on the same grid, such as an
//! image focused here and the official product.
//!
//! Images are given with rows along the track and columns in range. The azimuth
//! spectrum of a squinted acquisition is not centred on zero; functions that
//! interpolate along the track take its centre, in cycles per row.

use std::{f64::consts::PI, fmt, ops::Range};

use num_complex::{Complex32, Complex64};
use rayon::prelude::*;
use rustfft::{Fft, FftPlanner};

use crate::analysis::{AnalysisError, AxisResponse, measure_profile};

/// A rectangular image.
#[derive(Debug, Clone, Copy)]
pub struct View<'a> {
    pub data: &'a [Complex32],
    pub columns: usize,
}

impl<'a> View<'a> {
    /// # Panics
    /// If `data` is not a whole number of rows.
    pub fn new(data: &'a [Complex32], columns: usize) -> Self {
        assert!(columns > 0 && data.len().is_multiple_of(columns));
        Self { data, columns }
    }

    pub fn rows(&self) -> usize {
        self.data.len() / self.columns
    }

    /// # Panics
    /// If the pixel is outside the image.
    pub fn at(&self, row: usize, column: usize) -> Complex64 {
        let v = self.data[row * self.columns + column];
        Complex64::new(v.re.into(), v.im.into())
    }
}

/// Agreement of two images over some pixels.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Agreement {
    /// `Σ a b*`
    pub cross: Complex64,
    /// `Σ |a|²` and `Σ |b|²`
    pub power: (f64, f64),
    pub pixels: usize,
}

impl Agreement {
    pub fn of(a: View, b: View, rows: Range<usize>, columns: Range<usize>) -> Self {
        let mut sum = Self::default();
        for row in rows {
            for column in columns.clone() {
                let (a, b) = (a.at(row, column), b.at(row, column));
                sum.cross += a * b.conj();
                sum.power.0 += a.norm_sqr();
                sum.power.1 += b.norm_sqr();
                sum.pixels += 1;
            }
        }
        sum
    }

    /// Magnitude of the coherence, 0 to 1.
    pub fn coherence(&self) -> f64 {
        self.cross.norm() / (self.power.0 * self.power.1).sqrt()
    }

    /// Phase of `a` minus that of `b`, rad.
    pub fn phase(&self) -> f64 {
        self.cross.arg()
    }

    /// Mean power of `a` over that of `b`, dB.
    pub fn power_ratio_db(&self) -> f64 {
        10.0 * (self.power.0 / self.power.1).log10()
    }
}

/// Phase difference over an image, measured in cells of several pixels.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhaseTrend {
    /// Phase at the middle, rad.
    pub mean: f64,
    /// Change over the whole image along the track and in range, rad.
    pub along: f64,
    pub range: f64,
    /// Standard deviation about the plane given by the above, rad.
    pub residual: f64,
    pub cells: usize,
}

impl PhaseTrend {
    /// Fits a plane to the phases of `cell` x `cell` pixels, weighted with the
    /// magnitude of `Σ a b*`. The phase must not vary by more than ±π about its mean.
    /// `None` if there are less than two cells in either direction.
    pub fn of(a: View, b: View, cell: usize) -> Option<Self> {
        let (rows, columns) = (a.rows() / cell, a.columns / cell);
        if rows < 2 || columns < 2 {
            return None;
        }
        let whole = Agreement::of(a, b, 0..rows * cell, 0..columns * cell);
        let reference = whole.cross / whole.cross.norm();
        let cells: Vec<(f64, f64, f64, f64)> = (0..rows * columns)
            .into_par_iter()
            .map(|i| {
                let (row, column) = (i / columns, i % columns);
                let block = |i: usize| i * cell..(i + 1) * cell;
                let sum = Agreement::of(a, b, block(row), block(column));
                // From -1/2 to 1/2 across the image.
                let place = |i: usize, n: usize| (i as f64 + 0.5) / n as f64 - 0.5;
                let phase = (sum.cross * reference.conj()).arg();
                let weight = sum.cross.norm();
                (place(row, rows), place(column, columns), phase, weight)
            })
            .collect();
        // Weighted least squares for phase = m + s row + r column.
        let mut normal = [[0.0; 4]; 3];
        for &(y, x, phase, weight) in &cells {
            let terms = [1.0, y, x, phase];
            for (i, line) in normal.iter_mut().enumerate() {
                for (j, value) in line.iter_mut().enumerate() {
                    *value += weight * terms[i] * terms[j];
                }
            }
        }
        let [mean, along, range] = solve(normal)?;
        let (mut squares, mut weights) = (0.0, 0.0);
        for &(y, x, phase, weight) in &cells {
            squares += weight * (phase - mean - along * y - range * x).powi(2);
            weights += weight;
        }
        Some(Self {
            mean: (Complex64::cis(mean) * reference).arg(),
            along,
            range,
            residual: (squares / weights).sqrt(),
            cells: cells.len(),
        })
    }
}

/// Gaussian elimination on three equations with positive pivots.
fn solve(mut m: [[f64; 4]; 3]) -> Option<[f64; 3]> {
    for i in 0..3 {
        if m[i][i].abs() < 1e-300 {
            return None;
        }
        let pivot = m[i];
        for (k, line) in m.iter_mut().enumerate() {
            if k != i {
                let factor = line[i] / pivot[i];
                for (value, p) in line.iter_mut().zip(pivot) {
                    *value -= factor * p;
                }
            }
        }
    }
    Some(std::array::from_fn(|i| m[i][3] / m[i][i]))
}

/// Displacement of `a` relative to `b`: a target at row `y` in `b` is at `y + rows`
/// in `a`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Offset {
    pub rows: f64,
    pub columns: f64,
    /// Normalised correlation at this offset, 0 to 1.
    pub correlation: f64,
}

/// Transforms rows, then columns, of a square array in place.
fn transform(data: &mut [Complex64], n: usize, fft: &dyn Fft<f64>) {
    data.par_chunks_mut(n).for_each(|row| fft.process(row));
    transpose(data, n);
    data.par_chunks_mut(n).for_each(|row| fft.process(row));
    transpose(data, n);
}

fn transpose(data: &mut [Complex64], n: usize) {
    for i in 0..n {
        for j in 0..i {
            data.swap(i * n + j, j * n + i);
        }
    }
}

/// Frequency of bin `i` of `n`, cycles per sample, from -1/2 to 1/2.
fn frequency(i: usize, n: usize) -> f64 {
    let signed = if i < n.div_ceil(2) {
        i as f64
    } else {
        i as f64 - n as f64
    };
    signed / n as f64
}

/// Chip of `n` x `n` pixels with its azimuth spectrum moved to zero.
fn chip(view: View, (row, column): (usize, usize), n: usize, centre: f64) -> Vec<Complex64> {
    (0..n * n)
        .map(|i| {
            let (y, x) = (i / n, i % n);
            view.at(row + y, column + x) * Complex64::cis(-2.0 * PI * centre * y as f64)
        })
        .collect()
}

/// Magnitudes, less their mean, of a chip interpolated to twice the sampling, so that
/// taking the magnitude does not alias.
fn magnitudes(mut chip: Vec<Complex64>, n: usize, planner: &mut FftPlanner<f64>) -> Vec<Complex64> {
    transform(&mut chip, n, &*planner.plan_fft_forward(n));
    let m = 2 * n;
    let mut fine = vec![Complex64::ZERO; m * m];
    let place = |i: usize| if i < n / 2 { i } else { i + n };
    for (i, v) in chip.iter().enumerate() {
        fine[place(i / n) * m + place(i % n)] = *v;
    }
    transform(&mut fine, m, &*planner.plan_fft_inverse(m));
    let mean = fine.iter().map(|v| v.norm()).sum::<f64>() / (m * m) as f64;
    fine.iter()
        .map(|v| Complex64::from(v.norm() - mean))
        .collect()
}

/// What to correlate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Correlate {
    /// The complex pixels: precise, but needs images that are coherent.
    Pixels,
    /// Their magnitudes.
    Magnitudes,
}

/// Displacement between the chips of `n` x `n` pixels, a power of two, that start at
/// `origin` in both images. Displacements beyond `n / 4` pixels are not found.
/// `centre` is that of the azimuth spectrum, cycles per row.
///
/// # Panics
/// If the chip is not inside both images.
pub fn offset(
    a: View,
    b: View,
    origin: (usize, usize),
    n: usize,
    centre: f64,
    what: Correlate,
) -> Offset {
    assert!(n.is_power_of_two() && n >= 8);
    let mut planner = FftPlanner::new();
    let (mut a, mut b) = (chip(a, origin, n, centre), chip(b, origin, n, centre));
    let (m, scale) = match what {
        Correlate::Pixels => (n, 1.0),
        Correlate::Magnitudes => {
            a = magnitudes(a, n, &mut planner);
            b = magnitudes(b, n, &mut planner);
            (2 * n, 0.5)
        }
    };
    let energy = |v: &[Complex64]| v.iter().map(|v| v.norm_sqr()).sum::<f64>();
    let norm = (energy(&a) * energy(&b)).sqrt();
    let forward = planner.plan_fft_forward(m);
    transform(&mut a, m, &*forward);
    transform(&mut b, m, &*forward);
    let spectrum: Vec<Complex64> = a.iter().zip(&b).map(|(a, b)| a * b.conj()).collect();
    let mut correlation = spectrum.clone();
    transform(&mut correlation, m, &*planner.plan_fft_inverse(m));
    let signed = |i: usize| frequency(i, m) * m as f64;
    let near = |i: &usize| {
        let limit = m as f64 / 4.0;
        signed(i / m).abs() <= limit && signed(i % m).abs() <= limit
    };
    let best = (0..m * m).filter(near).max_by(|&i, &j| {
        let (i, j) = (correlation[i].norm_sqr(), correlation[j].norm_sqr());
        i.total_cmp(&j)
    });
    let best = best.expect("some lags are near");
    let (mut y, mut x) = (signed(best / m), signed(best % m));

    // Correlation at any lag, from the spectrum.
    let value = |y: f64, x: f64| {
        let phases = |lag: f64| -> Vec<Complex64> {
            (0..m)
                .map(|i| Complex64::cis(2.0 * PI * frequency(i, m) * lag))
                .collect()
        };
        let (down, across) = (phases(y), phases(x));
        spectrum
            .par_chunks(m)
            .zip(&down)
            .map(|(row, d)| {
                let sum: Complex64 = row.iter().zip(&across).map(|(s, a)| s * a).sum();
                sum * d
            })
            .sum::<Complex64>()
            .norm()
    };
    // Parabolas through three points along each axis, on ever finer scales.
    let mut step = 0.5;
    let mut top = value(y, x);
    for _ in 0..8 {
        let vertex = |before: f64, after: f64| {
            let curvature = before - 2.0 * top + after;
            if curvature < 0.0 {
                (0.5 * (before - after) / curvature).clamp(-1.0, 1.0) * step
            } else {
                0.0
            }
        };
        let dy = vertex(value(y - step, x), value(y + step, x));
        let dx = vertex(value(y, x - step), value(y, x + step));
        let moved = value(y + dy, x + dx);
        if moved >= top {
            (y, x, top) = (y + dy, x + dx, moved);
        }
        step *= 0.5;
    }
    Offset {
        rows: y * scale,
        columns: x * scale,
        correlation: top / (m * m) as f64 / norm,
    }
}

/// Mean and standard deviation of offsets.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OffsetStatistics {
    pub rows: (f64, f64),
    pub columns: (f64, f64),
    /// Mean.
    pub correlation: f64,
    pub chips: usize,
}

impl OffsetStatistics {
    /// Of the offsets of all chips that fit side by side into the images, leaving out
    /// those with a correlation below `least`. `None` if that is all.
    pub fn of(
        a: View,
        b: View,
        n: usize,
        centre: f64,
        what: Correlate,
        least: f64,
    ) -> Option<Self> {
        let (rows, columns) = (a.rows() / n, a.columns / n);
        let offsets: Vec<Offset> = (0..rows * columns)
            .map(|i| offset(a, b, (i / columns * n, i % columns * n), n, centre, what))
            .filter(|o| o.correlation >= least)
            .collect();
        let count = offsets.len() as f64;
        let statistics = |f: fn(&Offset) -> f64| {
            let mean = offsets.iter().map(f).sum::<f64>() / count;
            let variance = offsets.iter().map(|o| (f(o) - mean).powi(2)).sum::<f64>() / count;
            (mean, variance.sqrt())
        };
        (!offsets.is_empty()).then(|| Self {
            rows: statistics(|o| o.rows),
            columns: statistics(|o| o.columns),
            correlation: statistics(|o| o.correlation).0,
            chips: offsets.len(),
        })
    }
}

/// Response of a point-like target along the rows (range) and columns (track) of an
/// image; positions and widths in pixels.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PointResponse {
    /// Row and column of the peak in the image.
    pub position: (f64, f64),
    pub along: AxisResponse,
    pub range: AxisResponse,
    /// Interpolated value at the peak.
    pub peak: Complex64,
}

/// Interpolation factor of the cuts through point targets.
const FINE: usize = 32;
/// Side of the chip around a point target.
pub const TARGET_CHIP: usize = 64;

/// Measures the target whose brightest pixel is `(row, column)`, which must be at least
/// half of [`TARGET_CHIP`] from the edges.
pub fn point_response(
    view: View,
    (row, column): (usize, usize),
    centre: f64,
) -> Result<PointResponse, AnalysisError> {
    let n = TARGET_CHIP;
    let half = n / 2;
    if row < half || column < half || row + half > view.rows() || column + half > view.columns {
        return Err(AnalysisError::TooShort);
    }
    let origin = (row - half, column - half);
    let mut spectrum = chip(view, origin, n, centre);
    let mut planner = FftPlanner::new();
    transform(&mut spectrum, n, &*planner.plan_fft_forward(n));
    let value = |y: f64, x: f64| -> Complex64 {
        let phase = |i: usize, lag: f64| Complex64::cis(2.0 * PI * frequency(i, n) * lag);
        let across: Vec<Complex64> = (0..n).map(|i| phase(i, x)).collect();
        let sum: Complex64 = spectrum
            .chunks(n)
            .enumerate()
            .map(|(i, row)| {
                let sum: Complex64 = row.iter().zip(&across).map(|(s, a)| s * a).sum();
                sum * phase(i, y)
            })
            .sum();
        sum / (n * n) as f64
    };
    let (mut y, mut x) = (half as f64, half as f64);
    let mut responses = None;
    // The first pass centres the cuts, the others measure.
    for _ in 0..3 {
        let cut = |along: bool| -> Vec<f64> {
            (0..n * FINE)
                .into_par_iter()
                .map(|i| {
                    let t = i as f64 / FINE as f64;
                    let v = if along { value(t, x) } else { value(y, t) };
                    v.norm()
                })
                .collect()
        };
        let spacing = 1.0 / FINE as f64;
        let along = measure_profile(&cut(true), spacing)?;
        let range = measure_profile(&cut(false), spacing)?;
        (y, x) = (along.peak, range.peak);
        responses = Some((along, range));
    }
    let (along, range) = responses.expect("measured above");
    let shift = Complex64::cis(2.0 * PI * centre * y);
    Ok(PointResponse {
        position: (origin.0 as f64 + y, origin.1 as f64 + x),
        along,
        range,
        peak: value(y, x) * shift,
    })
}

/// Brightest pixels that stand out from their surroundings: at most `count`, each the
/// maximum of the [`TARGET_CHIP`] around it and its power at least `contrast` times
/// the mean power of the outer half of that chip.
pub fn point_targets(view: View, count: usize, contrast: f64) -> Vec<(usize, usize)> {
    let half = TARGET_CHIP / 2;
    let (rows, columns) = (view.rows(), view.columns);
    if rows <= 2 * half || columns <= 2 * half {
        return Vec::new();
    }
    let power = |row: usize, column: usize| view.data[row * columns + column].norm_sqr();
    let mut found: Vec<(f32, (usize, usize))> = (half..rows - half)
        .into_par_iter()
        .flat_map_iter(|row| {
            (half..columns - half).filter_map(move |column| {
                let top = power(row, column);
                let near = |d: usize| {
                    let area = (row - d..=row + d)
                        .flat_map(move |r| (column - d..=column + d).map(move |c| (r, c)));
                    area.map(|(r, c)| power(r, c))
                };
                if near(1).any(|p| p > top) || near(half - 1).any(|p| p > top) {
                    return None;
                }
                let total: f32 = near(half - 1).sum();
                let inner: f32 = near(half / 2).sum();
                let outside = ((2 * half - 1).pow(2) - (half + 1).pow(2)) as f32;
                let mean = (total - inner) / outside;
                let stands_out = f64::from(top) >= contrast * f64::from(mean);
                (top > 0.0 && stands_out).then_some((top, (row, column)))
            })
        })
        .collect();
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    found.into_iter().take(count).map(|(_, p)| p).collect()
}

impl fmt::Display for Agreement {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "coherence {:.4}, phase {:+.3} rad, power ratio {:+.2} dB",
            self.coherence(),
            self.phase(),
            self.power_ratio_db()
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::sinc;

    /// Centre of the azimuth spectrum, cycles per row; as for NISAR it wraps.
    const CENTRE: f64 = 0.62;

    /// Scatterers at random places, as seen through a sinc of 1.2 pixels, displaced.
    fn image(n: usize, shift: (f64, f64), targets: &[(f64, f64, f64)]) -> Vec<Complex32> {
        (0..n * n)
            .into_par_iter()
            .map(|i| {
                let (row, column) = ((i / n) as f64, (i % n) as f64);
                let mut sum = Complex64::ZERO;
                for (k, &(y, x, amplitude)) in targets.iter().enumerate() {
                    let (dy, dx) = (row - y - shift.0, column - x - shift.1);
                    let carrier = 2.0 * PI * CENTRE * dy + k as f64;
                    let value = amplitude * sinc(dy / 1.2) * sinc(dx / 1.2);
                    sum += Complex64::from_polar(value, carrier);
                }
                Complex32::new(sum.re as f32, sum.im as f32)
            })
            .collect()
    }

    fn noise(n: usize) -> f64 {
        ((n as f64 + 1.0) * 0.618_033_988_749_895 * 7919.0).fract()
    }

    fn clutter(n: usize) -> Vec<(f64, f64, f64)> {
        (0..400)
            .map(|k| {
                let place = |i: usize| n as f64 * noise(3 * k + i);
                (place(0), place(1), 0.2 + noise(3 * k + 2))
            })
            .collect()
    }

    #[test]
    fn displacements_are_found_to_a_fraction_of_a_pixel() {
        let n = 64;
        let targets = clutter(n);
        let reference = image(n, (0.0, 0.0), &targets);
        for shift in [(0.0, 0.0), (0.37, -1.83), (-5.2, 3.45)] {
            let moved = image(n, shift, &targets);
            let (a, b) = (View::new(&moved, n), View::new(&reference, n));
            for (what, tolerance) in [(Correlate::Pixels, 0.03), (Correlate::Magnitudes, 0.06)] {
                let o = offset(a, b, (0, 0), n, CENTRE, what);
                println!("{shift:?} {what:?}: {o:?}");
                assert!((o.rows - shift.0).abs() < tolerance);
                assert!((o.columns - shift.1).abs() < tolerance);
                assert!(o.correlation > 0.8 && o.correlation < 1.0 + 1e-9);
            }
        }
    }

    #[test]
    fn phase_planes_and_power_are_measured() {
        let n = 96;
        let reference = image(n, (0.0, 0.0), &clutter(n));
        let turned: Vec<Complex32> = reference
            .iter()
            .enumerate()
            .map(|(i, v)| {
                let (y, x) = ((i / n) as f64 / n as f64, (i % n) as f64 / n as f64);
                let phase = 3.0 + 0.4 * (y - 0.5) - 0.9 * (x - 0.5);
                v * 2.0 * Complex32::cis(phase as f32)
            })
            .collect();
        let (a, b) = (View::new(&turned, n), View::new(&reference, n));
        let whole = Agreement::of(a, b, 0..n, 0..n);
        assert!((whole.power_ratio_db() - 6.0206).abs() < 1e-3);
        assert!(whole.coherence() > 0.9 && whole.coherence() < 1.0);
        let trend = PhaseTrend::of(a, b, 8).unwrap();
        // The phase varies by 0.08 rad within a cell, which adds to the residual.
        println!("{trend:?}");
        assert!((trend.mean - 3.0).abs() < 0.01);
        assert!((trend.along - 0.4).abs() < 0.02 && (trend.range + 0.9).abs() < 0.02);
        assert!(trend.residual < 0.03 && trend.cells == 144);
        assert_eq!(PhaseTrend::of(a, b, 64), None);
        let same = Agreement::of(a, a, 3..9, 5..50);
        assert!((same.coherence() - 1.0).abs() < 1e-12 && same.phase().abs() < 1e-12);
    }

    #[test]
    fn point_targets_are_found_and_measured() {
        let n = 160;
        let targets = [(60.3, 71.8, 1.0), (100.0, 110.4, 0.3)];
        let data = image(n, (0.0, 0.0), &targets);
        let view = View::new(&data, n);
        let found = point_targets(view, 5, 100.0);
        assert_eq!(found, [(60, 72), (100, 110)]);
        let r = point_response(view, found[0], CENTRE).unwrap();
        println!("{r:?}");
        assert!((r.position.0 - 60.3).abs() < 0.02 && (r.position.1 - 71.8).abs() < 0.02);
        for axis in [r.along, r.range] {
            assert!((axis.width / (0.8859 * 1.2) - 1.0).abs() < 0.02);
            assert!((axis.pslr_db + 13.26).abs() < 0.6);
        }
        // Row 60 is not where the carrier has zero phase, the peak is.
        assert!((r.peak.norm() - 1.0).abs() < 0.02 && r.peak.arg().abs() < 0.05);
        assert!(point_response(view, (5, 80), CENTRE).is_err());
    }
}
