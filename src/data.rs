//! Range-compressed pulse data, the input of the back-projector.

use num_complex::Complex32;

use crate::geometry::Vec3;

/// Uniform one-way slant-range axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RangeAxis {
    /// Range of sample 0, m.
    pub start: f64,
    /// Sample spacing, m.
    pub spacing: f64,
    /// Number of samples per pulse.
    pub len: usize,
}

impl RangeAxis {
    /// Axis covering the ranges from every antenna position to every point, plus
    /// `margin` samples on both sides.
    ///
    /// For back-projection, `margin` has to be at least half the interpolation
    /// kernel length.
    ///
    /// # Panics
    /// If `positions` or `points` is empty.
    pub fn covering(positions: &[Vec3], points: &[Vec3], spacing: f64, margin: usize) -> Self {
        assert!(!positions.is_empty() && !points.is_empty());
        let (mut min, mut max) = (f64::INFINITY, 0.0f64);
        for &a in positions {
            for &p in points {
                let r = a.distance(p);
                min = min.min(r);
                max = max.max(r);
            }
        }
        Self {
            start: min - margin as f64 * spacing,
            spacing,
            len: ((max - min) / spacing).ceil() as usize + 1 + 2 * margin,
        }
    }

    /// Range of sample `i`, m.
    pub fn range(&self, i: usize) -> f64 {
        self.start + i as f64 * self.spacing
    }

    /// Fractional sample index of range `r`.
    pub fn index(&self, r: f64) -> f64 {
        (r - self.start) / self.spacing
    }
}

/// Range-compressed, basebanded pulses.
///
/// Samples are `f32` like the NISAR products and the planned GPU buffers.
#[derive(Debug, Clone, PartialEq)]
pub struct RangeCompressedData {
    /// Row-major samples, `[pulse][range]`.
    samples: Vec<Complex32>,
    range_axis: RangeAxis,
    wavelength: f64,
}

impl RangeCompressedData {
    /// `wavelength` is that of the carrier removed by basebanding, m.
    ///
    /// # Panics
    /// If `samples` is not a whole number of pulses, or the wavelength or range
    /// spacing is not positive.
    pub fn new(samples: Vec<Complex32>, range_axis: RangeAxis, wavelength: f64) -> Self {
        assert!(range_axis.len > 0 && range_axis.spacing > 0.0);
        assert!(wavelength > 0.0);
        assert!(
            samples.len().is_multiple_of(range_axis.len),
            "samples must be a whole number of pulses"
        );
        Self {
            samples,
            range_axis,
            wavelength,
        }
    }

    pub fn n_pulses(&self) -> usize {
        self.samples.len() / self.range_axis.len
    }

    pub fn range_axis(&self) -> &RangeAxis {
        &self.range_axis
    }

    pub fn wavelength(&self) -> f64 {
        self.wavelength
    }

    /// All samples, row-major `[pulse][range]`.
    pub fn samples(&self) -> &[Complex32] {
        &self.samples
    }

    /// Samples of pulse `n`.
    pub fn pulse(&self, n: usize) -> &[Complex32] {
        &self.samples[n * self.range_axis.len..][..self.range_axis.len]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn covering_axis_has_margin_on_both_sides() {
        let positions = [Vec3::ZERO];
        let points = [Vec3::new(100.0, 0.0, 0.0), Vec3::new(0.0, 131.0, 0.0)];
        let axis = RangeAxis::covering(&positions, &points, 2.0, 5);
        assert_eq!(axis.start, 90.0);
        assert!(axis.range(axis.len - 1) >= 131.0 + 10.0);
        assert_eq!(axis.index(axis.range(7)), 7.0);
    }
}
