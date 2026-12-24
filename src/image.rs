//! Focused complex image on a regular along-track × cross-track grid.

use num_complex::Complex64;

/// Row-major complex image, `[along-track][cross-track]`.
///
/// # Phase
///
/// Back-projection removes `exp(-j 4π R / λ)` at each *pixel's* range, so a point
/// target has its own phase at its own position, but the image keeps a carrier of
/// about `2 sin(incidence) / λ` cycles per metre in ground range (some 5 cycles/m
/// for NISAR). At metre-scale pixel spacing the carrier is aliased. This does not
/// affect magnitudes, but interpolating the complex image has to allow for it;
/// for point-target analysis it is simplest to back-project onto a finer grid.
#[derive(Debug, Clone, PartialEq)]
pub struct ComplexImage {
    /// Pixels, row-major with `n_cross` pixels per row.
    pub data: Vec<Complex64>,
    pub n_along: usize,
    pub n_cross: usize,
    /// Along-track distance between rows, m.
    pub along_spacing: f64,
    /// Cross-track (ground-range) distance between columns, m.
    pub cross_spacing: f64,
    /// Along-track coordinate of row 0 relative to the scene centre, m.
    pub along_start: f64,
    /// Cross-track coordinate of column 0 relative to the scene centre, m.
    pub cross_start: f64,
}

impl ComplexImage {
    pub fn get(&self, i_along: usize, i_cross: usize) -> Complex64 {
        self.row(i_along)[i_cross]
    }

    /// Cross-track line at along-track index `i_along`.
    pub fn row(&self, i_along: usize) -> &[Complex64] {
        &self.data[i_along * self.n_cross..][..self.n_cross]
    }

    /// Along-track coordinate of row `i`, m.
    pub fn along(&self, i: usize) -> f64 {
        self.along_start + i as f64 * self.along_spacing
    }

    /// Cross-track coordinate of column `i`, m.
    pub fn cross(&self, i: usize) -> f64 {
        self.cross_start + i as f64 * self.cross_spacing
    }

    /// Indices `(i_along, i_cross)` of the pixel with the largest magnitude.
    ///
    /// # Panics
    /// If the image is empty.
    pub fn peak(&self) -> (usize, usize) {
        let (i, _) = self
            .data
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.norm_sqr().total_cmp(&b.1.norm_sqr()))
            .expect("image is empty");
        (i / self.n_cross, i % self.n_cross)
    }
}
