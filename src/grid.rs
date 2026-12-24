//! Output grids on a local ground patch.
//!
//! These only produce pixel positions; the back-projector takes any list of them.

use crate::geometry::Vec3;

/// Orthonormal local axes at a scene centre.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LocalFrame {
    pub origin: Vec3,
    /// Horizontal, along the platform's heading.
    pub along: Vec3,
    /// Horizontal, perpendicular to `along`, pointing away from the platform.
    pub cross: Vec3,
    pub up: Vec3,
}

impl LocalFrame {
    /// Frame at `origin` with vertical `up`, for a platform at `platform` heading
    /// along `heading` (neither direction needs to be normalised).
    pub fn new(origin: Vec3, up: Vec3, platform: Vec3, heading: Vec3) -> Self {
        let up = up.normalized();
        let along = (heading - up * heading.dot(up)).normalized();
        let left = up.cross(along);
        let cross = if (origin - platform).dot(left) < 0.0 {
            -left
        } else {
            left
        };
        Self {
            origin,
            along,
            cross,
            up,
        }
    }
}

/// Shape of the ground around the scene centre.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Surface {
    /// The horizontal plane of the local frame.
    Plane,
    /// A sphere of this radius (m), touching that plane from below at the origin.
    Sphere { radius: f64 },
}

/// Piece of ground with local along-track / cross-track coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GroundPatch {
    pub frame: LocalFrame,
    pub surface: Surface,
}

impl GroundPatch {
    /// Position of the ground point at local coordinates `(along, cross)`, m.
    ///
    /// On a sphere the point lies at arc length `hypot(along, cross)` from the
    /// origin, in the direction the coordinates give. Distances along the axes
    /// through the origin are therefore exact; elsewhere they are distorted by a
    /// relative amount of order `(distance / radius)²`.
    pub fn point(&self, along: f64, cross: f64) -> Vec3 {
        let f = &self.frame;
        let offset = f.along * along + f.cross * cross;
        match self.surface {
            Surface::Plane => f.origin + offset,
            Surface::Sphere { radius } => {
                let angle = along.hypot(cross) / radius;
                if angle == 0.0 {
                    return f.origin;
                }
                // 1 - cos(angle), without cancellation for small angles.
                let drop = 2.0 * (angle / 2.0).sin().powi(2);
                f.origin + offset * (angle.sin() / angle) - f.up * (radius * drop)
            }
        }
    }
}

/// Regular along-track × cross-track pixel grid on a [`GroundPatch`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GroundGrid {
    pub patch: GroundPatch,
    /// Local `(along, cross)` coordinates of the middle of the grid, m. With odd
    /// pixel counts this is the centre pixel, else it lies between pixels.
    pub centre: (f64, f64),
    pub n_along: usize,
    pub n_cross: usize,
    /// Pixel spacings, m.
    pub along_spacing: f64,
    pub cross_spacing: f64,
}

impl GroundGrid {
    /// Along-track coordinate of row 0, m.
    pub fn along_start(&self) -> f64 {
        self.centre.0 - (self.n_along as f64 - 1.0) / 2.0 * self.along_spacing
    }

    /// Cross-track coordinate of column 0, m.
    pub fn cross_start(&self) -> f64 {
        self.centre.1 - (self.n_cross as f64 - 1.0) / 2.0 * self.cross_spacing
    }

    /// Pixel positions, row-major `[along][cross]`.
    pub fn pixels(&self) -> Vec<Vec3> {
        let (along_start, cross_start) = (self.along_start(), self.cross_start());
        (0..self.n_along)
            .flat_map(|i| (0..self.n_cross).map(move |j| (i, j)))
            .map(|(i, j)| {
                self.patch.point(
                    along_start + i as f64 * self.along_spacing,
                    cross_start + j as f64 * self.cross_spacing,
                )
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    #[test]
    fn cross_axis_points_away_from_the_platform_on_either_side() {
        for side in [1.0, -1.0] {
            let origin = Vec3::new(0.0, side * 500.0, 0.0);
            let frame = LocalFrame::new(origin, Z, Z * 700.0, X);
            assert_eq!(frame.cross, Vec3::new(0.0, side, 0.0));
            assert_eq!(frame.along, X);
        }
    }

    #[test]
    fn sphere_points_stay_on_the_sphere_at_the_right_arc_length() {
        let radius = 6371e3;
        let up = Vec3::new(0.0, 0.6, 0.8);
        let patch = GroundPatch {
            frame: LocalFrame::new(up * radius, up, Z * 7e6, X),
            surface: Surface::Sphere { radius },
        };
        let p = patch.point(3000.0, 4000.0);
        assert!((p.norm() - radius).abs() < 1e-8);
        let arc = 2.0 * radius * (p.distance(patch.frame.origin) / (2.0 * radius)).asin();
        assert!((arc - 5000.0).abs() < 1e-6);
    }

    #[test]
    fn grid_is_row_major_and_centred() {
        let grid = GroundGrid {
            patch: GroundPatch {
                frame: LocalFrame::new(Vec3::ZERO, Z, Vec3::new(0.0, -5.0, 5.0), X),
                surface: Surface::Plane,
            },
            centre: (10.0, 20.0),
            n_along: 3,
            n_cross: 5,
            along_spacing: 2.0,
            cross_spacing: 3.0,
        };
        let pixels = grid.pixels();
        assert_eq!(pixels.len(), 15);
        assert_eq!(pixels[0], Vec3::new(8.0, 14.0, 0.0));
        assert_eq!(pixels[1], Vec3::new(8.0, 17.0, 0.0));
        assert_eq!(pixels[7], Vec3::new(10.0, 20.0, 0.0));
    }
}
