//! Groups an arbitrary list of pixels into compact tiles.
//!
//! The Vulkan back-projector describes each pixel relative to the centre of its
//! tile. Precision needs small tiles, speed needs many pixels in each.

use rayon::prelude::*;

use crate::geometry::Vec3;

/// Pixels close to each other.
#[derive(Debug, Clone, PartialEq)]
pub struct Tile {
    /// Middle of the bounding box of its pixels.
    pub centre: Vec3,
    /// Its pixels, as positions in [`Tiling::order`].
    pub pixels: std::ops::Range<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Tiling {
    /// Pixel indices, tile by tile.
    pub order: Vec<u32>,
    pub tiles: Vec<Tile>,
}

impl Tiling {
    /// Sorts `pixels` into cubes of side `extent` (m), so no pixel is farther than
    /// `extent * sqrt(3) / 2` from its tile's centre. This assumes nothing about the
    /// surface or the order of the pixels. Tiles hold at most `max_pixels`; fuller
    /// cubes give several.
    ///
    /// # Panics
    /// If `extent` or `max_pixels` is not positive, or there are more than 2³²
    /// pixels. Pixels must be finite and span less than 2³² `extent`.
    pub fn new(pixels: &[Vec3], extent: f64, max_pixels: usize) -> Self {
        assert!(extent > 0.0 && max_pixels > 0);
        assert!(u32::try_from(pixels.len()).is_ok(), "too many pixels");
        let (min, _) = bounds(pixels.iter().copied());
        // The conversion truncates, which is floor for these non-negative values.
        let cell = |p: Vec3| {
            let d = (p - min) * (1.0 / extent);
            [d.x as u32, d.y as u32, d.z as u32]
        };
        let mut keyed: Vec<([u32; 3], u32)> = pixels
            .par_iter()
            .enumerate()
            .map(|(i, &p)| (cell(p), i as u32))
            .collect();
        keyed.par_sort_unstable();

        let mut tiles = Vec::new();
        for cube in keyed.chunk_by(|a, b| a.0 == b.0) {
            for part in cube.chunks(max_pixels) {
                let start = tiles.last().map_or(0, |t: &Tile| t.pixels.end);
                let (min, max) = bounds(part.iter().map(|&(_, i)| pixels[i as usize]));
                tiles.push(Tile {
                    centre: (min + max) * 0.5,
                    pixels: start..start + part.len(),
                });
            }
        }
        Self {
            order: keyed.into_iter().map(|(_, i)| i).collect(),
            tiles,
        }
    }
}

/// Corners of the bounding box.
fn bounds(points: impl Iterator<Item = Vec3>) -> (Vec3, Vec3) {
    let inf = f64::INFINITY;
    points.fold(
        (Vec3::new(inf, inf, inf), Vec3::new(-inf, -inf, -inf)),
        |(lo, hi), p| {
            (
                Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
            )
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(pixels: &[Vec3], extent: f64, max_pixels: usize) -> Tiling {
        let tiling = Tiling::new(pixels, extent, max_pixels);
        let mut seen = vec![false; pixels.len()];
        let mut next = 0;
        for tile in &tiling.tiles {
            assert_eq!(tile.pixels.start, next);
            assert!((1..=max_pixels).contains(&tile.pixels.len()));
            next = tile.pixels.end;
            for &i in &tiling.order[tile.pixels.clone()] {
                assert!(!std::mem::replace(&mut seen[i as usize], true));
                let distance = pixels[i as usize].distance(tile.centre);
                assert!(distance <= extent * 0.75f64.sqrt() * (1.0 + 1e-9));
            }
        }
        assert_eq!(next, pixels.len());
        assert!(seen.iter().all(|&s| s));
        tiling
    }

    #[test]
    fn row_major_grid_gives_square_tiles() {
        let pixels: Vec<Vec3> = (0..100)
            .flat_map(|i| (0..100).map(move |j| Vec3::new(f64::from(i), f64::from(j), 6.4e6)))
            .collect();
        assert_eq!(check(&pixels, 25.0, 1 << 20).tiles.len(), 16);
        assert_eq!(check(&pixels, 25.0, 400).tiles.len(), 32);
    }

    #[test]
    fn scattered_and_repeated_points() {
        let mut pixels: Vec<Vec3> = (0..5000)
            .map(|i| {
                let t = f64::from(i);
                Vec3::new((t * 1.7).sin(), (t * 2.9).sin(), (t * 0.3).cos()) * 900.0
            })
            .collect();
        pixels.extend([Vec3::new(1.0, 2.0, 3.0); 10]);
        check(&pixels, 100.0, 7);
        assert!(check(&[], 1.0, 1).tiles.is_empty());
    }
}
