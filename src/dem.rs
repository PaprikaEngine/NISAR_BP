//! Terrain heights from GeoTIFF files.
//!
//! Digital elevation models such as Copernicus GLO-30 give heights above sea level
//! (a geoid), while the processor needs them above the WGS84 ellipsoid. A second
//! raster with the height of the geoid, such as `us_nga_egm08_25.tif` from
//! <https://cdn.proj.org>, is added to them.
//!
//! Only what these files need is supported: north-up grids in degrees of latitude and
//! longitude, one band, any numeric type.

use std::{fmt, fs::File, io::BufReader, path::Path};

use tiff::{
    decoder::{Decoder, DecodingResult, Limits},
    tags::Tag,
};

use crate::geolocation::Heights;

/// Why a raster could not be read.
#[derive(Debug)]
pub struct RasterError {
    path: String,
    reason: String,
}

impl fmt::Display for RasterError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "cannot use {}: {}", self.path, self.reason)
    }
}

impl std::error::Error for RasterError {}

/// Values on a regular grid of latitude and longitude, in degrees.
#[derive(Debug, Clone, PartialEq)]
pub struct Raster {
    /// Centre of the first (north-western) sample.
    pub west: f64,
    pub north: f64,
    /// Distance between samples, both positive.
    pub longitude_spacing: f64,
    pub latitude_spacing: f64,
    pub width: usize,
    /// Row by row from the north.
    pub values: Vec<f32>,
}

impl Raster {
    pub fn open(path: &Path) -> Result<Self, RasterError> {
        let fail = |reason: String| RasterError {
            path: path.display().to_string(),
            reason,
        };
        let failed = |e: tiff::TiffError| fail(e.to_string());
        let file = File::open(path).map_err(|e| fail(e.to_string()))?;
        let decoder = Decoder::new(BufReader::new(file)).map_err(failed)?;
        let mut decoder = decoder.with_limits(Limits::unlimited());
        let (width, height) = decoder.dimensions().map_err(failed)?;
        let scale = decoder.get_tag_f64_vec(Tag::ModelPixelScaleTag);
        let tie = decoder.get_tag_f64_vec(Tag::ModelTiepointTag);
        let (Ok(scale), Ok(tie)) = (scale, tie) else {
            return Err(fail("no position and pixel size (GeoTIFF tags)".into()));
        };
        let (&[dx, dy, ..], &[column, row, _, x, y, ..]) = (&scale[..], &tie[..]) else {
            return Err(fail("incomplete GeoTIFF tags".into()));
        };
        if !(dx > 0.0 && dy > 0.0 && dx < 10.0 && dy < 10.0) {
            return Err(fail(format!("pixels of {dx} by {dy} are not in degrees")));
        }
        let keys = decoder
            .get_tag_u16_vec(Tag::GeoKeyDirectoryTag)
            .unwrap_or_default();
        let key = |id: u16| {
            let entries = keys.as_chunks::<4>().0.iter().skip(1);
            entries.copied().find(|k| k[0] == id).map(|k| k[3])
        };
        // GTModelTypeGeoKey: 2 is geographic. GTRasterTypeGeoKey: the tie point is the
        // corner of a pixel (1, also the default) or its centre (2).
        if key(1024).is_some_and(|model| model != 2) {
            return Err(fail("not in latitude and longitude".into()));
        }
        let centre = if key(1025) == Some(2) { 0.0 } else { 0.5 };
        let values: Vec<f32> = match decoder.read_image().map_err(failed)? {
            DecodingResult::F32(v) => v,
            DecodingResult::F64(v) => v.into_iter().map(|v| v as f32).collect(),
            DecodingResult::I16(v) => v.into_iter().map(f32::from).collect(),
            DecodingResult::U16(v) => v.into_iter().map(f32::from).collect(),
            DecodingResult::I32(v) => v.into_iter().map(|v| v as f32).collect(),
            _ => return Err(fail("unsupported sample type".into())),
        };
        let (width, height) = (width as usize, height as usize);
        if values.len() != width * height || width < 4 || height < 4 {
            return Err(fail("expected one band of at least 4 x 4 samples".into()));
        }
        Ok(Self {
            west: x + (centre - column) * dx,
            north: y - (centre - row) * dy,
            longitude_spacing: dx,
            latitude_spacing: dy,
            width,
            values,
        })
    }

    pub fn height(&self) -> usize {
        self.values.len() / self.width
    }

    /// Value at a point by cubic convolution (Catmull-Rom), clamped to the raster
    /// within half a sample of it. `None` further outside, or if a sample needed is
    /// not finite.
    pub fn value(&self, latitude: f64, longitude: f64) -> Option<f64> {
        // The longitude may be given a turn off, as in 0..360.
        let east = (longitude - self.west + 0.5 * self.longitude_spacing).rem_euclid(360.0);
        let column = east / self.longitude_spacing - 0.5;
        let row = (self.north - latitude) / self.latitude_spacing;
        let height = self.height();
        let inside = |v: f64, n: usize| v >= -0.5 && v <= n as f64 - 0.5;
        if !(inside(column, self.width) && inside(row, height)) {
            return None;
        }
        let weights = |v: f64| {
            let first = v.floor();
            let t = v - first;
            let w = [
                ((-0.5 * t + 1.0) * t - 0.5) * t,
                (1.5 * t - 2.5) * t * t + 1.0,
                ((-1.5 * t + 2.0) * t + 0.5) * t,
                (0.5 * t - 0.5) * t * t,
            ];
            (first as i64 - 1, w)
        };
        let ((first_column, across), (first_row, down)) = (weights(column), weights(row));
        let clamp = |i: i64, n: usize| i.clamp(0, n as i64 - 1) as usize;
        let mut sum = 0.0;
        for (i, wy) in (first_row..).zip(down) {
            let line = &self.values[clamp(i, height) * self.width..][..self.width];
            for (j, wx) in (first_column..).zip(across) {
                sum += wx * wy * f64::from(line[clamp(j, self.width)]);
            }
        }
        sum.is_finite().then_some(sum)
    }
}

/// Heights above the ellipsoid from rasters.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Terrain {
    /// Heights above the geoid. The first raster that contains a point is used; where
    /// there is none the height is 0, as Copernicus has no files for the open sea.
    pub elevation: Vec<Raster>,
    /// Height of the geoid above the ellipsoid; 0 where there is none.
    pub geoid: Option<Raster>,
    /// Added everywhere, m.
    pub offset: f64,
}

impl Heights for Terrain {
    fn height(&self, latitude: f64, longitude: f64) -> f64 {
        let (latitude, longitude) = (latitude.to_degrees(), longitude.to_degrees());
        let value = |r: &Raster| r.value(latitude, longitude);
        let elevation = self.elevation.iter().find_map(value).unwrap_or(0.0);
        let geoid = self.geoid.as_ref().and_then(value).unwrap_or(0.0);
        elevation + geoid + self.offset
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tiff::encoder::{TiffEncoder, colortype::Gray32Float};

    /// A plane tilted in both directions, sampled every 0.1 degrees.
    fn plane(column: f64, row: f64) -> f64 {
        100.0 + 3.0 * column - 2.0 * row
    }

    /// Writes 12 x 9 samples with the centre of the first at 10 E, 50 N.
    fn write(name: &str, point: bool) -> std::path::PathBuf {
        let path = std::env::temp_dir().join(format!("nisar-bp-{}-{name}", std::process::id()));
        let values: Vec<f32> = (0..9 * 12)
            .map(|i| plane(f64::from(i % 12), f64::from(i / 12)) as f32)
            .collect();
        let mut encoder = TiffEncoder::new(File::create(&path).unwrap()).unwrap();
        let mut image = encoder.new_image::<Gray32Float>(12, 9).unwrap();
        let tags = image.encoder();
        let half = if point { 0.0 } else { 0.05 };
        let tie = [0.0, 0.0, 0.0, 10.0 - half, 50.0 + half, 0.0];
        tags.write_tag(Tag::ModelPixelScaleTag, &[0.1, 0.1, 0.0][..])
            .unwrap();
        tags.write_tag(Tag::ModelTiepointTag, &tie[..]).unwrap();
        let kind = if point { 2u16 } else { 1 };
        let keys = [1u16, 1, 0, 2, 1024, 0, 1, 2, 1025, 0, 1, kind];
        tags.write_tag(Tag::GeoKeyDirectoryTag, &keys[..]).unwrap();
        image.write_data(&values).unwrap();
        path
    }

    #[test]
    fn both_kinds_of_registration_give_the_same_heights() {
        for (name, point) in [("point.tif", true), ("area.tif", false)] {
            let path = write(name, point);
            let raster = Raster::open(&path).unwrap();
            std::fs::remove_file(&path).unwrap();
            assert_eq!((raster.width, raster.height()), (12, 9));
            // Cubic convolution reproduces planes away from the edges.
            for (column, row) in [(1.0, 1.0), (4.25, 3.5), (9.9, 6.7)] {
                for turn in [0.0, 360.0] {
                    let value = raster.value(50.0 - 0.1 * row, 10.0 + 0.1 * column + turn);
                    assert!((value.unwrap() - plane(column, row)).abs() < 1e-3);
                }
            }
            assert!(raster.value(50.04, 10.0).is_some());
            assert_eq!(raster.value(50.06, 10.0), None);
            assert_eq!(raster.value(49.0, 9.9), None);
            assert_eq!(raster.value(49.0, 11.2), None);

            let terrain = Terrain {
                elevation: vec![raster.clone()],
                geoid: Some(Raster {
                    values: vec![30.0; 9 * 12],
                    ..raster
                }),
                offset: 0.5,
            };
            let at = |lat: f64, lon: f64| terrain.height(lat.to_radians(), lon.to_radians());
            assert!((at(49.6, 10.3) - plane(3.0, 4.0) - 30.5).abs() < 1e-3);
            assert_eq!(at(0.0, 0.0), 0.5);
        }
    }

    #[test]
    fn other_files_are_refused() {
        let error = Raster::open(Path::new("/does/not/exist.tif")).unwrap_err();
        assert!(error.to_string().contains("exist.tif"), "{error}");
    }
}
