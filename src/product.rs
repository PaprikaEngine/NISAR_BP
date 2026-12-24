//! Focused images on disk.
//!
//! An image `NAME` consists of
//!
//! - `NAME.c64`: the pixels row by row, each a pair of little-endian `f32`, real part
//!   first (`complex64` of NumPy);
//! - `NAME.coverage`: one byte per pixel, the share of the processed beam during which
//!   it was recorded, in percent;
//! - `NAME.txt`: lines `key = value` that describe both, among them `rows` and
//!   `columns`;
//! - `NAME.png`: a picture of the amplitude, see [`quicklook`].

use std::{
    fmt::Display,
    fs,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
};

use num_complex::Complex32;
use rayon::prelude::*;

/// Description of an image, in order.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Description(Vec<(String, String)>);

impl Description {
    /// Adds an entry or replaces that with the same key.
    pub fn set(&mut self, key: &str, value: impl Display) {
        let value = value.to_string().replace('\n', " ");
        match self.0.iter_mut().find(|(k, _)| k == key) {
            Some(entry) => entry.1 = value,
            None => self.0.push((key.into(), value)),
        }
    }

    pub fn get(&self, key: &str) -> Option<&str> {
        let entry = self.0.iter().find(|(k, _)| k == key);
        entry.map(|(_, value)| value.as_str())
    }

    /// The value of `key` as a number or the like.
    pub fn parse<T: std::str::FromStr>(&self, key: &str) -> io::Result<T> {
        self.get(key)
            .and_then(|v| v.parse().ok())
            .ok_or_else(|| invalid(format!("no valid {key:?} in the description")))
    }

    fn from_text(text: &str) -> Self {
        let entries = text.lines().filter_map(|line| line.split_once(" = "));
        Self(entries.map(|(k, v)| (k.into(), v.into())).collect())
    }

    fn to_text(&self) -> String {
        let lines = self.0.iter().map(|(k, v)| format!("{k} = {v}\n"));
        lines.collect()
    }
}

/// An image with its description.
#[derive(Debug, Clone, PartialEq)]
pub struct Product {
    pub rows: usize,
    pub columns: usize,
    pub image: Vec<Complex32>,
    /// 0 to 1.
    pub coverage: Vec<f32>,
    pub description: Description,
}

fn invalid(reason: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

/// `name` with something appended, whatever dots it contains.
fn file(name: &Path, extension: &str) -> PathBuf {
    let mut path = name.as_os_str().to_owned();
    path.push(extension);
    path.into()
}

impl Product {
    /// Writes the four files, replacing any of these names.
    ///
    /// # Panics
    /// If the sizes do not fit together.
    pub fn write(&self, name: &Path) -> io::Result<()> {
        let n = self.rows * self.columns;
        assert!(self.image.len() == n && self.coverage.len() == n);
        let mut out = BufWriter::new(fs::File::create(file(name, ".c64"))?);
        for v in &self.image {
            out.write_all(&v.re.to_le_bytes())?;
            out.write_all(&v.im.to_le_bytes())?;
        }
        out.flush()?;
        let percent = |c: &f32| (100.0 * c).round() as u8;
        let coverage: Vec<u8> = self.coverage.iter().map(percent).collect();
        fs::write(file(name, ".coverage"), coverage)?;
        let mut description = self.description.clone();
        description.set("rows", self.rows);
        description.set("columns", self.columns);
        description.set("samples", "complex, little-endian f32 pairs, row by row");
        fs::write(file(name, ".txt"), description.to_text())
    }

    /// Reads what [`Self::write`] wrote.
    pub fn read(name: &Path) -> io::Result<Self> {
        let description = Description::from_text(&fs::read_to_string(file(name, ".txt"))?);
        let (rows, columns) = (description.parse("rows")?, description.parse("columns")?);
        let bytes = fs::read(file(name, ".c64"))?;
        let coverage = fs::read(file(name, ".coverage"))?;
        let n = usize::checked_mul(rows, columns);
        if n != Some(coverage.len()) || n.and_then(|n| n.checked_mul(8)) != Some(bytes.len()) {
            return Err(invalid(format!("{} has the wrong size", name.display())));
        }
        let value = |b: &[u8; 4]| f32::from_le_bytes(*b);
        let (words, _) = bytes.as_chunks::<4>();
        let image = words.as_chunks::<2>().0.iter();
        Ok(Self {
            rows,
            columns,
            image: image
                .map(|[a, b]| Complex32::new(value(a), value(b)))
                .collect(),
            coverage: coverage.iter().map(|&c| f32::from(c) / 100.0).collect(),
            description,
        })
    }

    /// Writes a picture `NAME.png`; see [`quicklook`].
    pub fn write_quicklook(
        &self,
        name: &Path,
        looks: (usize, usize),
        flip: (bool, bool),
    ) -> io::Result<()> {
        quicklook(&file(name, ".png"), &self.image, self.columns, looks, flip)
    }
}

/// Writes a grey-scale PNG of the amplitude.
///
/// Each of its pixels is the mean power of `looks` rows and columns. The scale is
/// logarithmic, from the 1st to the 99.7th percentile; pixels without data are black.
/// `flip` reverses the order of the rows and of the columns.
///
/// # Panics
/// If the image is not a whole number of rows of `columns` pixels, or `looks` is zero.
pub fn quicklook(
    path: &Path,
    image: &[Complex32],
    columns: usize,
    looks: (usize, usize),
    flip: (bool, bool),
) -> io::Result<()> {
    assert!(columns > 0 && image.len().is_multiple_of(columns) && looks.0 * looks.1 > 0);
    let (height, width) = (image.len() / columns / looks.0, columns / looks.1);
    if height == 0 || width == 0 {
        return Err(invalid("too few pixels for a quicklook".into()));
    }
    let level: Vec<f32> = (0..height * width)
        .into_par_iter()
        .map(|i| {
            let (mut row, mut column) = (i / width, i % width);
            if flip.0 {
                row = height - 1 - row;
            }
            if flip.1 {
                column = width - 1 - column;
            }
            let rows = (row * looks.0..).take(looks.0);
            let power: f32 = rows
                .flat_map(|r| &image[r * columns + column * looks.1..][..looks.1])
                .map(|v| v.norm_sqr())
                .sum();
            10.0 * (power / (looks.0 * looks.1) as f32).log10()
        })
        .collect();
    let mut sorted: Vec<f32> = level.iter().copied().filter(|v| v.is_finite()).collect();
    sorted.sort_unstable_by(f32::total_cmp);
    let percentile = |p: f64| {
        let last = sorted.len().saturating_sub(1);
        sorted.get((p * last as f64) as usize).copied()
    };
    let (low, high) = (
        percentile(0.01).unwrap_or(0.0),
        percentile(0.997).unwrap_or(1.0),
    );
    let scale = 254.0 / (high - low).max(1e-3);
    let grey = |v: &f32| {
        if v.is_finite() {
            1 + ((v - low) * scale).clamp(0.0, 254.0) as u8
        } else {
            0
        }
    };
    let bytes: Vec<u8> = level.iter().map(grey).collect();
    let out = BufWriter::new(fs::File::create(path)?);
    let mut encoder = png::Encoder::new(out, width as u32, height as u32);
    encoder.set_color(png::ColorType::Grayscale);
    encoder.set_depth(png::BitDepth::Eight);
    let mut writer = encoder.write_header()?;
    writer.write_image_data(&bytes)?;
    writer.finish()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn products_survive_the_disk() {
        let mut description = Description::default();
        description.set("grid", "nonsense");
        description.set("grid", "radar");
        description.set("wavelength", 0.24);
        let product = Product {
            rows: 3,
            columns: 4,
            image: (0..12)
                .map(|i| Complex32::new(i as f32, -0.5 * i as f32))
                .collect(),
            coverage: (0..12).map(|i| i as f32 / 100.0).collect(),
            description,
        };
        let name = std::env::temp_dir().join(format!("nisar-bp-{}-v1.2", std::process::id()));
        product.write(&name).unwrap();
        product
            .write_quicklook(&name, (1, 2), (true, false))
            .unwrap();
        let back = Product::read(&name).unwrap();
        assert_eq!((back.rows, back.columns), (3, 4));
        assert_eq!(back.image, product.image);
        assert_eq!(back.coverage, product.coverage);
        assert_eq!(back.description.get("grid"), Some("radar"));
        assert_eq!(back.description.parse::<f64>("wavelength").unwrap(), 0.24);
        assert!(back.description.parse::<f64>("grid").is_err());

        let picture = fs::File::open(file(&name, ".png")).unwrap();
        let mut reader = png::Decoder::new(io::BufReader::new(picture))
            .read_info()
            .unwrap();
        let mut bytes = vec![0; 6];
        let info = reader.next_frame(&mut bytes).unwrap();
        assert_eq!((info.width, info.height), (2, 3));
        // The last rows come first, and are the brightest.
        assert!(bytes[1] == 255 && bytes[0] > bytes[2] && bytes[4] < bytes[3]);
        for extension in [".c64", ".coverage", ".txt", ".png"] {
            fs::remove_file(file(&name, extension)).unwrap();
        }
    }
}
