//! Maps of real values on disk: raw `f32` files, and pictures with a colour bar.
//!
//! In raw files (little-endian `f32`, row by row) pixels without a value are NaN; in
//! pictures they are dark grey. Three scales, one for each kind of quantity: grey for what
//! goes from nothing to much, blue over light grey to red for what has a sign, and a circle
//! of hues of equal lightness for phases.

use std::{
    f64::consts::PI,
    fs,
    io::{self, BufWriter, Write},
    path::Path,
};

type Rgb = [u8; 3];

/// Pixels without a value.
const NOTHING: Rgb = [52, 52, 50];
const INK: Rgb = [11, 11, 11];
const PAPER: Rgb = [252, 252, 251];

/// Colours for values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Scale {
    /// From black at the first to white at the second value.
    Grey(f32, f32),
    /// Blue at minus this value, light grey at 0, red at plus this value.
    Signed(f32),
    /// Phase, rad; the hue goes once round from -π to π.
    Phase,
}

impl Scale {
    /// Signed, up to the 98th percentile of the magnitudes, rounded up to one digit.
    pub fn signed(values: &[f32]) -> Self {
        let mut sizes: Vec<f32> = values.iter().map(|v| v.abs()).collect();
        sizes.retain(|v| v.is_finite());
        sizes.sort_unstable_by(f32::total_cmp);
        let last = sizes.len().saturating_sub(1);
        let top = sizes.get(last * 98 / 100).copied().unwrap_or(0.0);
        if top <= 0.0 {
            return Self::Signed(1.0);
        }
        let digit = 10f32.powf(top.log10().floor());
        Self::Signed((top / digit).ceil() * digit)
    }

    fn limits(self) -> (f32, f32) {
        match self {
            Self::Grey(low, high) => (low, high),
            Self::Signed(top) => (-top, top),
            Self::Phase => (-PI as f32, PI as f32),
        }
    }

    /// `brightness` from 0 to 1 darkens phases, and is ignored otherwise.
    fn colour(self, value: f32, brightness: f32) -> Rgb {
        if !value.is_finite() {
            return NOTHING;
        }
        let (low, high) = self.limits();
        let part = ((value - low) / (high - low)).clamp(0.0, 1.0);
        let mix = |a: Rgb, b: Rgb, t: f32| {
            let one = |i: usize| (f32::from(a[i]) + t * (f32::from(b[i]) - f32::from(a[i]))) as u8;
            [one(0), one(1), one(2)]
        };
        const MIDDLE: Rgb = [240, 239, 236];
        match self {
            Self::Grey(..) => mix([0; 3], [255; 3], part),
            Self::Signed(_) if part < 0.5 => mix([20, 72, 150], MIDDLE, 2.0 * part),
            Self::Signed(_) => mix(MIDDLE, [170, 30, 34], 2.0 * part - 1.0),
            Self::Phase => hue(value.into(), brightness.clamp(0.0, 1.0).into()),
        }
    }
}

/// A colour of the OKLab space with equal lightness for all phases, times `brightness`.
fn hue(phase: f64, brightness: f64) -> Rgb {
    let (lightness, chroma) = (0.74 * brightness, 0.13 * brightness);
    let (b, a) = (phase.sin() * chroma, phase.cos() * chroma);
    let l = (lightness + 0.396_337_777_4 * a + 0.215_803_757_3 * b).powi(3);
    let m = (lightness - 0.105_561_345_8 * a - 0.063_854_172_8 * b).powi(3);
    let s = (lightness - 0.089_484_177_5 * a - 1.291_485_548 * b).powi(3);
    let linear = [
        4.076_741_662_1 * l - 3.307_711_591_3 * m + 0.230_969_929_2 * s,
        -1.268_438_004_6 * l + 2.609_757_401_1 * m - 0.341_319_396_5 * s,
        -0.004_196_086_3 * l - 0.703_418_614_7 * m + 1.707_614_700_9 * s,
    ];
    linear.map(|v| {
        let v = v.clamp(0.0, 1.0);
        let v = if v <= 0.003_130_8 {
            12.92 * v
        } else {
            1.055 * v.powf(1.0 / 2.4) - 0.055
        };
        (255.0 * v).round() as u8
    })
}

/// Rows of 3 bits, from the top.
fn glyph(letter: char) -> [u8; 5] {
    match letter {
        '0' => [7, 5, 5, 5, 7],
        '1' => [2, 6, 2, 2, 7],
        '2' => [7, 1, 7, 4, 7],
        '3' => [7, 1, 7, 1, 7],
        '4' => [5, 5, 7, 1, 1],
        '5' => [7, 4, 7, 1, 7],
        '6' => [7, 4, 7, 5, 7],
        '7' => [7, 1, 1, 1, 1],
        '8' => [7, 5, 7, 5, 7],
        '9' => [7, 5, 7, 1, 7],
        '-' => [0, 0, 7, 0, 0],
        '+' => [0, 2, 7, 2, 0],
        '.' => [0, 0, 0, 0, 2],
        '/' => [1, 1, 2, 4, 4],
        'a' => [0, 7, 1, 7, 7],
        'd' => [1, 1, 7, 5, 7],
        'm' => [0, 7, 7, 5, 5],
        'r' => [0, 7, 4, 4, 4],
        'y' => [0, 5, 7, 1, 6],
        _ => [0; 5],
    }
}

struct Picture {
    width: usize,
    pixels: Vec<Rgb>,
}

impl Picture {
    fn text(&mut self, text: &str, (top, left): (usize, usize), size: usize) {
        for (i, letter) in text.chars().enumerate() {
            for (row, bits) in glyph(letter).into_iter().enumerate() {
                for column in (0..3).filter(|c| bits >> (2 - c) & 1 == 1) {
                    for k in 0..size * size {
                        let y = top + row * size + k / size;
                        let x = left + (4 * i + column) * size + k % size;
                        if x < self.width
                            && let Some(p) = self.pixels.get_mut(y * self.width + x)
                        {
                            *p = INK;
                        }
                    }
                }
            }
        }
    }
}

/// Writes a map as PNG with a colour bar below, labelled with its limits and `unit`.
///
/// `brightness`, if not empty, is that of each pixel from 0 to 1, for phases.
///
/// # Panics
/// If the sizes do not fit together.
pub fn write_map(
    path: &Path,
    values: &[f32],
    columns: usize,
    scale: Scale,
    unit: &str,
    brightness: &[f32],
) -> io::Result<()> {
    assert!(columns > 0 && values.len().is_multiple_of(columns) && !values.is_empty());
    assert!(brightness.is_empty() || brightness.len() == values.len());
    let rows = values.len() / columns;
    // Small maps are drawn larger.
    let zoom = (600 / rows.max(columns)).clamp(1, 8);
    let width = (columns * zoom).max(160);
    let mut picture = Picture {
        width,
        pixels: Vec::with_capacity(width * (rows * zoom + 40)),
    };
    for y in 0..rows * zoom {
        for x in 0..width {
            let i = y / zoom * columns + x / zoom;
            picture.pixels.push(if x < columns * zoom {
                let light = brightness.get(i).copied().unwrap_or(1.0);
                scale.colour(values[i], light)
            } else {
                PAPER
            });
        }
    }
    let size = (width / 300).clamp(2, 6);
    let bar = 5 * size;
    let (low, high) = scale.limits();
    for y in 0..bar + 9 * size {
        for x in 0..width {
            let value = low + (high - low) * x as f32 / (width - 1) as f32;
            picture.pixels.push(if (size..size + bar).contains(&y) {
                scale.colour(value, 1.0)
            } else {
                PAPER
            });
        }
    }
    let number = |v: f32| match v.abs() {
        a if a >= 10.0 || a.fract() == 0.0 => format!("{v:.0}"),
        a if a >= 0.1 => format!("{v:.1}"),
        _ => format!("{v:.3}"),
    };
    let top = rows * zoom + bar + 3 * size;
    let last = format!("{} {unit}", number(high));
    picture.text(&number(low), (top, size), size);
    let left = width.saturating_sub((4 * last.chars().count() + 1) * size);
    picture.text(&last, (top, left), size);

    let height = picture.pixels.len() / width;
    let out = BufWriter::new(fs::File::create(path)?);
    let mut encoder = png::Encoder::new(out, width as u32, height as u32);
    encoder.set_color(png::ColorType::Rgb);
    encoder.set_depth(png::BitDepth::Eight);
    let mut writer = encoder.write_header()?;
    writer.write_image_data(picture.pixels.as_flattened())?;
    writer.finish()?;
    Ok(())
}

/// Brightness for a phase over the amplitude, by the logarithm of the `power`.
pub fn brightness(power: &[f32]) -> Vec<f32> {
    let level: Vec<f32> = power.iter().map(|p| p.log10()).collect();
    let mut sorted: Vec<f32> = level.iter().copied().filter(|v| v.is_finite()).collect();
    sorted.sort_unstable_by(f32::total_cmp);
    let at = |percent: usize| {
        let last = sorted.len().saturating_sub(1);
        sorted.get(last * percent / 100).copied().unwrap_or(0.0)
    };
    let (low, high) = (at(2), at(98));
    let part = |v: &f32| ((v - low) / (high - low).max(1e-6)).clamp(0.0, 1.0);
    level.iter().map(|v| 0.35 + 0.65 * part(v)).collect()
}

/// Writes little-endian `f32`.
pub fn write_f32(path: &Path, values: &[f32]) -> io::Result<()> {
    let mut out = BufWriter::new(fs::File::create(path)?);
    for v in values {
        out.write_all(&v.to_le_bytes())?;
    }
    out.flush()
}

/// Reads what [`write_f32`] wrote.
pub fn read_f32(path: &Path) -> io::Result<Vec<f32>> {
    let bytes = fs::read(path)?;
    let (words, rest) = bytes.as_chunks::<4>();
    if !rest.is_empty() {
        let reason = format!("{} has the wrong size", path.display());
        return Err(io::Error::new(io::ErrorKind::InvalidData, reason));
    }
    Ok(words.iter().map(|&b| f32::from_le_bytes(b)).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scales_have_the_right_ends() {
        let signed = Scale::signed(&[-3.0, 0.1, f32::NAN, 41.0, 37.0]);
        assert!(matches!(signed, Scale::Signed(v) if (30.0..=50.0).contains(&v)));
        let [r, _, b] = signed.colour(-1e9, 1.0);
        assert!(b > r);
        let [r, _, b] = signed.colour(1e9, 1.0);
        assert!(r > b);
        assert_eq!(signed.colour(f32::NAN, 1.0), NOTHING);
        // No seam where the phase wraps.
        let ends = [-PI, PI].map(|p| hue(p, 1.0));
        assert_eq!(ends[0], ends[1]);
        assert_ne!(hue(0.0, 1.0), ends[0]);
    }

    #[test]
    fn values_survive_the_disk() {
        let name = std::env::temp_dir().join(format!("nisar-bp-{}-map", std::process::id()));
        let values = [1.5, f32::NAN, -2.0, 1e-9, 0.0, 7.0];
        write_f32(&name, &values).unwrap();
        let read = read_f32(&name).unwrap();
        assert!(read[1].is_nan() && read[0] == 1.5 && read[5] == 7.0);
        write_map(&name, &values, 3, Scale::Signed(2.0), "mm/yr", &[]).unwrap();
        assert!(fs::read(&name).unwrap().starts_with(b"\x89PNG"));
        fs::remove_file(&name).unwrap();
    }
}
