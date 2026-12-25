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
//!
//! [`Product`] holds a whole image in memory. [`ProductWriter`] writes one block by
//! block. Until it is finished there is no `NAME.txt`, without which nothing reads the
//! image, but a file `NAME.progress` with the description and the blocks done, from which
//! the work can be resumed.

use std::{
    collections::BTreeMap,
    fmt::Display,
    fs,
    io::{self, BufWriter, Read, Seek, SeekFrom, Write},
    ops::Range,
    path::{Path, PathBuf},
    time::{Duration, Instant},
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

    /// Reads a file of such lines.
    pub fn read(path: &Path) -> io::Result<Self> {
        let named = |e: io::Error| io::Error::new(e.kind(), format!("{}: {e}", path.display()));
        Ok(Self::from_text(&fs::read_to_string(path).map_err(named)?))
    }

    /// Writes such a file.
    pub fn write(&self, path: &Path) -> io::Result<()> {
        fs::write(path, self.to_text())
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
pub fn file(name: &Path, extension: &str) -> PathBuf {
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
        let coverage: Vec<u8> = self.coverage.iter().map(percent).collect();
        fs::write(file(name, ".coverage"), coverage)?;
        write_description(name, &self.description, self.rows, self.columns)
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

fn percent(coverage: &f32) -> u8 {
    (100.0 * coverage).round() as u8
}

fn write_description(
    name: &Path,
    description: &Description,
    rows: usize,
    columns: usize,
) -> io::Result<()> {
    let mut description = description.clone();
    description.set("rows", rows);
    description.set("columns", columns);
    description.set("samples", "complex, little-endian f32 pairs, row by row");
    fs::write(file(name, ".txt"), description.to_text())
}

/// Writes an image block by block, in any order.
pub struct ProductWriter {
    name: PathBuf,
    rows: usize,
    columns: usize,
    image: fs::File,
    coverage: fs::File,
    progress: fs::File,
    done: BTreeMap<usize, String>,
    /// Written, but perhaps not on the disk yet.
    pending: Vec<usize>,
    synced: Instant,
}

/// Longest time between two entries in the progress file, and so the work lost at most.
const SYNC_INTERVAL: Duration = Duration::from_secs(20);

impl ProductWriter {
    /// Starts an image, or goes on with one if `resume` is set and there is one.
    ///
    /// `task` describes all that determines the image, its division into blocks
    /// included; an unfinished image of another task is an error. So is any unfinished
    /// image if `resume` is not set.
    pub fn new(
        name: &Path,
        (rows, columns): (usize, usize),
        task: &Description,
        resume: bool,
    ) -> io::Result<Self> {
        let path = file(name, ".progress");
        let mut header = task.clone();
        header.set("rows", rows);
        header.set("columns", columns);
        let header = header.to_text() + "\n";
        let old = match fs::read_to_string(&path) {
            Ok(text) => Some(text),
            Err(e) if e.kind() == io::ErrorKind::NotFound => None,
            Err(e) => return Err(e),
        };
        let mut done = BTreeMap::new();
        if let Some(text) = &old {
            if !resume {
                return Err(invalid(format!(
                    "{} belongs to an unfinished image; resume it or delete the file",
                    path.display()
                )));
            }
            let Some(entries) = text.strip_prefix(&header) else {
                return Err(invalid(format!(
                    "{} belongs to an image with other parameters",
                    path.display()
                )));
            };
            // The last line may be incomplete.
            for line in entries.split_inclusive('\n').filter(|l| l.ends_with('\n')) {
                let (index, note) = line.trim_end().split_once(' ').unwrap_or((line.trim(), ""));
                let index = index
                    .parse()
                    .map_err(|_| invalid(format!("{} is damaged: {line:?}", path.display())))?;
                done.insert(index, note.to_string());
            }
        } else {
            match fs::remove_file(file(name, ".txt")) {
                Err(e) if e.kind() != io::ErrorKind::NotFound => return Err(e),
                _ => {}
            }
        }
        let resumed = old.is_some();
        let open = |extension: &str, bytes: usize| {
            let mut options = fs::OpenOptions::new();
            options
                .read(true)
                .write(true)
                .create(true)
                .truncate(!resumed);
            let opened = options.open(file(name, extension))?;
            // Zero where nothing is written.
            opened.set_len(bytes as u64)?;
            Ok::<_, io::Error>(opened)
        };
        let n = rows * columns;
        let (image, coverage) = (open(".c64", 8 * n)?, open(".coverage", n)?);
        // Written anew, without an incomplete last line.
        let entries = done.iter().map(|(i, note)| format!("{i} {note}\n"));
        let mut progress = fs::File::create(&path)?;
        progress.write_all((header + &entries.collect::<String>()).as_bytes())?;
        Ok(Self {
            name: name.into(),
            rows,
            columns,
            image,
            coverage,
            progress,
            done,
            pending: Vec::new(),
            synced: Instant::now(),
        })
    }

    /// The blocks written, with their notes.
    pub fn done(&self) -> &BTreeMap<usize, String> {
        &self.done
    }

    /// Writes block number `index`, with a one-line note to be found in [`Self::done`].
    ///
    /// # Panics
    /// If the block is not within the image, or the sizes do not fit together.
    pub fn write(
        &mut self,
        index: usize,
        (rows, columns): (Range<usize>, Range<usize>),
        image: &[Complex32],
        coverage: &[f32],
        note: String,
    ) -> io::Result<()> {
        let width = columns.len();
        assert!(rows.end <= self.rows && columns.end <= self.columns);
        assert!(image.len() == rows.len() * width && coverage.len() == image.len());
        let mut bytes = Vec::with_capacity(8 * width);
        for ((row, image), coverage) in rows.zip(image.chunks(width)).zip(coverage.chunks(width)) {
            let at = row * self.columns + columns.start;
            bytes.clear();
            for v in image {
                bytes.extend(v.re.to_le_bytes());
                bytes.extend(v.im.to_le_bytes());
            }
            self.image.seek(SeekFrom::Start(8 * at as u64))?;
            self.image.write_all(&bytes)?;
            bytes.clear();
            bytes.extend(coverage.iter().map(percent));
            self.coverage.seek(SeekFrom::Start(at as u64))?;
            self.coverage.write_all(&bytes)?;
        }
        self.done.insert(index, note.replace('\n', " "));
        self.pending.push(index);
        if self.synced.elapsed() > SYNC_INTERVAL {
            self.sync()?;
        }
        Ok(())
    }

    /// Makes sure that everything is on the disk before saying so.
    fn sync(&mut self) -> io::Result<()> {
        self.image.sync_data()?;
        self.coverage.sync_data()?;
        for index in self.pending.drain(..) {
            writeln!(self.progress, "{index} {}", self.done[&index])?;
        }
        self.progress.sync_data()?;
        self.synced = Instant::now();
        Ok(())
    }

    /// Writes the picture and the description, which completes the image.
    pub fn finish(
        mut self,
        description: &Description,
        looks: (usize, usize),
        flip: (bool, bool),
    ) -> io::Result<()> {
        self.sync()?;
        let picture = file(&self.name, ".png");
        self.image.seek(SeekFrom::Start(0))?;
        let mut rows = BufReaderOfRows {
            file: &mut self.image,
            bytes: vec![0; 8 * self.columns * looks.0],
        };
        let height = self.rows / looks.0;
        let mut power = Vec::with_capacity(height * (self.columns / looks.1));
        for _ in 0..height {
            power.extend(mean_power(&rows.next()?, self.columns, looks.1));
        }
        write_picture(&picture, &power, self.columns / looks.1, flip)?;
        write_description(&self.name, description, self.rows, self.columns)?;
        fs::remove_file(file(&self.name, ".progress"))
    }
}

struct BufReaderOfRows<'a> {
    file: &'a mut fs::File,
    bytes: Vec<u8>,
}

impl BufReaderOfRows<'_> {
    /// As many rows as fit into `bytes`.
    fn next(&mut self) -> io::Result<Vec<Complex32>> {
        self.file.read_exact(&mut self.bytes)?;
        let value = |b: &[u8; 4]| f32::from_le_bytes(*b);
        let words = self.bytes.as_chunks::<4>().0.as_chunks::<2>().0.iter();
        Ok(words
            .map(|[a, b]| Complex32::new(value(a), value(b)))
            .collect())
    }
}

/// Mean over all rows of `image` and every `looks` columns.
fn mean_power(image: &[Complex32], columns: usize, looks: usize) -> Vec<f32> {
    let rows = image.len() / columns;
    (0..columns / looks)
        .into_par_iter()
        .map(|column| {
            let power: f32 = (0..rows)
                .flat_map(|r| &image[r * columns + column * looks..][..looks])
                .map(|v| v.norm_sqr())
                .sum();
            power / (rows * looks) as f32
        })
        .collect()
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
    let rows = image.chunks_exact(columns * looks.0);
    let power: Vec<f32> = rows
        .flat_map(|rows| mean_power(rows, columns, looks.1))
        .collect();
    write_picture(path, &power, columns / looks.1, flip)
}

/// Writes the mean power of the pixels of a picture as [`quicklook`] says.
fn write_picture(path: &Path, power: &[f32], width: usize, flip: (bool, bool)) -> io::Result<()> {
    if power.is_empty() || width == 0 {
        return Err(invalid("too few pixels for a quicklook".into()));
    }
    let height = power.len() / width;
    let level: Vec<f32> = (0..height * width)
        .map(|i| {
            let (mut row, mut column) = (i / width, i % width);
            if flip.0 {
                row = height - 1 - row;
            }
            if flip.1 {
                column = width - 1 - column;
            }
            10.0 * power[row * width + column].log10()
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
    fn unfinished_images_can_be_resumed() {
        let name = std::env::temp_dir().join(format!("nisar-bp-{}-resumed", std::process::id()));
        let task = |value| {
            let mut task = Description::default();
            task.set("input", value);
            task
        };
        let (rows, columns) = (5, 7);
        let value = |r: usize, c: usize| Complex32::new(r as f32 + 1.0, c as f32);
        let write = |writer: &mut ProductWriter, index: usize, r: Range<usize>, c: Range<usize>| {
            let cells = r.clone().flat_map(|r| c.clone().map(move |c| (r, c)));
            let image: Vec<_> = cells.map(|(r, c)| value(r, c)).collect();
            let coverage = vec![0.5; image.len()];
            let note = format!("block {index}");
            writer
                .write(index, (r, c), &image, &coverage, note)
                .unwrap();
        };
        let start =
            |value, resume| ProductWriter::new(&name, (rows, columns), &task(value), resume);
        let mut writer = start("a", false).unwrap();
        write(&mut writer, 3, 3..5, 4..7);
        write(&mut writer, 0, 0..3, 0..4);
        writer.sync().unwrap();
        // Not synchronised, so it counts as lost, like a line cut short.
        write(&mut writer, 1, 0..3, 4..7);
        write!(writer.progress, "17").unwrap();
        drop(writer);
        assert!(Product::read(&name).is_err());
        assert!(start("a", false).is_err());
        assert!(start("b", true).is_err());
        let mut writer = start("a", true).unwrap();
        let done: Vec<_> = writer
            .done()
            .iter()
            .map(|(i, n)| (*i, n.as_str()))
            .collect();
        assert_eq!(done, [(0, "block 0"), (3, "block 3")]);
        write(&mut writer, 2, 3..5, 0..4);
        write(&mut writer, 1, 0..3, 4..7);
        writer.finish(&task("a"), (2, 2), (false, true)).unwrap();
        let product = Product::read(&name).unwrap();
        assert_eq!((product.rows, product.columns), (rows, columns));
        for (i, v) in product.image.iter().enumerate() {
            assert_eq!(*v, value(i / columns, i % columns));
        }
        assert!(product.coverage.iter().all(|&c| c == 0.5));
        // The same picture as from memory.
        let picture = fs::read(file(&name, ".png")).unwrap();
        product
            .write_quicklook(&name, (2, 2), (false, true))
            .unwrap();
        assert_eq!(picture, fs::read(file(&name, ".png")).unwrap());
        assert!(!file(&name, ".progress").exists());
        for extension in [".c64", ".coverage", ".txt", ".png"] {
            fs::remove_file(file(&name, extension)).unwrap();
        }
    }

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
