//! Back-projector on the GPU, in `f32`, using Vulkan compute.
//!
//! It computes the same sum as [`crate::bp_cpu::backproject`], or with options as
//! [`crate::bp_cpu::backproject_with`], with the same rule for leaving out pulses. A pulse whose kernel ends within about 1e-4 samples of
//! the end of the recorded swath may be treated differently, due to rounding.
//!
//! # Precision
//!
//! Slant ranges are near 10⁶ m, where `f32` resolves 6 cm, but the phase `4π R / λ`
//! needs fractions of a millimetre. So the device never sees a range:
//!
//! - Pixels are sorted into tiles ([`crate::tiling`]). For each tile centre `c` and
//!   antenna position `p` the CPU computes in `f64` the range `R0 = |c - p|` and
//!   uploads, as `f32`, the unit vector `u = (c - p) / R0`, `1 / R0`, the phase
//!   `2 R0 / λ` in cycles modulo 1, and the range sample index split into an integer
//!   and a fraction.
//! - The shader gets the pixel as `δ = pixel - c` and computes `ΔR = R - R0` as
//!   `x / (1 + sqrt(1 + x / R0))` with `x = 2 u·δ + |δ|² / R0`. This is exact
//!   geometry, not an expansion, and it contains no difference of large numbers.
//!
//! ## Error bound
//!
//! With `ε = 2⁻²³`, and Vulkan's guarantees (`+`, `-`, `*` within 1 ε even if
//! truncating, division 2.5 ε, `sqrt` 4.5 ε as it may be computed from
//! `inversesqrt`), the error of `ΔR` relative to `|δ|` is at most
//!
//! | step | ε |
//! |---|---|
//! | rounding of `u` and `δ` | 0.5 + 0.5 |
//! | `u·δ`: product, two additions | 3 |
//! | adding the small `\|δ\|² / R0` | 1 |
//! | `1 + sqrt(1 + x / R0)`: sum halves the errors of `sqrt` and its argument | 3.75 |
//! | division | 2.5 |
//! | conversion to cycles: product, rounding of `2 / λ` | 1.5 |
//!
//! or 12.75, rounded up to [`RANGE_ERROR_ULPS`] = 13 for the second-order terms. The
//! phase error of one pulse is therefore below
//!
//! `4π / λ · 13 ε · |δ| + 2⁻¹¹`,
//!
//! the last term being Vulkan's guarantee for `sin` and `cos` on [-π, π]. At
//! λ = 0.238 m this is 8.2e-5 rad per metre of `|δ|`: 0.05 rad would allow a tile
//! radius of 600 m. The tile size is instead derived from
//! [`VulkanConfig::phase_tolerance`], 0.01 rad by default, for a radius of 116 m
//! (cubes of 134 m). The error of the sum over the pulses cannot exceed the largest
//! single one for a coherent target, and in practice is far smaller since rounding
//! errors average out.
//!
//! ## Motion during the round trip
//!
//! With [`crate::geometry::Timing::LightTime`] the range is the bistatic one of
//! [`crate::aperture`]. The shader stays the same; only what it is given changes. `R0`
//! is the exact bistatic range of the tile centre, solved for in `f64`, and `u` its
//! gradient. With `u₁`, `u₂` the unit vectors from the antenna at transmission and
//! reception, `v` its velocity, and `c dτ = u₁·δ + u₂·(δ - v dτ)`,
//!
//! `u = (u₁ + u₂) / 2 / (1 + u₂·v / c)`.
//!
//! So `ΔR` is exact to first order in `δ`. The second-order term, `|δ|² / 2R0` = 7 mm
//! at 116 m, is that of the range from a single point. Its relative error is that of
//! the gradient's length and of the direction of the lines of sight, some `v / c` =
//! 2.5e-5 each. This gives below 5e-7 m or 3e-5 rad, against the 0.01 rad of the
//! tolerance. The length of `u` differs from 1 by no more than that either, so the
//! rounding errors are those of the table. The unit tests of [`crate::aperture`] measure
//! 1e-5 rad.
//!
//! ## Beam
//!
//! The position `q` of a pixel in the beam ([`crate::aperture`]) is linearised around
//! the tile centre: `q = q0 + g·δ`, with `q0` and `g` from the CPU in `f64`. The error
//! is `1.5 (|δ| / R)² / width`: 1e-6 of the beam for tiles of 116 m and a width of
//! 0.02. Rounding adds 2 ε. In units of pulses this is multiplied by their number in the
//! beam, some 5000: 0.006 pulses. As a pulse enters the beam gradually over one pulse
//! interval, this changes the weight of the two pulses at the ends by as much, and
//! the sum by 2e-6. Weights inside the beam are off by up to `3 · 1e-6` and, by
//! Vulkan's guarantee for `cos`, `2⁻¹¹ (1 - alpha)`; this is 2.2e-4 for Hamming, in
//! relative magnitude, and part of it cancels in the normalisation.
//!
//! ## Summation
//!
//! The shader adds up the pulses of a dispatch in a local variable and adds that to
//! the pixel's sum in a buffer. After each batch of at most
//! [`VulkanConfig::max_pulses_per_batch`] pulses the CPU adds this to an `f64` total.
//! Each term thus takes part in at most `pulses per batch + dispatches per batch`
//! additions in `f32`. For the default 1024 this bounds the relative error (of the
//! sum of magnitudes) by 2.4e-4, against an expected value near `sqrt(1024) ε`,
//! 4e-6. Compensated summation would do better but breaks under the fast-math
//! optimisations of Metal compilers, and there is no need.
//!
//! # Interpolation kernel
//!
//! The weights come from a table in a storage buffer, made from the
//! [`SincInterpolator`] of the call, so the kernel is that of the CPU with any
//! length and shape. Evaluating a Kaiser-windowed sinc takes a Bessel function per
//! tap; a table takes one 8-byte load. Filtering by texture hardware is no
//! alternative since it blends with 8 bits only. [`KERNEL_ROWS`] rows per sample
//! interval, blended linearly, are accurate to 2e-6.
//!
//! # Skipping pulses
//!
//! With a beam, the CPU finds for each tile the range of pulses that can have any
//! weight in it. For each batch of pulses only the tiles that need one of them are
//! uploaded and processed, only the geometry of the pulses they need is computed,
//! and the shader loops over these alone.
//!
//! # Bounded work
//!
//! Pulses are processed in batches and pixels in chunks so that no buffer exceeds
//! the limits, and each combination in one or more dispatches. Each dispatch is
//! submitted on its own, sized by the speed of those before it to take about
//! [`VulkanConfig::dispatch_time`]. Windows resets a GPU that is busy for 2 s.

use std::{
    cell::{Cell, RefCell},
    collections::HashMap,
    f64::consts::PI,
    mem::MaybeUninit,
    ops::Range,
    sync::Arc,
    time::{Duration, Instant},
};

use ash::vk;
use num_complex::{Complex32, Complex64};
use rayon::prelude::*;

use crate::{
    aperture::{BackprojectionConfig, Normalisation, Track},
    data::{RangeAxis, RangeCompressedData},
    geometry::{Trajectory, Vec3},
    interp::SincInterpolator,
    sim::RangeWindow,
    tiling::{Tile, Tiling},
    vulkan::{
        Commands, Context, Device, DeviceInfo, DeviceSelector, Result, SharedBuffer, Transfer,
        VulkanError,
    },
};

/// Kernel table rows per sample interval.
pub const KERNEL_ROWS: usize = 512;

/// Bound on the error of the range difference in cycles, in units of 2⁻²³ `|δ|`.
pub const RANGE_ERROR_ULPS: f64 = 13.0;

/// Vulkan's bound on the absolute error of `sin` and `cos`.
const SIN_COS_ERROR: f64 = 1.0 / 2048.0;

/// Work of the first dispatch, before the device's speed is known, in kernel taps.
const FIRST_DISPATCH_TAPS: u64 = 1 << 26;

/// Dispatches cover this many pulses if possible, rather than more pixels.
const MIN_DISPATCH_PULSES: usize = 64;

const N_BUFFERS: usize = 7;

/// Floating-point type of the shader's geometry, phase and sums.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Precision {
    #[default]
    F32,
    /// For checking the `f32` shader. Needs a device with `shaderFloat64`.
    F64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct VulkanConfig {
    pub device: DeviceSelector,
    pub precision: Precision,
    /// Bound on the phase error due to geometry of any pulse at any pixel, rad. It
    /// determines the size of the tiles. Must exceed 2⁻¹¹.
    pub phase_tolerance: f64,
    /// Duration to aim for with each dispatch.
    pub dispatch_time: Duration,
    /// Upper limit to the work of one dispatch, in pixels times pulses.
    pub max_dispatch_work: u64,
    /// Upper limit to the pulses summed in `f32` before going to `f64`.
    pub max_pulses_per_batch: usize,
    /// Upper limit to the size of each buffer, besides those of the device.
    pub max_buffer_bytes: u64,
    /// Upper limit to the work groups per dispatch, besides that of the device.
    pub max_workgroups: u32,
    /// Use staging buffers even on unified memory. For testing.
    pub force_staging: bool,
}

impl Default for VulkanConfig {
    fn default() -> Self {
        Self {
            device: DeviceSelector::default(),
            precision: Precision::default(),
            phase_tolerance: 0.01,
            dispatch_time: Duration::from_millis(100),
            max_dispatch_work: 1 << 30,
            max_pulses_per_batch: 1024,
            max_buffer_bytes: 256 << 20,
            max_workgroups: u32::MAX,
            force_staging: false,
        }
    }
}

/// How a back-projection was divided up.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Stats {
    pub tiles: usize,
    /// Those that any tile needs.
    pub pulse_batches: usize,
    /// Most in any batch of pulses.
    pub pixel_chunks: usize,
    pub dispatches: usize,
    pub longest_dispatch: Duration,
    /// Total duration of all dispatches.
    pub dispatch_time: Duration,
    /// Pixels times pulses, without the pulses skipped for whole tiles.
    pub pixel_pulses: u64,
}

/// Back-projector on one Vulkan device. Creating it is slow; reuse it.
pub struct VulkanBackprojector {
    config: VulkanConfig,
    limits: Limits,
    /// Measured speed, in kernel taps per second.
    speed: Cell<Option<f64>>,
    commands: Commands,
    layout: Layout,
    /// By kernel length and whether there is a beam.
    pipelines: RefCell<HashMap<(usize, bool), Pipeline>>,
    device: Arc<Device>,
}

/// Limits in effect, from device and configuration.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Limits {
    buffer_bytes: u64,
    workgroups: u32,
    workgroup_size: u32,
}

impl VulkanBackprojector {
    pub fn new(config: VulkanConfig) -> Result<Self> {
        let invalid = |why: &str| Err(VulkanError::InvalidInput(why.into()));
        // The negated comparison also catches NaN.
        if !(config.phase_tolerance > SIN_COS_ERROR && config.phase_tolerance.is_finite()) {
            return invalid("the phase tolerance has to exceed 2^-11 rad");
        }
        if config.max_pulses_per_batch == 0
            || config.max_workgroups == 0
            || config.max_dispatch_work == 0
        {
            return invalid("limits must not be zero");
        }
        let device = Device::new(&config.device, config.precision == Precision::F64)?;
        let l = &device.limits;
        if (l.max_per_stage_descriptor_storage_buffers as usize) < N_BUFFERS {
            return Err(VulkanError::Unsupported("too few storage buffers".into()));
        }
        let limits = Limits {
            buffer_bytes: config
                .max_buffer_bytes
                .min(l.max_storage_buffer_range.into())
                .min(device.max_allocation)
                // Leaves half of the memory to others, even with all buffers full.
                .min(device.info.device_memory / (2 * N_BUFFERS as u64)),
            workgroups: config.max_workgroups.min(l.max_compute_work_group_count[0]),
            workgroup_size: 64
                .min(l.max_compute_work_group_size[0])
                .min(l.max_compute_work_group_invocations),
        };
        Ok(Self {
            limits,
            speed: Cell::new(None),
            commands: Commands::new(&device)?,
            layout: Layout::new(&device)?,
            pipelines: RefCell::default(),
            device,
            config,
        })
    }

    pub fn device_info(&self) -> &DeviceInfo {
        &self.device.info
    }

    /// Side of the cubes that make the tiles, m.
    pub fn tile_extent(&self, wavelength: f64) -> f64 {
        let error_per_metre = 4.0 * PI / wavelength * RANGE_ERROR_ULPS * f64::from(f32::EPSILON);
        let radius = (self.config.phase_tolerance - SIN_COS_ERROR) / error_per_metre;
        radius * 2.0 / 3f64.sqrt()
    }

    /// Back-projects `data` onto arbitrary `pixels`; see
    /// [`crate::bp_cpu::backproject`] for the definition.
    ///
    /// # Panics
    /// If the number of positions differs from the number of pulses.
    pub fn backproject(
        &self,
        data: &RangeCompressedData,
        positions: &[Vec3],
        pixels: &[Vec3],
        interpolator: &SincInterpolator,
    ) -> Result<Vec<Complex64>> {
        self.backproject_with_stats(data, positions, pixels, interpolator)
            .map(|(image, _)| image)
    }

    /// [`Self::backproject`], also telling how the work was divided.
    pub fn backproject_with_stats(
        &self,
        data: &RangeCompressedData,
        positions: &[Vec3],
        pixels: &[Vec3],
        interpolator: &SincInterpolator,
    ) -> Result<(Vec<Complex64>, Stats)> {
        assert_eq!(
            positions.len(),
            data.n_pulses(),
            "one antenna position per pulse"
        );
        if !positions.iter().all(|p| p.is_finite()) {
            return Err(VulkanError::InvalidInput("non-finite position".into()));
        }
        let config = BackprojectionConfig::default();
        self.start(data, &config, pixels, interpolator, || {
            Track::stationary(positions)
        })
    }

    /// Back-projects `data` onto arbitrary `pixels` as `config` says; see
    /// [`crate::bp_cpu::backproject_with`] for the definition and the panics. Also
    /// tells how the work was divided.
    pub fn backproject_with(
        &self,
        data: &RangeCompressedData,
        trajectory: &Trajectory,
        pixels: &[Vec3],
        interpolator: &SincInterpolator,
        config: &BackprojectionConfig,
    ) -> Result<(Vec<Complex64>, Stats)> {
        assert_eq!(
            trajectory.len(),
            data.n_pulses(),
            "one antenna position per pulse"
        );
        self.start(data, config, pixels, interpolator, || {
            Track::new(trajectory, data.range_axis(), config)
        })
    }

    fn start<'a>(
        &self,
        data: &RangeCompressedData,
        config: &BackprojectionConfig,
        pixels: &[Vec3],
        interpolator: &SincInterpolator,
        track: impl FnOnce() -> Track<'a>,
    ) -> Result<(Vec<Complex64>, Stats)> {
        if !pixels.iter().all(|p| p.is_finite()) {
            return Err(VulkanError::InvalidInput("non-finite position".into()));
        }
        if u32::try_from(pixels.len()).is_err() {
            return Err(VulkanError::InvalidInput("more than 2^32 pixels".into()));
        }
        if pixels.is_empty() || data.n_pulses() == 0 {
            return Ok((vec![Complex64::ZERO; pixels.len()], Stats::default()));
        }
        let track = track();
        match self.config.precision {
            Precision::F32 => self.run::<f32>(data, &track, config, pixels, interpolator),
            Precision::F64 => self.run::<f64>(data, &track, config, pixels, interpolator),
        }
    }

    fn run<T: Real>(
        &self,
        data: &RangeCompressedData,
        track: &Track,
        config: &BackprojectionConfig,
        pixels: &[Vec3],
        interpolator: &SincInterpolator,
    ) -> Result<(Vec<Complex64>, Stats)> {
        let axis = *data.range_axis();
        let taps = interpolator.taps();
        let kernel = kernel_table(interpolator);
        let budget = self.limits.buffer_bytes;
        let plan = Plan::new::<T>(budget, self.config.max_pulses_per_batch, data, kernel.len())?;
        let extent = self.tile_extent(data.wavelength());
        let tiling = Tiling::new(pixels, extent, plan.pixels_per_chunk);
        let n_pulses = data.n_pulses();
        let batch_len = plan.pulses_per_batch.min(n_pulses);
        // No pixel is farther than this from the centre of its tile.
        let radius = extent * 0.75f64.sqrt() * (1.0 + 1e-9);
        let used: Vec<Range<usize>> = tiling
            .tiles
            .par_iter()
            .map(|tile| track.pulses(tile.centre, radius))
            .collect();
        let batches = plan_batches(&plan, &tiling.tiles, &used, n_pulses, batch_len);
        let most = |f: fn(&Chunk) -> usize| {
            let chunks = batches.iter().flat_map(|b| &b.chunks);
            chunks.map(f).max().unwrap_or(0)
        };
        let (most_pixels, most_tiles) = (most(|c| c.pixels.len()), most(|c| c.tiles.len()));
        // Buffers must not be empty, even if no pulse sees any pixel.
        let (most_pixels, most_tiles) = (most_pixels.max(1), most_tiles.max(1));
        let beam = config.beam;

        let buffer = |size: usize, transfer| {
            SharedBuffer::new(
                &self.device,
                size as u64,
                transfer,
                self.config.force_staging,
            )
        };
        let beams = if beam.is_some() {
            most_tiles * batch_len
        } else {
            1
        };
        let mut buffers = Buffers {
            echoes: buffer(
                batch_len * axis.len * size_of::<Complex32>(),
                Transfer::Upload,
            )?,
            pixels: buffer(most_pixels * size_of::<Pixel<T>>(), Transfer::Upload)?,
            tile_pulses: buffer(
                most_tiles * batch_len * size_of::<TilePulse<T>>(),
                Transfer::Upload,
            )?,
            kernel: buffer(size_of_val(kernel.as_slice()), Transfer::Upload)?,
            sums: buffer(most_pixels * size_of::<[T; 4]>(), Transfer::Readback)?,
            tile_beams: buffer(beams * size_of::<TileBeam<T>>(), Transfer::Upload)?,
            pulse_ranges: buffer(most_tiles * size_of::<[u32; 2]>(), Transfer::Upload)?,
        };
        copy(buffers.kernel.write(kernel.len()), &kernel);
        self.transfer(&buffers.kernel, size_of_val(kernel.as_slice()))?;
        self.layout.bind(&self.device, &buffers);

        let mut pipelines = self.pipelines.borrow_mut();
        let pipeline = match pipelines.entry((taps, beam.is_some())) {
            std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
            std::collections::hash_map::Entry::Vacant(e) => e.insert(Pipeline::new(
                &self.device,
                &self.layout,
                T::SHADER,
                [
                    self.limits.workgroup_size,
                    taps as u32,
                    KERNEL_ROWS as u32,
                    beam.is_some().into(),
                ],
            )?),
        };

        let mut stats = Stats {
            tiles: tiling.tiles.len(),
            pulse_batches: batches.len(),
            pixel_chunks: batches.iter().map(|b| b.chunks.len()).max().unwrap_or(0),
            ..Stats::default()
        };
        // Sums and weights, in the order of the tiling.
        let mut totals = vec![(Complex64::ZERO, 0.0); pixels.len()];
        // Tiles whose pixels are in the buffer.
        let mut loaded: &[usize] = &[];
        for batch in &batches {
            let pulses = batch.pulses.clone();
            let echoes = &data.samples()[pulses.start * axis.len..pulses.end * axis.len];
            copy(buffers.echoes.write(echoes.len()), echoes);
            self.transfer(&buffers.echoes, size_of_val(echoes))?;

            for chunk in &batch.chunks {
                let tiles = &batch.tiles[chunk.tiles.clone()];
                if loaded != tiles {
                    fill_pixels::<T>(
                        buffers.pixels.write(chunk.pixels.len()),
                        tiles,
                        &tiling,
                        pixels,
                    );
                    let bytes = chunk.pixels.len() * size_of::<Pixel<T>>();
                    self.transfer(&buffers.pixels, bytes)?;
                    loaded = tiles;
                }
                // What each tile needs of the batch, counted from the batch's start.
                let parts: Vec<TilePart> = tiles
                    .iter()
                    .map(|&i| TilePart {
                        centre: tiling.tiles[i].centre,
                        n_pixels: tiling.tiles[i].pixels.len(),
                        pulses: overlap(&used[i], &pulses),
                    })
                    .collect();
                let entries = tiles.len() * pulses.len();
                fill_tile_pulses::<T>(
                    buffers.tile_pulses.write(entries),
                    &parts,
                    track,
                    &pulses,
                    &axis,
                    data.wavelength(),
                );
                self.transfer(&buffers.tile_pulses, entries * size_of::<TilePulse<T>>())?;
                if beam.is_some() {
                    fill_tile_beams::<T>(buffers.tile_beams.write(entries), &parts, track, &pulses);
                    self.transfer(&buffers.tile_beams, entries * size_of::<TileBeam<T>>())?;
                    let ranges: Vec<[u32; 2]> = parts
                        .iter()
                        .map(|p| [p.pulses.start as u32, p.pulses.end as u32])
                        .collect();
                    copy(buffers.pulse_ranges.write(ranges.len()), &ranges);
                    self.transfer(&buffers.pulse_ranges, size_of_val(ranges.as_slice()))?;
                }

                let push = Push {
                    cycles_per_metre: T::from_f64(2.0 / data.wavelength()),
                    samples_per_metre: T::from_f64(1.0 / axis.spacing),
                    first_pixel: 0,
                    n_pixels: chunk.pixels.len() as u32,
                    first_pulse: 0,
                    n_pulses: pulses.len() as u32,
                    pulses_per_tile: pulses.len() as u32,
                    samples_per_pulse: axis.len as u32,
                    accumulate: 0,
                    taper: match beam.map(|b| b.window) {
                        Some(RangeWindow::RaisedCosine { alpha }) => (1.0 - alpha) as f32,
                        Some(RangeWindow::Rectangular) | None => 0.0,
                    },
                };
                self.dispatch_all(pipeline, push, &parts, taps, &mut stats)?;

                let bytes = chunk.pixels.len() * size_of::<[T; 4]>();
                self.transfer(&buffers.sums, bytes)?;
                // SAFETY: the dispatches covered all pixels of the chunk.
                let sums = unsafe { buffers.sums.read::<[T; 4]>(chunk.pixels.len()) };
                add_sums(&mut totals, sums, tiles, &tiling);
            }
        }

        let mut image = vec![Complex64::ZERO; pixels.len()];
        for (&i, &(total, weights)) in tiling.order.iter().zip(&totals) {
            image[i as usize] = match config.normalisation {
                Normalisation::Weights if weights > 0.0 => total / weights,
                _ => total,
            };
        }
        Ok((image, stats))
    }

    /// Copies between the two sides of a staged buffer, in its direction.
    fn transfer(&self, buffer: &SharedBuffer, bytes: usize) -> Result<()> {
        if !buffer.is_staged() {
            return Ok(());
        }
        self.commands
            .run(|commands| buffer.record_copy(commands, bytes as u64))
    }

    /// Covers the pixels and pulses of `all` with dispatches of bounded duration.
    /// `parts` are the tiles of these pixels.
    fn dispatch_all<T: Real>(
        &self,
        pipeline: &Pipeline,
        all: Push<T>,
        parts: &[TilePart],
        taps: usize,
        stats: &mut Stats,
    ) -> Result<()> {
        let (n_pixels, n_pulses) = (all.n_pixels as usize, all.n_pulses as usize);
        let mut first_pixel = 0;
        while first_pixel < n_pixels {
            let block = block_pixels(
                self.dispatch_work(taps),
                n_pixels - first_pixel,
                n_pulses,
                &self.limits,
            );
            let parts = parts_of_block(parts, &(first_pixel..first_pixel + block));
            let mut first_pulse = 0;
            let mut accumulate = false;
            while first_pulse < n_pulses {
                let work = self.dispatch_work(taps);
                let pulses = ((work / block as u64) as usize).clamp(1, n_pulses - first_pulse);
                let range = first_pulse..first_pulse + pulses;
                first_pulse += pulses;
                // This is less than block times pulses if tiles need only some of the
                // pulses. The speed must not be overestimated for that.
                let pixel_pulses: usize = parts
                    .iter()
                    .map(|p| p.n_pixels * overlap(&p.pulses, &range).len())
                    .sum();
                // The last chance to write the sums must be taken.
                if pixel_pulses == 0 && (accumulate || first_pulse < n_pulses) {
                    continue;
                }
                let push = Push {
                    first_pixel: first_pixel as u32,
                    n_pixels: block as u32,
                    first_pulse: range.start as u32,
                    n_pulses: pulses as u32,
                    accumulate: accumulate.into(),
                    ..all
                };
                accumulate = true;
                let start = Instant::now();
                self.commands.run(|commands| {
                    let groups = push.n_pixels.div_ceil(self.limits.workgroup_size);
                    self.layout.record(commands, pipeline, &push, groups);
                })?;
                let elapsed = start.elapsed();
                self.learn_speed((pixel_pulses * taps) as f64, elapsed);
                stats.dispatches += 1;
                stats.pixel_pulses += pixel_pulses as u64;
                stats.dispatch_time += elapsed;
                stats.longest_dispatch = stats.longest_dispatch.max(elapsed);
            }
            first_pixel += block;
        }
        Ok(())
    }

    /// Pixels times pulses for the next dispatch.
    fn dispatch_work(&self, taps: usize) -> u64 {
        let taps_to_do = self.speed.get().map_or(FIRST_DISPATCH_TAPS as f64, |s| {
            s * self.config.dispatch_time.as_secs_f64()
        });
        ((taps_to_do / taps as f64) as u64).clamp(1, self.config.max_dispatch_work)
    }

    /// Updates the speed estimate after a dispatch. It at most doubles each time:
    /// small dispatches measure overhead, and pixels outside the swath are cheap.
    fn learn_speed(&self, work: f64, elapsed: Duration) {
        let measured = work / elapsed.as_secs_f64().max(1e-6);
        let first = FIRST_DISPATCH_TAPS as f64 / self.config.dispatch_time.as_secs_f64().max(1e-6);
        let old = self.speed.get().unwrap_or(first);
        let small = work < 0.25 * old * self.config.dispatch_time.as_secs_f64();
        // A dispatch far below the target says little about a full one.
        if !(small && measured < old) {
            self.speed.set(Some(measured.min(2.0 * old)));
        }
    }
}

/// Number of pixels to process together, given the `work` (pixels times pulses) a
/// dispatch may have: all if possible, but not at the price of few pulses each.
fn block_pixels(work: u64, n_pixels: usize, n_pulses: usize, limits: &Limits) -> usize {
    let group = limits.workgroup_size as usize;
    let pulses = MIN_DISPATCH_PULSES.min(n_pulses);
    let groups = (work as usize / pulses / group).clamp(1, limits.workgroups as usize);
    n_pixels.min(groups.saturating_mul(group))
}

/// Pixels processed together, with all their tiles.
#[derive(Debug, Clone, PartialEq)]
struct Chunk {
    /// In [`Tiling::tiles`].
    tiles: Range<usize>,
    /// In [`Tiling::order`].
    pixels: Range<usize>,
}

/// Pulses processed together, with the tiles that need any of them.
struct Batch {
    pulses: Range<usize>,
    /// Indices in [`Tiling::tiles`], ascending.
    tiles: Vec<usize>,
    /// These refer to `tiles` and to the pixels of these, one after another.
    chunks: Vec<Chunk>,
}

/// Divides the pulses, and for each batch the tiles that need it, given the pulses
/// `used` by each. Batches that no tile needs are left out.
fn plan_batches(
    plan: &Plan,
    tiles: &[Tile],
    used: &[Range<usize>],
    n_pulses: usize,
    batch_len: usize,
) -> Vec<Batch> {
    (0..n_pulses)
        .step_by(batch_len)
        .filter_map(|start| {
            let pulses = start..(start + batch_len).min(n_pulses);
            let needed: Vec<usize> = (0..tiles.len())
                .filter(|&i| !overlap(&used[i], &pulses).is_empty())
                .collect();
            let mut end = 0;
            let packed: Vec<Tile> = needed
                .iter()
                .map(|&i| {
                    let start = end;
                    end += tiles[i].pixels.len();
                    Tile {
                        centre: tiles[i].centre,
                        pixels: start..end,
                    }
                })
                .collect();
            (!needed.is_empty()).then(|| Batch {
                pulses,
                chunks: plan.chunks(&packed),
                tiles: needed,
            })
        })
        .collect()
}

/// What a tile needs of a batch of pulses.
#[derive(Debug, Clone, PartialEq)]
struct TilePart {
    centre: Vec3,
    n_pixels: usize,
    /// Counted from the start of the batch.
    pulses: Range<usize>,
}

/// Part of `range` within `window`, counted from the start of `window`.
fn overlap(range: &Range<usize>, window: &Range<usize>) -> Range<usize> {
    let start = range.start.clamp(window.start, window.end) - window.start;
    let end = range.end.clamp(window.start, window.end) - window.start;
    start..end.max(start)
}

/// The parts that have pixels in `block`, with the number of these.
fn parts_of_block(parts: &[TilePart], block: &Range<usize>) -> Vec<TilePart> {
    let mut start = 0;
    parts
        .iter()
        .filter_map(|part| {
            let n_pixels = overlap(&(start..start + part.n_pixels), block).len();
            start += part.n_pixels;
            (n_pixels > 0).then(|| TilePart {
                n_pixels,
                ..part.clone()
            })
        })
        .collect()
}

/// Sizes that keep each buffer within the limit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Plan {
    pulses_per_batch: usize,
    pixels_per_chunk: usize,
    tiles_per_chunk: usize,
}

impl Plan {
    fn new<T: Real>(
        buffer_bytes: u64,
        max_pulses_per_batch: usize,
        data: &RangeCompressedData,
        kernel_len: usize,
    ) -> Result<Self> {
        let budget = usize::try_from(buffer_bytes).unwrap_or(usize::MAX);
        let samples = data.range_axis().len;
        let need = |what: &str, bytes: usize| {
            if bytes <= budget && u32::try_from(bytes).is_ok() {
                return Ok(());
            }
            Err(VulkanError::Unsupported(format!(
                "{what} takes {bytes} bytes, but buffers are limited to {budget}"
            )))
        };
        need("one pulse", samples * size_of::<Complex32>())?;
        need(
            "the interpolation kernel",
            kernel_len * size_of::<[f32; 2]>(),
        )?;
        need("one tile", size_of::<TilePulse<T>>())?;
        // The shader computes buffer indices in 32 bits.
        let budget = budget.min(u32::MAX as usize);
        let pulses_per_batch = (budget / (samples * size_of::<Complex32>()))
            .min(budget / size_of::<TilePulse<T>>())
            .min(max_pulses_per_batch)
            .min(data.n_pulses());
        Ok(Self {
            pulses_per_batch,
            pixels_per_chunk: budget / size_of::<Pixel<T>>().max(size_of::<[T; 4]>()),
            tiles_per_chunk: budget / (pulses_per_batch * size_of::<TilePulse<T>>()),
        })
    }

    /// Divides the pixels of consecutive `tiles`.
    fn chunks(&self, tiles: &[Tile]) -> Vec<Chunk> {
        let mut chunks: Vec<Chunk> = Vec::new();
        for (i, tile) in tiles.iter().enumerate() {
            match chunks.last_mut() {
                Some(chunk)
                    if chunk.tiles.len() < self.tiles_per_chunk
                        && tile.pixels.end - chunk.pixels.start <= self.pixels_per_chunk =>
                {
                    chunk.tiles.end = i + 1;
                    chunk.pixels.end = tile.pixels.end;
                }
                _ => chunks.push(Chunk {
                    tiles: i..i + 1,
                    pixels: tile.pixels.clone(),
                }),
            }
        }
        chunks
    }
}

/// Scalar type of a shader variant.
trait Real: Copy + Send + Sync {
    const SHADER: &'static [u8];
    fn from_f64(x: f64) -> Self;
    fn to_f64(self) -> f64;
}

impl Real for f32 {
    const SHADER: &'static [u8] = include_bytes!(concat!(env!("OUT_DIR"), "/backproject_f32.spv"));
    fn from_f64(x: f64) -> Self {
        x as f32
    }
    fn to_f64(self) -> f64 {
        self.into()
    }
}

impl Real for f64 {
    const SHADER: &'static [u8] = include_bytes!(concat!(env!("OUT_DIR"), "/backproject_f64.spv"));
    fn from_f64(x: f64) -> Self {
        x
    }
    fn to_f64(self) -> f64 {
        self
    }
}

/// `Pixel` of the shader.
#[repr(C)]
#[derive(Clone, Copy)]
struct Pixel<T> {
    offset: [T; 3],
    tile: u32,
}

/// `TilePulse` of the shader; see there.
#[repr(C)]
#[derive(Clone, Copy)]
struct TilePulse<T> {
    direction: [T; 3],
    inverse_range: T,
    cycles: T,
    fraction: T,
    index: i32,
    unused: i32,
}

/// `TileBeam` of the shader; see there.
#[repr(C)]
#[derive(Clone, Copy)]
struct TileBeam<T> {
    gradient: [T; 3],
    offset: T,
    edge: T,
}

/// Push constants of the shader. It has no padding for either type.
#[repr(C)]
#[derive(Clone, Copy)]
struct Push<T> {
    cycles_per_metre: T,
    samples_per_metre: T,
    first_pixel: u32,
    n_pixels: u32,
    first_pulse: u32,
    n_pulses: u32,
    pulses_per_tile: u32,
    samples_per_pulse: u32,
    accumulate: u32,
    /// `f32` in both variants.
    taper: f32,
}

/// Rows of (weight, difference to the weight in the next row).
fn kernel_table(interpolator: &SincInterpolator) -> Vec<[f32; 2]> {
    let table = interpolator.table(KERNEL_ROWS);
    table
        .iter()
        .zip(&table[interpolator.taps()..])
        .map(|(&w, &next)| [w as f32, (next - w) as f32])
        .collect()
}

fn copy<T: Copy + Send + Sync>(to: &mut [MaybeUninit<T>], from: &[T]) {
    const PART: usize = 1 << 16;
    to.par_chunks_mut(PART)
        .zip(from.par_chunks(PART))
        .for_each(|(to, from)| {
            to.write_copy_of_slice(from);
        });
}

fn fill_pixels<T: Real>(
    to: &mut [MaybeUninit<Pixel<T>>],
    tiles: &[usize],
    tiling: &Tiling,
    pixels: &[Vec3],
) {
    let mut to = to.iter_mut();
    for (tile_index, &tile) in tiles.iter().enumerate() {
        let tile = &tiling.tiles[tile];
        for &i in &tiling.order[tile.pixels.clone()] {
            let offset = pixels[i as usize] - tile.centre;
            to.next().expect("one place per pixel").write(Pixel {
                offset: [offset.x, offset.y, offset.z].map(T::from_f64),
                tile: tile_index as u32,
            });
        }
    }
}

/// Fills in the pulses that the tiles need, and leaves the others as they are. The
/// rows, one per tile, are as long as the batch `pulses`.
fn fill_tile_pulses<T: Real>(
    to: &mut [MaybeUninit<TilePulse<T>>],
    tiles: &[TilePart],
    track: &Track,
    pulses: &Range<usize>,
    axis: &RangeAxis,
    wavelength: f64,
) {
    to.par_chunks_mut(pulses.len())
        .zip(tiles)
        .for_each(|(to, tile)| {
            for n in tile.pulses.clone() {
                let local = track.local_range(pulses.start + n, tile.centre);
                let u = local.gradient;
                let cycles = 2.0 * local.range / wavelength;
                let index = axis.index(local.range);
                // Far outside the samples the exact index does not matter.
                let whole = index.floor().clamp(-1e9, 1e9);
                to[n].write(TilePulse {
                    direction: [u.x, u.y, u.z].map(T::from_f64),
                    inverse_range: T::from_f64(1.0 / local.range),
                    cycles: T::from_f64(cycles - cycles.floor()),
                    fraction: T::from_f64(index - index.floor()),
                    index: whole as i32,
                    unused: 0,
                });
            }
        });
}

/// As [`fill_tile_pulses`].
fn fill_tile_beams<T: Real>(
    to: &mut [MaybeUninit<TileBeam<T>>],
    tiles: &[TilePart],
    track: &Track,
    pulses: &Range<usize>,
) {
    to.par_chunks_mut(pulses.len())
        .zip(tiles)
        .for_each(|(to, tile)| {
            for n in tile.pulses.clone() {
                let local = track.local_beam(pulses.start + n, tile.centre);
                let g = local.gradient;
                to[n].write(TileBeam {
                    gradient: [g.x, g.y, g.z].map(T::from_f64),
                    offset: T::from_f64(local.offset),
                    edge: T::from_f64(local.edge),
                });
            }
        });
}

/// Adds the `sums` of the pixels of `tiles`, one tile after another, to the
/// `totals` of all pixels in the order of the tiling.
fn add_sums<T: Real>(
    totals: &mut [(Complex64, f64)],
    sums: &[[T; 4]],
    tiles: &[usize],
    tiling: &Tiling,
) {
    let (mut totals, mut sums) = (totals, sums);
    let mut passed = 0;
    let mut pairs = Vec::with_capacity(tiles.len());
    for &tile in tiles {
        let range = &tiling.tiles[tile].pixels;
        let (own, rest) = totals[range.start - passed..].split_at_mut(range.len());
        let (from, others) = sums.split_at(range.len());
        pairs.push((own, from));
        (totals, sums, passed) = (rest, others, range.end);
    }
    pairs.into_par_iter().for_each(|(to, from)| {
        for ((total, weights), sum) in to.iter_mut().zip(from) {
            let [re, im, weight, _] = sum.map(T::to_f64);
            *total += Complex64::new(re, im);
            *weights += weight;
        }
    });
}

struct Buffers {
    echoes: SharedBuffer,
    pixels: SharedBuffer,
    tile_pulses: SharedBuffer,
    kernel: SharedBuffer,
    sums: SharedBuffer,
    tile_beams: SharedBuffer,
    pulse_ranges: SharedBuffer,
}

/// Pipeline layout and the one descriptor set.
struct Layout {
    device: Arc<Device>,
    set_layout: vk::DescriptorSetLayout,
    pipeline_layout: vk::PipelineLayout,
    pool: vk::DescriptorPool,
    set: vk::DescriptorSet,
}

impl Drop for Layout {
    fn drop(&mut self) {
        let device = &self.device.raw;
        unsafe {
            // Frees the descriptor set too.
            device.destroy_descriptor_pool(self.pool, None);
            device.destroy_pipeline_layout(self.pipeline_layout, None);
            device.destroy_descriptor_set_layout(self.set_layout, None);
        }
    }
}

impl Layout {
    fn new(device: &Arc<Device>) -> Result<Self> {
        // Destroying null handles does nothing, so this may be dropped half-built.
        let mut layout = Self {
            device: Arc::clone(device),
            set_layout: vk::DescriptorSetLayout::null(),
            pipeline_layout: vk::PipelineLayout::null(),
            pool: vk::DescriptorPool::null(),
            set: vk::DescriptorSet::null(),
        };
        let raw = &device.raw;
        let kind = vk::DescriptorType::STORAGE_BUFFER;
        let bindings: [_; N_BUFFERS] = std::array::from_fn(|i| {
            vk::DescriptorSetLayoutBinding::default()
                .binding(i as u32)
                .descriptor_type(kind)
                .descriptor_count(1)
                .stage_flags(vk::ShaderStageFlags::COMPUTE)
        });
        let info = vk::DescriptorSetLayoutCreateInfo::default().bindings(&bindings);
        layout.set_layout = unsafe { raw.create_descriptor_set_layout(&info, None) }
            .context("vkCreateDescriptorSetLayout")?;

        let set_layouts = [layout.set_layout];
        // Large enough for both variants, and below the guaranteed 128 bytes.
        let push = [vk::PushConstantRange::default()
            .stage_flags(vk::ShaderStageFlags::COMPUTE)
            .size(size_of::<Push<f64>>() as u32)];
        let info = vk::PipelineLayoutCreateInfo::default()
            .set_layouts(&set_layouts)
            .push_constant_ranges(&push);
        layout.pipeline_layout =
            unsafe { raw.create_pipeline_layout(&info, None) }.context("vkCreatePipelineLayout")?;

        let sizes = [vk::DescriptorPoolSize::default()
            .ty(kind)
            .descriptor_count(N_BUFFERS as u32)];
        let info = vk::DescriptorPoolCreateInfo::default()
            .max_sets(1)
            .pool_sizes(&sizes);
        layout.pool =
            unsafe { raw.create_descriptor_pool(&info, None) }.context("vkCreateDescriptorPool")?;
        let info = vk::DescriptorSetAllocateInfo::default()
            .descriptor_pool(layout.pool)
            .set_layouts(&set_layouts);
        layout.set =
            unsafe { raw.allocate_descriptor_sets(&info) }.context("vkAllocateDescriptorSets")?[0];
        Ok(layout)
    }

    /// Points the descriptor set at `buffers`. The device must be idle.
    fn bind(&self, device: &Device, buffers: &Buffers) {
        // In the order of the bindings in the shader.
        let infos = [
            &buffers.echoes,
            &buffers.pixels,
            &buffers.tile_pulses,
            &buffers.kernel,
            &buffers.sums,
            &buffers.tile_beams,
            &buffers.pulse_ranges,
        ]
        .map(|buffer| {
            [vk::DescriptorBufferInfo::default()
                .buffer(buffer.handle())
                .range(vk::WHOLE_SIZE)]
        });
        let writes: [_; N_BUFFERS] = std::array::from_fn(|i| {
            vk::WriteDescriptorSet::default()
                .dst_set(self.set)
                .dst_binding(i as u32)
                .descriptor_type(vk::DescriptorType::STORAGE_BUFFER)
                .buffer_info(&infos[i])
        });
        unsafe { device.raw.update_descriptor_sets(&writes, &[]) };
    }

    fn record<T: Real>(
        &self,
        commands: vk::CommandBuffer,
        pipeline: &Pipeline,
        push: &Push<T>,
        groups: u32,
    ) {
        // SAFETY: `Push` is plain data without padding.
        let push = unsafe {
            std::slice::from_raw_parts(std::ptr::from_ref(push).cast::<u8>(), size_of::<Push<T>>())
        };
        let compute = vk::PipelineBindPoint::COMPUTE;
        let device = &self.device.raw;
        unsafe {
            device.cmd_bind_pipeline(commands, compute, pipeline.raw);
            device.cmd_bind_descriptor_sets(
                commands,
                compute,
                self.pipeline_layout,
                0,
                &[self.set],
                &[],
            );
            device.cmd_push_constants(
                commands,
                self.pipeline_layout,
                vk::ShaderStageFlags::COMPUTE,
                0,
                push,
            );
            device.cmd_dispatch(commands, groups, 1, 1);
        }
    }
}

struct Pipeline {
    device: Arc<Device>,
    raw: vk::Pipeline,
}

impl Drop for Pipeline {
    fn drop(&mut self) {
        unsafe { self.device.raw.destroy_pipeline(self.raw, None) };
    }
}

impl Pipeline {
    /// `constants` are the shader's specialisation constants 0, 1, ...
    fn new(
        device: &Arc<Device>,
        layout: &Layout,
        spirv: &[u8],
        constants: [u32; 4],
    ) -> Result<Self> {
        let code = ash::util::read_spv(&mut std::io::Cursor::new(spirv))
            .map_err(|e| VulkanError::Unsupported(format!("bad shader binary: {e}")))?;
        let entries: [_; 4] = std::array::from_fn(|i| {
            vk::SpecializationMapEntry::default()
                .constant_id(i as u32)
                .offset(4 * i as u32)
                .size(4)
        });
        let constants: Vec<u8> = constants.iter().flat_map(|c| c.to_ne_bytes()).collect();
        let specialization = vk::SpecializationInfo::default()
            .map_entries(&entries)
            .data(&constants);
        let info = vk::ShaderModuleCreateInfo::default().code(&code);
        let module = unsafe { device.raw.create_shader_module(&info, None) }
            .context("vkCreateShaderModule")?;
        let stage = vk::PipelineShaderStageCreateInfo::default()
            .stage(vk::ShaderStageFlags::COMPUTE)
            .module(module)
            .name(c"main")
            .specialization_info(&specialization);
        let info = vk::ComputePipelineCreateInfo::default()
            .stage(stage)
            .layout(layout.pipeline_layout);
        let created = unsafe {
            let cache = vk::PipelineCache::null();
            let created = device.raw.create_compute_pipelines(cache, &[info], None);
            device.raw.destroy_shader_module(module, None);
            created
        };
        Ok(Self {
            device: Arc::clone(device),
            // On failure the only pipeline is null.
            raw: created
                .map_err(|(_, e)| e)
                .context("vkCreateComputePipelines")?[0],
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checked_in_shaders_are_current() {
        assert_eq!(
            env!("NISAR_BP_SHADERS_CURRENT"),
            "true",
            "build once with NISAR_BP_UPDATE_SHADERS=1"
        );
    }

    #[test]
    fn layouts_match_the_shader() {
        // Strides from the SPIR-V, see `spirv-dis`.
        assert_eq!(size_of::<Pixel<f32>>(), 16);
        assert_eq!(size_of::<Pixel<f64>>(), 32);
        assert_eq!(size_of::<TilePulse<f32>>(), 32);
        assert_eq!(size_of::<TilePulse<f64>>(), 56);
        assert_eq!(size_of::<TileBeam<f32>>(), 20);
        assert_eq!(size_of::<TileBeam<f64>>(), 40);
        assert_eq!(size_of::<Push<f32>>(), 40);
        assert_eq!(size_of::<Push<f64>>(), 48);
    }

    /// The shader's formula in `f32`, against `f64`, for one pulse at tile corners.
    /// This is the worst case; a sum over pulses averages rounding errors out.
    #[test]
    fn single_pulse_phase_error_is_within_the_bound() {
        let wavelength = 0.2384;
        for radius in [116.0, 600.0] {
            let mut worst = 0.0f64;
            for i in 0..200_000 {
                let t = f64::from(i);
                let centre = Vec3::new(1.1e3 * (t * 0.7).sin(), 3.7e6, 5.2e6);
                let position = centre + Vec3::new((t * 0.13).sin() * 2e4, -5.2e5 + t * 0.01, 7.4e5);
                let direction =
                    Vec3::new((t * 1.3).sin(), (t * 2.1).sin(), (t * 3.7).cos()).normalized();
                let pixel = centre + direction * radius;

                let d = centre - position;
                let r0 = d.norm();
                let [ux, uy, uz] = [d.x / r0, d.y / r0, d.z / r0].map(|v| v as f32);
                let [x, y, z] =
                    [direction.x, direction.y, direction.z].map(|v| (v * radius) as f32);
                let inverse = (1.0 / r0) as f32;
                let x = 2.0 * (ux * x + uy * y + uz * z) + (x * x + y * y + z * z) * inverse;
                let dr = x / (1.0 + (1.0 + x * inverse).sqrt());
                let cycles = dr * (2.0 / wavelength) as f32;

                let exact = 2.0 / wavelength * (position.distance(pixel) - r0);
                worst = worst.max(2.0 * PI * (f64::from(cycles) - exact).abs());
            }
            let bound = 4.0 * PI / wavelength * RANGE_ERROR_ULPS * f64::from(f32::EPSILON) * radius;
            println!("radius {radius} m: worst phase error {worst:.1e} rad, bound {bound:.1e} rad");
            assert!(worst < bound);
        }
    }

    #[test]
    fn blocks_respect_work_and_group_limits() {
        let limits = Limits {
            buffer_bytes: 0,
            workgroups: 100,
            workgroup_size: 64,
        };
        // Everything fits; the pixel count is what limits.
        assert_eq!(block_pixels(1 << 30, 5000, 1000, &limits), 5000);
        // The number of work groups limits.
        assert_eq!(block_pixels(1 << 30, 10_000, 1000, &limits), 6400);
        // The work limits: whole groups of pixels by 64 pulses.
        assert_eq!(block_pixels(64 * 200, 10_000, 1000, &limits), 192);
        assert_eq!(block_pixels(1, 10_000, 1000, &limits), 64);
        assert_eq!(block_pixels(1, 10, 1, &limits), 10);
    }

    #[test]
    fn batches_hold_the_tiles_that_need_them() {
        let plan = Plan {
            pulses_per_batch: 10,
            pixels_per_chunk: 100,
            tiles_per_chunk: 2,
        };
        let tiles: Vec<Tile> = (0..4)
            .map(|i| Tile {
                centre: Vec3::ZERO,
                pixels: 5 * i..5 * i + 5,
            })
            .collect();
        let used = [0..5, 42..60, 45..46, 49..51];
        let batches = plan_batches(&plan, &tiles, &used, 65, 10);
        let pulses: Vec<_> = batches.iter().map(|b| b.pulses.clone()).collect();
        assert_eq!(pulses, [0..10, 40..50, 50..60]);
        assert_eq!(batches[0].tiles, [0]);
        assert_eq!(batches[1].tiles, [1, 2, 3]);
        assert_eq!(batches[1].chunks.len(), 2);
        assert_eq!(batches[1].chunks[1].pixels, 10..15);
        assert_eq!(batches[2].tiles, [1, 3]);
        assert_eq!(overlap(&used[1], &batches[1].pulses), 2..10);
        assert!(overlap(&used[1], &(0..10)).is_empty());

        let part = |n_pixels, pulses| TilePart {
            centre: Vec3::ZERO,
            n_pixels,
            pulses,
        };
        let parts = [part(5, 0..1), part(5, 0..2), part(5, 0..3)];
        let block = parts_of_block(&parts, &(7..12));
        assert_eq!(block, [part(3, 0..2), part(2, 0..3)]);
    }

    #[test]
    fn chunks_hold_whole_tiles_within_the_limits() {
        let plan = Plan {
            pulses_per_batch: 1,
            pixels_per_chunk: 10,
            tiles_per_chunk: 2,
        };
        let mut start = 0;
        let tiles: Vec<Tile> = [3, 3, 3, 10, 5, 6]
            .map(|n| {
                start += n;
                Tile {
                    centre: Vec3::ZERO,
                    pixels: start - n..start,
                }
            })
            .into();
        let chunks = plan.chunks(&tiles);
        let tile_ranges: Vec<_> = chunks.iter().map(|c| c.tiles.clone()).collect();
        assert_eq!(tile_ranges, [0..2, 2..3, 3..4, 4..5, 5..6]);
        assert_eq!(chunks[2].pixels, 9..19);
        assert_eq!(chunks[4].pixels, 24..30);
    }
}
