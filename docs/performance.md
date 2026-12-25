# Performance

What limits the speed of `nisar-bp focus`, what was done about it, and what each change
costs in accuracy. **No GPU was available.** Everything was measured on a machine with
12 threads (aarch64), with the CPU back-projector in `f64` and with the Vulkan one on
lavapipe, which is an implementation of Vulkan on the CPU. Nothing here says how fast a
GPU is; `nisar-bp bench` finds that out (see [Measuring a GPU](#measuring-a-gpu)).

The unit of work is the pixel·pulse: one pulse added to one pixel. "Harbour" is the patch
of 512 x 512 pixels of [real-data.md](real-data.md), 1.58e9 pixel·pulses. "Strip" is lines
5000 to 5256 and samples 1000 to 17384 of the RSLC, 4.2 million pixels, 2.29e10.

Wall times are from an idle machine, two or three runs each unless stated. "CPU time" is
the sum over threads.

## Result

Before is commit e2be09a. Both use the defaults.

| | | Before | After |
|---|---|---|---|
| Harbour, lavapipe | wall | 16.4 to 18.5 s | 3.9 to 4.1 s |
| | CPU time | 163 to 178 s | 36 to 38 s |
| Harbour, CPU | wall | 26.0 to 29.1 s | 16.5, 16.6 s |
| | CPU time | 306 to 342 s | 192 to 201 s |
| Strip, lavapipe | wall | 277 s (one run) | 53.7, 53.9 s |
| | CPU time | 2456 s | 522 to 542 s |
| | peak memory | 408 MiB | 2.3 GiB; 0.8 GiB with `--memory 0.3` |

An image of the size of the RSLC (25840 x 26375 pixels, 5950 pulses each, 4.1e12
pixel·pulses) would take, by proportion:

| | Before | After |
|---|---|---|
| lavapipe | 14 h, from the strip | 2.6 h, from 512 x 4096 pixels at 4.4e8/s |
| CPU | 17 h, from the harbour | 11 h, from the harbour |

## Interpolation

Most of the time went into the sinc of 32 taps between range samples. Now range
compression returns twice as many samples, from an inverse FFT of twice the length, and
6 taps of a Kaiser-Bessel kernel do the rest (`src/interp.rs`). The option is
`--interpolation <taps>` or `<factor>x<taps>`.

Harbour, two or three runs each, all steps included:

| | lavapipe, wall | pixel·pulses/s | CPU, wall | pixel·pulses/s |
|---|---|---|---|---|
| before, 32 | 16.4 to 18.5 s | 9.1e7 to 1.1e8 | 26.0 to 29.1 s | 6.2e7 to 6.9e7 |
| 32 | 14.8 to 15.5 s | 1.0e8 to 1.1e8 | 25.7, 25.9 s | 6.7e7, 6.8e7 |
| 16 | 8.2, 8.2 s | 2.0e8 | | |
| 2x4 | 3.4, 3.4 s | 4.8e8, 4.9e8 | 16.0, 16.0 s | 1.1e8 |
| **2x6** | 3.9 to 4.1 s | 4.1e8 to 4.2e8 | 16.5, 16.6 s | 1.1e8 |
| 2x8 | 4.3, 4.4 s | 3.7e8, 3.9e8 | | |
| 4x4 | 3.5, 3.5 s | 4.7e8 | | |

2x4 and 4x4 are up to 16 % faster than 2x6 on lavapipe, but less accurate, and 4x4 needs
twice the memory for echoes.

### Accuracy

Differences from an interpolation that is better than all of these (4x8, on the CPU),
rms over the pixels above -20 dB of the peak, relative to each pixel. The patch is 64 x
512 pixels of the strip, sea without strong targets, where nearly all pixels are that
bright:

| | as focused | with the band cut at the chirp's edges (`--range-window rect --equalise`) |
|---|---|---|
| 32 | 1.9e-3 | 5.9e-5 |
| 64 | 1.2e-3 | |
| 2x4 | 5.0e-4 | 5.7e-4 |
| 4x4 | 1.3e-4 | |
| **2x6** | 3.5e-5 | 4.2e-5 |
| 2x8 | 5.2e-5 | |

So the previous default was the less accurate one. The receiver samples at 1.2 times the
bandwidth of the chirp, and the matched filter leaves some signal between the edge of the
chirp's band and that of the receiver's. There a sinc of 32 taps fails, and the new
kernels do not. Without that signal the 32 taps agree with the others.

The consequence for the default: **images change with 2x6**, by at most

| 2x6 against the previous output, lavapipe | above -20 dB | rms there |
|---|---|---|
| Harbour | 3.6e-4 rad, 4.6e-4 | 1.1e-4 |
| Strip | 9.8e-3 rad, 1.1e-2 | 1.6e-3 |

which in the strip is more than the 5e-3 rad and 1e-3 demanded between GPU and CPU. That
demand is on the same interpolation, and there it still holds in the harbour (5.4e-4 rad,
4.3e-4). In the 64 x 512 pixels of sea, `f32` against `f64` gives at most 1.4e-3 rad and
1.0e-3. With 32 taps it is 1.5e-3 rad and 1.1e-3, in the previous version too, which is
slightly more than the limit in magnitude: the largest of 29000 differences.

The comparison with the RSLC, here without corrections for the antenna and interference, gives
the same digits for the previous and the new output (for pixels that were recorded only
partly see [real-data.md](real-data.md#with-the-present-defaults)):

| | Coherence | Phase | Offset along, in range |
|---|---|---|---|
| Harbour | 0.9805 | +1.075 rad | +0.039 m, +0.024 m |
| Strip | 0.9242 | -3.076 rad | +0.069 m, -0.007 m |

The default 32 taps remain in the library's `SincInterpolator`, in `simulate`, and for the
reference in tests. `--interpolation 32` gives the previous output: to 3.8e-7 rad on the
CPU, and to 1.9e-4 rad and 2.6e-5 on lavapipe.

## Shader

- Weights of the beam are only computed for pulses at its ends, or with an azimuth
  window: for the others the tile lies wholly inside. With 32 taps and nothing else changed
  this took harbour from 17.3 and 17.4 s to 16.1 and 16.3 s.
- Kernels of up to 8 taps are polynomials (degree 7, coefficients compiled into the
  pipeline) instead of a table in memory. `bench` with 2x6: 4.5e8 pixel·pulses/s, and
  3.8e8 with the table. The weights are off by less than 2e-6, as were those of the table.
- Tried and left out: cosine and sine by polynomials. It took only some 2 of 38 s of
  CPU time off, and the precision of the built-in functions is no problem.
- The size of the work groups is an option. On lavapipe none of 16 to 256 was clearly
  faster than 64. `bench` tries them; nothing is tuned automatically.

## Around the shader

These do not depend on the device. Harbour, one block, seconds of wall time:

| | Before | After |
|---|---|---|
| Positions of the pixels | 0.69 to 0.73 | 0.03 |
| Apertures and coverage | 0.13 to 0.15 | 0.02 |
| Read and decode | 0.12 to 0.16 | 0.12 |
| Range compression | 0.03 | 0.07 |
| Weights for gaps, troposphere, other | 0.03 to 0.04 | 0.04 |
| Geometry of the tiles | 0.06 to 0.07 | 0.13, during the dispatches |
| Copying echoes | 0.003 | 0.04, during the dispatches |
| **All outside the dispatches** | 1.13 | 0.45, of which 0.27 are not at the same time as them |

The steps during the dispatches compete with lavapipe for the same 12 threads, which makes
them look slow: in `bench`, the geometry takes 0.072 s during and 0.004 s between them.

- **Positions.** Neighbouring pixels start from each other's solution, the orbit is
  tabulated every millisecond, and the conversion to latitude avoids trigonometry. With 32
  taps on the CPU the image is the same to 3.8e-7 rad.
- **Geometry of tiles.** Computed for every 32nd pulse and interpolated by cubics; the error
  is below 2e-9 m.
- **Overlap.** One thread prepares the next block and another fills buffers while the
  device works.
- **Echoes are kept.** Blocks along a line of the image use the same pulses. These are now
  read and compressed once for as many columns as fit into `--memory` (default 2 GiB),
  instead of once per block. Over 8 blocks, reading takes 0.05 s per block.

Over 8 blocks of 512 x 512 (1.25e10 pixel·pulses) that leaves 1.3 to 1.5 s for preparing
blocks, and 1.7 to 1.8 s for feeding the device, both while lavapipe uses all threads.

### Ceiling

If the device took no time at all, the CPU would still have to do that. On this CPU:

- 7e9 pixel·pulses/s if preparing and feeding overlap perfectly,
- 4e9 if they have to take turns.

Before it was 1.4e9, from 1.13 s for 1.58e9. For an image of 4.1e12 this is 10 to 17
minutes, and was 49. The new figures are pessimistic, since they include the competition with
lavapipe, which a GPU does not cause. A device well below 4e9 is the limit itself; one far
above 7e9 waits for the CPU.

This assumes that the CPU of the GPU's computer is like this one, 512 x 512 blocks, a disk
that is not slower than the decompression, and it leaves out copies over PCI Express.
In `bench` on 320 x 320 pixels these were 111 MB for 5.6e8 pixel·pulses. That is a small image;
whether they matter on a real bus was not measured.

## Corrections of real data

Antenna pattern, calibration, and removal of the calibration tone and of interference
([real-data.md](real-data.md)) are done once for each segment of 512 pulses that blocks
share, in the thread that prepares blocks. Interference is found in blocks of the same
512 pulses, so no pulse is read twice but some of the last ones.

All corrections on, against none, one to three runs each:

| | | None | All |
|---|---|---|---|
| Harbour, lavapipe | wall | 3.9, 4.0 s | 4.5 to 4.6 s |
| | CPU time | 36 s | 38 s |
| | peak memory | 405 MiB | 515 to 524 MiB |
| Harbour, CPU | wall | 17.2 s | 17.2, 17.3 s |
| | CPU time | 200 s | 195, 196 s |
| | peak memory | 250 MiB | 396, 401 MiB |
| Strip, lavapipe | wall | 53.8 s | 54.9, 56.0 s |
| | CPU time | 530 s | 543, 544 s |
| | peak memory | 2.4 GiB | 2.5 GiB |

In the harbour, reading and cleaning take 0.50 to 0.53 s and pattern and calibration 0.05 s; in
the strip 2.6 s (1.35 s for reading alone) and 1.3 s, almost all of it while the device works. One
block starts with nothing to overlap with, so there the wall time grows by all of it. For
a fast GPU this is work for the CPU that comes on top of the [ceiling](#ceiling), where it is
not included.

**The pattern costs some accuracy of `2x6`.** The samples have been prepared for the short
kernel when they are divided by the pattern, and the radar's weights on receive change in
steps. 64 x 512 pixels of sea (line 5000, sample 8000) against 4x8, on the CPU,
rms above -20 dB:

| | None | Interference only | Pattern and calibration only | All |
|---|---|---|---|---|
| 2x6 | 4.1e-5 | 4.1e-5 | 2.3e-4 | 2.3e-4 |
| 32 | 1.8e-3 | | | 1.7e-3 |

At most it is 1.9e-3 rad and 2.0e-3 with all. That is still seven times better than 32 taps, and
far below the differences from the RSLC. That the steps are the cause was not shown, only that
it is the pattern or the calibration. At 40 MHz it is 6e-4 rms with all and 4e-6 without them; speed is
the same as here ([tokyo.md](tokyo.md#speed-and-memory)).

Filling gaps ([gaps.md](gaps.md)) takes 0.03 s in the harbour and 0.12 s for 512 x 4096 pixels at Tokyo. It also
needs one more segment of pulses at each end of the first block, which for the latter takes 0.4 s to read and
clean. The wall time grows by 1 %, peak memory by up to 7 %. The figures on this page are from before that.

## Large images

- The output is written block by block. `NAME.progress` lists the finished blocks;
  with `--resume` and the same options the rest is done. Tested by killing the strip after
  10 of 32 blocks: the resumed image differs from an uninterrupted one with more
  memory by at most 1.1e-3 rad (rms 1.1e-4), the rounding of `f32` for another division of the
  echoes. Two runs with the same options differ by less than 3e-6 rad.
- The same holds with all corrections on. On the CPU (256 x 4096 pixels, killed after 47 of
  64 blocks) the resumed image is identical to the last bit. On lavapipe (the strip, 11 of
  32) it differs by at most 2.3e-6 rad and 2.5e-6 above -20 dB, and if it is resumed with
  `--memory 0.3` by 8.4e-4 rad and 9.6e-4 (rms 8.6e-5). Going on with other corrections is refused.
- Memory does not grow with the image, only with `--memory` and `--block`. The limit covers
  the echoes; the program took 2.3 GiB with the default and 0.8 GiB with `--memory 0.3`.
- An image takes 9 bytes per pixel on disk, 6 GB for the size of the RSLC. This was not
  tried; the largest image made was the strip.
- Limits of the device split the work as before, also with the finer samples: tested with
  buffers of 128 KiB, and with the 128 MiB of lavapipe.

## Measuring a GPU

```sh
cargo run --release -- bench --output bench.txt
```

It needs no data. Send back the file. To see where the time of real data goes:

```sh
cargo run --release --features hdf5 -- focus ... --radar-grid 7000:7512,20816:24912 \
    --profile --output wide
```

`gpu: dispatches` is the device. If `wait for block` is large, preparing the blocks is the
limit; if `gpu: wait for geometry` is, feeding the device.

## Fast factorised back-projection

Not implemented. An estimate, from geometry only:

- Pulses are about 3 m apart, and 64 of them span some 200 m. An image from those alone
  resolves about 600 m along track at 1040 km, so it needs a sample every 300 m or so
  instead of every 4.5 m, at full resolution in range. Making them costs some 100 pixel·pulses per
  final pixel instead of 6600. Then about 100 of these images have to be added up for each
  pixel, each with an interpolation in two dimensions, which costs perhaps four times a
  pixel·pulse. In total 500 instead of 6600: **about ten times less work**, and somewhat
  better with more than two stages.
- This hardly depends on the bandwidth. At 40 and 80 MHz there are two and four times the
  pixels in range with either method.
- The price is accuracy. Each stage adds an interpolation error; with 6 taps and
  twofold oversampling along track it might stay near 1e-3, but that has to be shown.
  Uneven pulses, gaps, and the ends of the beam have to be handled for the small images rather
  than for each pixel, so that weights and normalisation become approximate. The direct
  method would remain as the reference.
- It fits the present design: a small image can store its phase relative to the centre
  of a tile computed in `f64`, as now for single pulses, and stays in `f32`.
- Whether it is worth it depends on the GPU. It attacks only the dispatches. Once
  these are faster than the ceiling above, it gains nothing. So: measure first. It pays
  if `bench` shows clearly less than 4e9 pixel·pulses/s and many full images have to be
  made.

## Not measured

- Any GPU: speed, best work-group size, copies over PCI Express, behaviour of the drivers.
- An image of full size, and one with 40 or 80 MHz.
