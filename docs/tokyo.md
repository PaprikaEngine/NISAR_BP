# A second acquisition: Tokyo, 40 MHz

What `focus` does with a product that differs from the one it was developed on
([real-data.md](real-data.md), "Tanegashima" below): twice the bandwidth, ten times as long,
a receive window that moves, a city, and strong interference.

`NISAR_L0_PR_RRSD_037_139_A_156S_20261208T195623_20261208T195739_P05036_F_J_001.h5`,
24.2 GB, ascending, left-looking, 8 December 2026.

**This is a weaker check than that of Tanegashima.** No RSLC product of this pass was at hand,
so there is no comparison of complex pixels. Position is checked against the public browse
image of the official product and against OpenStreetMap; phase only by consistency.

## Result

It focuses, with ancillary files only (`MOE`, `NRP`, `EXT_CAL_05`, `ANTPAT`, `INT_CAL_04`).
One error of ours was found: at 40 MHz images were displaced by one sample, 3.12 m in slant
range. It is fixed. `--rfi on` harms this scene at Tokyo and is indispensable elsewhere in the
same file; see "Interference".

## How the product differs

| | Tanegashima | Tokyo |
|---|---|---|
| A: centre, bandwidth, sampling | 1229, 20, 24 MHz | 1239, 40, 48 MHz |
| A: pulse, samples of `chirpWaveform` | 20.6 µs, 495 | 32.7 µs, **1571** |
| B: bandwidth, sampling | 5, 6 MHz | 5, 6 MHz (centre 1293.5 MHz) |
| Duration | 8 s | 76 s, 145132 pulses |
| A: sample spacing | 6.25 m | 3.12 m, 53007 samples |
| Leading pulses with `calType` 255 | 615 | none |
| Calibration pulses | 14 | 142: LNA and BYPASS, 71 each |
| Moves of the receive window | none | **7**, every 10 s |
| `basebandPhaseCorrection` | constant | **changes at each move** |
| Orbit, attitude in the file | forecast | forecast |

The layout is the same: 1669 items, none added, missing, or of another type. The pulse counter
has no gaps. The pulse frequency is dithered between 1610 and 2364 Hz, 1909.6 Hz on average.

What the reader assumes, in the light of this file:

| Assumption | |
|---|---|
| `slantRange` is one grid for all pulses, and moves of the window show in the valid samples | holds |
| `basebandPhaseCorrection` makes the phase continuous across a move | **holds**, shown below |
| `RD`, `WD`, `WL` change with the window (`antenna.rs`) | holds |
| The pulse is the analytic chirp | holds, correlation 1.0000 |
| The replica has as many samples as fit in the pulse | **wrong**, fixed |

### Calibration at 40 MHz

`EXT_CAL_05` has overrides for some bandwidths but **none for 40 MHz**, so its default applies: a delay
of -57.125 m (20 MHz: -53.240 m, 5 MHz: -19.65 m). isce3 chooses in the same way. The file is
valid from August 2025 on, without end. `INT_CAL_04` and the `ANTPAT` used are also those that
the L0B names in its own run configuration. What the official RSLC of this pass used is not
known: its run configuration needs a login.

## The error: length of the replica

isce3 makes the replica `floor(fs T + 1)` samples long, rounded up to an odd number, and counts
range delays from its first sample. `Chirp::replica` takes only samples inside the pulse. For
`fs T` = 1569.6 that is 1571 against 1569, and the first sample is one sample later. For
the 20 MHz (495) and 5 MHz (27) modes both are equal, so **no earlier image changes**: Tanegashima was
focused again and is the same to 6e-7 rad.

`Focuser` now uses `Chirp::nisar_replica`. Offset from the official browse image of A/HH, whose
pixels are 28 lines by 26 samples:

| | Slant range |
|---|---|
| Before | -0.8 samples, -2.5 m |
| After | +0.02 to +0.12, ± 0.12 samples: +0.1 to +0.4, ± 0.4 m |

Along track it is 0.0 ± 0.5 m. Two things had to be assumed about the browse image, which has no
coordinates of its own: that its first line is at a whole second, and that its near range is a
multiple of 24.98 m, both as in the RSLC of Tanegashima. The offset is thus known up to
multiples of 25 m; OpenStreetMap excludes those.

## Impulse responses

Point-like targets of the city, without removal of interference. Buildings are not point targets, so
the best quarter is the better measure. Theory: Kaiser window of 1.6 in range; along
track a rectangular beam times the azimuth pattern in `ANTPAT`, which is not corrected.

| | Along: -3 dB width, PSLR | Range: -3 dB width, PSLR |
|---|---|---|
| Theory, A | 5.11 m, -16.5 dB | 3.58 m, -16.8 dB |
| Tokyo A/HH, 24 targets, median | 5.25 m, -15.4 dB | 3.66 m, -15.6 dB |
| ... best quarter | 5.20 m | 3.64 m |
| Tokyo A/HV, best quarter | 5.21 m | 3.64 m |
| Toyama A/HH, 12 targets, median (far range, window moves) | 5.45 m, -16.8 dB | 3.81 m, -16.4 dB |
| ... best quarter | 5.15 m | 3.67 m |
| Theory, B | 5.1 m | 28.7 m |
| Tokyo B/HH, median | 5.16 m | 29.3 m |
| Tanegashima A, 20 MHz | 4.6 to 5.8 m | 7.0 to 7.7 m, theory 7.16 m |

## Position

**OpenStreetMap.** 4919 points on straight pieces of its coastline between 35.60 N 139.75 E and
35.66 N 139.84 E. The image was shifted until the step in brightness from water to land was largest:

| `tokyo_hh_rfioff`, pixels of 4.4 m x 3.6 m | East | North |
|---|---|---|
| Offset of the image, ± one standard deviation (bootstrap over blocks of 100 pixels) | +3.7 ± 2.8 m | +2.3 ± 2.5 m |

That is consistent with zero, but it is not a sharp test: the step is 2.3 dB at best and 2.2 dB
without a shift. Quays have double bounces and ships, and the accuracy of the map itself is
not known. It excludes errors of 10 m, not of 3 m; it would not have found the error above.

**A against B.** Targets are 7.3 m nearer in A than in B (40 points: -7.3 m; 62 patches:
-7.2 ± 0.2 m). Along track it is -0.06 ± 0.06 m. This is in the official products too: in the RSLC of
Tanegashima it is -18.2 ± 0.3 m, and at Tokyo B/HH is within 0.3 m of the official browse image, as A is.
It comes with the delays in `EXT_CAL`. Which band is right is not known, and **the bands must not
be combined without aligning them**.

## Consistency

| | Along | Range |
|---|---|---|
| First minus second half of the beam (`--look 1/2`, `2/2`), Tokyo | +0.310 ± 0.037 m | +0.063 ± 0.011 m |
| ... Toyama, far range | -0.215 ± 0.043 m | +0.048 ± 0.015 m |
| A: HH minus HV | -0.243 ± 0.026 m | +0.047 m |
| B: HH minus HV | -0.40 ± 0.08 m | -0.06 ± 0.25 m |

- The halves of the beam agree to 0.07 lines. The sign changes with range, and so does the
  curvature of the phase in the azimuth cuts of `ANTPAT`, which gives +0.2 to +0.4 m at
  near and -0.16 to -0.34 m at far range. It is a plausible cause, but the sign convention of the
  file was not verified, so nothing is corrected.
- Phase between the halves, on 60 points each: +0.19 rad at Tokyo, +0.10 rad at Toyama.
- HH and HV differ by 0.06 lines. The patterns explain only a tenth of that. Tanegashima has too few
  usable patches to tell (-0.08 ± 0.24 m). **Open.**

### Where the receive window moves

At Toyama the window moves in the middle of the aperture, and `basebandPhaseCorrection`
changes by 2.36 rad:

| | PSLR along track, median | Peak | Floor |
|---|---|---|---|
| With the correction | -16.8 dB | 39.7 dB | |
| Without it (a modified program) | -3.6 dB | 38.7 dB | +0.6 dB |

Without it every target is double. This settles what the simulations could not: the
meaning and the sign of the item. See `window_change_without_with_phase.png`.

### GPU, blocks and interpolation

A/HH, city, all corrections, differences above -20 dB of the peak:

| | At most | rms |
|---|---|---|
| Vulkan (lavapipe, `f32`) against CPU (`f64`), 512 x 512 | 3.8e-4 rad, 4.8e-4 | 8.5e-5 |
| ... 64 x 512 | 6.7e-4 rad, 4.5e-4 | 1.1e-4 |
| `2x6` against `4x8`, CPU, 512 x 512 | 2.8e-3 rad, 2.5e-3 | 5.8e-4 |
| ... without antenna pattern and calibration, 64 x 512 | 1.5e-5 rad, 1.3e-5 | 4.1e-6 |
| `--block 300` against 512 | **7.2e-3 rad, 6.6e-3** | 2.1e-3 |
| ... without pattern and removal of interference | 7.0e-3 rad, 7.7e-3 | 2.2e-3 |
| ... and with `--troposphere off` | 7.7e-4 rad, 1.3e-3 | 7.7e-4 |
| ... and one Doppler and `--balance none` | 6.3e-4 rad, 3.6e-4 | 1.1e-4 |

- GPU and CPU are within the limits of 5e-3 rad and 1e-3.
- `2x6` is accurate at 40 MHz. The pattern costs more than at 20 MHz (2.3e-4 rms).
- **Images do depend on the division into blocks**, by more than the limit for GPU against CPU. The
  atmosphere shifts the place where an echo is looked up by one value per block, that of its middle.
  The phase is exact for each pixel. Within a block of 512 on level ground the delay varies by ± 3 mm.
  It also falls by 24 mm for 50 m of height, so with relief of 500 m in a block some echoes would
  be displaced by over 0.2 m. This is not new and not specific to 40 MHz. It was left as it is.
  The mean phase across blocks differs by 1e-3 rad, and no seams are visible
  in `tokyo_quicklook.png`.

## Interference

`--rfi on` is isce3's method with isce3's parameters. In this file (every fourth or eighth
block was looked at) the interference is up to 380 times (HH) and 1400 times (HV) as strong as the rest; at Tanegashima it was 1 and
11. It is strongest in pulses 0 to 38000 and 98000 to 145000, and weak over Tokyo itself.

**Where there is interference it is needed.** West coast of Sado, 38.05 N 138.25 E, 512 x 1024 pixels:

| Median power | off | on |
|---|---|---|
| A/HH | 8.4 dB | -8.6 dB |
| A/HV | 7.4 dB | -12.9 dB |

Without it there is nothing but stripes; with it, coast and mountains (`rfi_sado_off_on.png`). (This
patch is outside our terrain file, so it was focused at height 0.)

**Over Tokyo it does harm.** A yard at 35.612 N 139.762 E is so bright that its echo is taken for
interference: what is removed follows the sweep of the chirp and moves with range, as an echo
does and a transmitter does not. On that patch (`rfi_yard_off_on.png`):

| | off | on |
|---|---|---|
| Water, three places | -6.2, -7.9, -8.8 dB | -3.6, -5.5, -5.6 dB |
| The yard, mean and peak | | -1.3 dB, -1.4 dB |

It also has a halo. In a larger patch the brightest 1 % of the pixels lose 0.9 dB. The 24 targets of the
table above lose 0.4 dB (median; 1.6 dB at worst); their widths change by 0.5 % (median).

The official product seems to have the same flaw: its browse image correlates better with ours with the removal
(0.997) than without (0.989). The method was therefore not changed or tuned. Use **`--rfi off
--caltone on` over Tokyo**, `--rfi on` elsewhere in this file, and look at both. Telling echoes from
interference is open. (The pictures were made without `--caltone on`; at the yard it changed nothing
measurable.)

## Speed and memory

All steps included, lavapipe, block 512, `2x6`:

| | pixel·pulses/s | |
|---|---|---|
| 5.0 Mpixel map of Tokyo, 2.6e10 pixel·pulses | 4.3e8 to 4.4e8 | 59 to 60 s |
| Patches, A | 3.4e8 to 4.4e8 | |
| B | 4.2e8 | |
| CPU, `f64` | 1.0e8 | |

That is the same as at 20 MHz ([performance.md](performance.md)): a pixel needs some 5900 pulses,
whatever the bandwidth. Peak memory is 0.7 GiB for 512 x 512 pixels and 1.1 GiB for 512 x 3072;
with `--memory 0.3` the latter takes 1.0 GiB and as long.

## New options

- `--radar-box <UTC>,<slant range>,<lines>,<samples>`: a radar grid without an RSLC.
- `--look <i>/<n>`: one part of the beam only.

```sh
nisar-bp focus --input L0B.h5 --channel A/HH --orbit MOE.xml --attitude NRP.xml \
    --ext-cal EXT_CAL.yaml --antenna-pattern ANTPAT.h5 --int-cal INT_CAL.h5 \
    --rfi off --caltone on --box 35.60,139.74,35.68,139.84 --spacing 0.00004 \
    --dem dem.tif --geoid geoid.tif --backend vulkan --output tokyo
```

## Pictures

In `/data/out/tokyo/`, not in the repository, with the complex images and their parameters:

| File | |
|---|---|
| `tokyo_quicklook.png` | the waterfront, north up, A/HH, without removal of interference |
| `tokyo_osm_coastline.png` | the same with the coastline of OpenStreetMap (© OpenStreetMap contributors) |
| `tokyo_hh_hv_radar.png` | HH magenta, HV green, radar grid |
| `rfi_sado_off_on.png`, `rfi_yard_off_on.png` | removal of interference: where it helps, where it harms |
| `window_change_without_with_phase.png` | top without, bottom with `basebandPhaseCorrection` |

The scripts of the measurements are in `analysis/` there.

## Not verified

- **The phase**, against anything but ourselves. There is no RSLC of this pass here.
- Absolute position to better than some metres, and radiometry. No corner reflectors are in the scene.
- That -57.125 m is right at 40 MHz. The official browse image agrees, which shows only that the
  official product used the same value. Reflectors on another pass agree with it to some 0.6 m, and
  show a difference between A and B of 3.8 m instead of 7.3 m: [reflectors.md](reflectors.md).
- The 7.3 m between A and B, and the 0.24 m between HH and HV.
- The cause of the difference between the halves of the beam.
- Rows of blobs with fringes, at nearly constant range over water and land, best seen on the river
  in `tokyo_quicklook.png`. They are there with and without removal of interference. Cause unknown.
- Mountains: the effect of one atmospheric delay per block was estimated, not measured.
- Only small parts of the file were focused, not all 76 s.
- A real GPU.
