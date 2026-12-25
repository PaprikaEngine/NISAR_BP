# Focusing real NISAR data

`nisar-bp focus` applied to an L0B product, compared with the official RSLC product
of the same pass. **From the L0B and public ancillary files alone, the complex image
agrees with the RSLC**: across the whole swath the phase is within 0.01 rad and, where
everything was recorded, the power within 0.2 dB, without any constant or slope taken off, and the coherence is 0.97 to
0.98 over the sea and 0.97 to 0.99 over land. Nothing was fitted to the RSLC.

**Since gaps are filled as isce3 does, the coherence is 0.998 to 0.999** in all of these places: [gaps.md](gaps.md).
The tables below are from before, except where stated; `--balance gaps` still gives those images.

This is agreement with isce3, whose formulas and calibration files are used, not proof
of absolute accuracy: no surveyed target is in the scene. See "Open".
Band A of this product, ours and the RSLC, probably lies some 4 m too far in slant range: [band-b.md](band-b.md#band-a-across-the-seam).

- L0B: `NISAR_L0_PR_RRSD_038_024_A_148S_20261212T202843_20261212T202851_P05036_F_J_001.h5`
- RSLC: `NISAR_L1_PR_RSLC_038_024_A_017_2005_DHDH_M_20261212T202846_20261212T202902_P05036_N_P_J_001.h5`
- Orbit, attitude, antenna and calibration files: [ancillary.md](ancillary.md)
- Terrain: Copernicus GLO-30 plus the EGM2008 geoid (`/data/out/dem/`)
- "isce3" is commit `eb8eaf6e` of <https://github.com/isce-framework/isce3>; the
  product was made with 0.25.21. "focus.py" is `nisar/workflows/focus.py` there.

One acquisition was studied: 8 s, frequencies A (20 MHz) and B (5 MHz), HH and HV,
ascending, looking left. The scene is mostly sea, with Tanegashima at far range.

## Use

```sh
# From the L0B and ancillary files, in latitude and longitude
nisar-bp focus --input L0B.h5 --orbit MOE.xml --attitude NRP.xml \
    --ext-cal EXT_CAL.yaml --antenna-pattern ANTPAT.h5 --int-cal INT_CAL.h5 --rfi on \
    --box 30.715,130.975,30.745,131.01 --spacing 0.00005 \
    --dem dem.tif --geoid geoid.tif --output geo

# The same on the grid of the RSLC: lines, samples
nisar-bp focus ... --doppler attitude --rslc RSLC.h5 \
    --radar-grid 7000:7512,24400:24912 --output harbour
nisar-bp compare --image harbour --rslc RSLC.h5
```

The outputs are `.c64` (complex `f32`), `.coverage`, `.txt` (parameters) and `.png`. While
it runs there is also `.progress`; `--resume`, with the same options, goes on with such
an image. `--backend vulkan` uses a GPU.

- **With `--rslc`**, orbit, attitude, Doppler centroid and range delay come from there
  unless given otherwise. Without, orbit and attitude are those in the L0B, the
  centroid follows from the attitude, and without `--ext-cal` the range delay is missing:
  +52 m in range here.
- **Antenna pattern, calibration, and removal of interference are off by default.** The
  first two are on as soon as their files are given; the last changes the data, so it has
  to be asked for with `--rfi on`. Phase and scale of `--ext-cal` are applied only
  together with the pattern, as isce3's files assume; the delay always is.
- All corrections are applied to the echoes, before back-projection, or are a factor for
  each pixel afterwards. They are the same for both backends, and for any division into blocks
  ([tokyo.md](tokyo.md#gpu-blocks-and-interpolation)).

Changed since the first version:

- `--doppler attitude` tabulates the centroid as isce3 does, for the azimuth *angle* 0.9°
  in the frame of the antenna instead of a cone around its axis, and uses the attitude of
  the RSLC if one is given, instead of always that of the L0B.
- Gaps are filled, and pulses are at regular intervals, before anything else: `--balance resampled`. See [gaps.md](gaps.md).
- The atmospheric delay, the beam and the compensation of the pulse density are those of each
  pixel instead of each block. See "With a delay for each pixel" below.
- The default interpolation is `2x6` instead of 32 taps, which changes images slightly;
  see [performance.md](performance.md) and "With the present defaults" below.

## Result

"Before" is without the corrections, with orbit, centroid and delay from the RSLC.
"Independent" has **nothing from the RSLC but the grid**: orbit `MOE`, attitude `NRP`, centroid
from the attitude, delay, phase and scale from `EXT_CAL`, antenna pattern from `ANTPAT`,
`INT_CAL` and the L0B, interference and calibration tone removed. The parameters are
isce3's defaults or in the product. Phase is ours minus RSLC, power is ours over RSLC.

### Across the swath

Strips of 24 lines over the whole swath, in 8 parts of 20 km; the first and the last contain
pixels that were recorded only partly. Lines 3000 to 3024 were not looked at before
everything was finished. Parts of lines 7600 to 7616 had served to find a mistake in the
amplitude (see "Amplitude").

| Lines | Channel | | Phase, peak to peak | Phase, slope over the swath | Power, peak to peak | Coherence of the parts |
|---|---|---|---|---|---|---|
| 3000 | A/HH | Before | 1.84 rad | -1.52 rad | 2.1 dB | 0.88 to 0.96 |
| | | Independent | 0.002 rad | +0.001 rad | 0.20 dB | 0.88 to 0.98 |
| | A/HV | Before | 1.94 rad | -1.62 rad | 2.8 dB | 0.71 to 0.94 |
| | | Independent | 0.003 rad | -0.001 rad | 0.20 dB | 0.84 to 0.98 |
| | B/HH | Before | 1.49 rad | -0.25 rad | 2.3 dB | 0.80 to 0.94 |
| | | Independent | 0.003 rad | -0.001 rad | 0.32 dB | 0.94 to 0.98 |
| 7600 | A/HH | Before | 1.61 rad | -1.38 rad | 1.9 dB | 0.87 to 0.96 |
| | | Independent | 0.002 rad | +0.000 rad | 0.29 dB | 0.87 to 0.98 |
| | A/HV | Before | 1.71 rad | -1.49 rad | 4.0 dB | 0.59 to 0.91 |
| | | Independent | 0.002 rad | +0.002 rad | 1.03 dB | 0.75 to 0.98 |
| | B/HH | Before | 1.27 rad | -0.11 rad | 3.4 dB | 0.76 to 0.93 |
| | | Independent | 0.005 rad | +0.000 rad | 0.46 dB | 0.92 to 0.98 |

"Independent", only the ranges that were recorded completely, as one number for the swath.
"Amplitude" is that of the part of our image that is coherent with the RSLC:

| Channel | Coherence | Phase | Amplitude | Power |
|---|---|---|---|---|
| A/HH, lines 3000 / 7600 | 0.983 / 0.983 | -0.004 / -0.004 rad | -0.03 / -0.04 dB | +0.12 / +0.11 dB |
| A/HV | 0.979 / 0.979 | -0.003 / -0.003 rad | -0.17 / -0.18 dB | +0.01 / +0.00 dB |
| B/HH | 0.982 / 0.981 | -0.004 / -0.003 rad | -0.04 / -0.06 dB | +0.12 / +0.11 dB |

What each step does, lines 7600 to 7624:

| | A/HH | A/HV | B/HH |
|---|---|---|---|
| Phase, peak to peak: before | 1.61 rad | 1.71 rad | 1.27 rad |
| with pattern and calibration | 0.006 rad | 0.005 rad | 0.020 rad |
| with interference removed, too | 0.002 rad | 0.002 rad | 0.005 rad |
| Coherence of the whole strip: before | 0.745 | 0.641 | 0.805 |
| with pattern and calibration | 0.930 | 0.806 | 0.877 |
| with interference removed, too | 0.958 | 0.958 | 0.967 |

- **The antenna pattern was the cause of the curves of phase and power.** It takes the
  phase from 1.3 to 1.7 rad peak to peak down to 0.02 rad or less, in both bands and
  polarisations. The constant, +1.05 rad in the harbour, goes as well, so there is no
  absolute offset left either.
- **Interference was the main cause of the loss of coherence**, above all in HV.
- The lowest coherence in the "Independent" rows is in the first part, 886 to 906 km,
  and comes only from pixels that were not fully recorded. Where they are, it is 0.97 to
  0.98 from the first sample on.
- With orbit, attitude, centroid and delay from the RSLC instead, all else being equal,
  the image is the same to 1e-4 where fully recorded: the RSLC contains the same orbit and
  attitude.

### With the present defaults

The tables on this page were made with an interpolation by 32 taps, on the CPU, and the strips
in blocks of 1024 pixels. The program with these options still gives the same images: to
5e-6 rad in the harbour, and to 5e-5 rms or better in the strips of A/HH and B/HH, lines 3000.
With the present defaults, `2x6` and blocks of 512, "Independent" becomes:

| | Along track | Slant range | Coherence | Phase | Power |
|---|---|---|---|---|---|
| Harbour, A/HH | +0.012 m | +0.024 m | 0.990 | -0.006 rad | +0.09 dB |
| Harbour, A/HV | +0.010 m | +0.023 m | 0.973 | -0.005 rad | +0.14 dB |
| Harbour, B/HH | +0.016 m | +0.038 m | 0.986 | -0.005 rad | +0.12 dB |

| Lines 3000 to 3024 | Phase, peak to peak | Power, peak to peak | Coherence of the parts | Fully recorded ranges: coherence, phase, power |
|---|---|---|---|---|
| A/HH | 0.002 rad | 0.07 dB | 0.90 to 0.98 | 0.983, -0.004 rad, +0.11 dB |
| A/HV | 0.004 rad | 0.55 dB | 0.81 to 0.98 | 0.979, -0.003 rad, +0.01 dB |
| B/HH | 0.002 rad | 0.07 dB | 0.98 to 0.98 | 0.982, -0.004 rad, +0.12 dB |

**Only pixels that were recorded partly differ visibly**, all in the first part. A kernel of 6
fine samples can use echoes closer to the edge of the receive window than one of 32 taps.
For pixels with a coverage above about 0.4 this is a gain: at samples 760 to 780 of A/HH, with a
coverage of 0.4 to 0.8, the coherence is 0.90 to 0.98 instead of 0.58 to 0.93. Next to them, pixels
with a coverage of almost 0 now hold something, made from a few pulses and too bright. These
raise the power of A/HV by 0.4 dB in that part, and lower its coherence from 0.84 to 0.81.
`--min-coverage` removes them.

### With a delay for each pixel

The tables above were made while echoes were looked up with the atmospheric delay of the middle of the
block. With that of each pixel, the offset in range over land is gone, and all else is the same:

| | Along track | Slant range | Coherence | Phase | Power |
|---|---|---|---|---|---|
| Harbour, A/HH, before | +0.012 m | +0.024 m | 0.990 | -0.006 rad | +0.09 dB |
| ... now | +0.012 m | +0.002 m | 0.990 | -0.004 rad | +0.09 dB |
| Harbour, A/HV, before | +0.010 m | +0.023 m | 0.973 | -0.005 rad | +0.14 dB |
| ... now | +0.009 m | +0.001 m | 0.973 | -0.004 rad | +0.14 dB |
| Lines 3000 to 3024, A/HH, before | +0.003 m | +0.005 m | 0.963 | -0.004 rad | +0.11 dB |
| ... now | +0.002 m | -0.000 m | 0.963 | -0.004 rad | +0.11 dB |

In the strip no part changes by more than 0.0002 in coherence, 0.001 rad or 0.01 dB. (The coherence is that of
all pixels, including those recorded only partly.)

A larger area of sea, lines 5000 to 5256 and samples 1000 to 17384 (4.2 million pixels, A/HH,
on lavapipe): coherence 0.982, phase -0.003 rad, power +0.11 dB, offsets -0.001 m and
+0.005 m. Without the corrections the coherence was 0.924.

### Position

"Pixels" correlates complex pixels. A pixel is 4.45 m along track by 6.25 m in range.
± is the standard deviation over chips of 128 x 128 pixels.

| Harbour, lines 7000 to 7512 | | Along track | Slant range | Coherence | Phase | Power |
|---|---|---|---|---|---|---|
| A/HH | Before | +0.039 ± 0.018 m | +0.024 ± 0.017 m | 0.981 | +1.075 rad | -19.6 dB |
| | Independent | +0.012 ± 0.011 m | +0.024 ± 0.016 m | 0.990 | -0.006 rad | +0.09 dB |
| A/HV | Before | +0.041 ± 0.020 m | +0.040 ± 0.037 m | 0.906 | -2.064 rad | -20.0 dB |
| | Independent | +0.010 ± 0.009 m | +0.023 ± 0.014 m | 0.973 | -0.005 rad | +0.14 dB |
| B/HH | Before | +0.040 ± 0.026 m | +0.077 ± 0.087 m | 0.954 | | |
| | Independent | +0.016 ± 0.013 m | +0.037 ± 0.077 m | 0.986 | -0.005 rad | +0.12 dB |

Over the sea, in the strips above, the offsets in A are 0.003 to 0.007 m along track and
0.009 to 0.012 m in range.

Over land there was an offset of 0.04 m along track that the sea did not show. **Most of it was
the antenna pattern**: a target drifts through the elevation pattern while it is in the
beam, so the pattern puts a phase ramp on the aperture. With the pattern alone 0.017 m
remain, with everything 0.012 m, 0.3 % of a pixel. This rest is not explained. It is
not a matter of heights: 20 m more move the image by -0.048 m, or 2.4 mm per metre, but the rest
varies by only -0.24 ± 0.11 mm per metre within the patch.

### Impulse response

Bright, compact targets in the harbour, this image / RSLC. They are ships and buildings, not
corner reflectors, so their widths are not the resolution of the system. That both
images show the same response is the point.

| Line, sample | Along, -3 dB | Range, -3 dB | Along PSLR | Range PSLR | Phase | Power |
|---|---|---|---|---|---|---|
| 7171, 24550 | 5.82 / 5.80 m | 7.21 / 7.15 m | -10.8 / -10.7 dB | -12.2 / -11.8 dB | -0.009 rad | +0.02 dB |
| 7130, 24526 | 6.23 / 6.22 m | 7.61 / 7.53 m | -17.7 / -17.6 dB | -14.9 / -14.9 dB | -0.019 rad | +0.04 dB |
| 7061, 24562 | 4.59 / 4.59 m | 7.05 / 7.00 m | -4.3 / -4.3 dB | -7.6 / -7.5 dB | -0.005 rad | +0.01 dB |
| 7179, 24608 | 4.64 / 4.63 m | 7.75 / 7.71 m | -6.4 / -6.4 dB | -17.7 / -17.0 dB | -0.004 rad | +0.03 dB |
| 7465, 24634 | 5.41 / 5.38 m | 7.26 / 7.25 m | -10.3 / -10.2 dB | -10.0 / -10.1 dB | -0.021 rad | +0.01 dB |

Ships on the sea, 160 x 160 pixels around each, A/HH:

| Line, sample | Slant range | Coherence before | Independent | Along, -3 dB | Range, -3 dB | Along PSLR | Range PSLR |
|---|---|---|---|---|---|---|---|
| 6371, 7638 | 932 km | 0.975 | 0.990 | 6.79 / 6.80 m | 7.64 / 7.62 m | -4.9 / -4.8 dB | -10.1 / -10.0 dB |
| 6037, 11655 | 957 km | 0.984 | 0.995 | 8.61 / 8.66 m | 8.26 / 8.30 m | -4.5 / -4.5 dB | -16.5 / -16.7 dB |
| 3490, 12514 | 962 km | 0.989 | 0.997 | 10.93 / 11.01 m | 8.11 / 8.12 m | -4.5 / -4.5 dB | -9.7 / -9.6 dB |

For a point, theory gives 0.886 x 6 m x 0.895 (speed on the ground over that in
orbit) = 4.8 m along track. In range it gives 0.886 x 7.49 m = 6.64 m without a
window; the first target has 6.63 m then, and 7.13 m with the Kaiser window, before
interference is removed.

### Position, forecast orbit of the L0B

On a radar grid the orbit nearly cancels, since it also places the pixels: +0.070 m
along track, +0.023 m in range, coherence 0.979. On the *geographic* grid it matters.
The forecast orbit is 20.3 m ahead of the medium-precision one, 2.8 m to the
right and 11.2 m below it, and the image moves accordingly:

| | East | North |
|---|---|---|
| Measured (correlation of magnitudes) | -13.6 m | +15.1 m |
| Predicted from the two orbits | -14.1 m | +14.5 m |

A product for mapping therefore needs an orbit file. With `MOE`, and without
any RSLC, the geographic image is the same to 1e-6 as with orbit, attitude and centroid
from the RSLC.

### Phase

The RSLC carries `exp(-j 4π r / λ)` with `r` the range of the *grid*; focus.py
(`get_range_deramp`) says so, and `focus --radar-grid` applies it.

**`differentialPhase` is subtracted**: the RSLC is our image times `exp(-j phase)`, -167°
for HV. With the pattern corrected, the other sign would leave 0.45 rad (26°); this one
leaves 0.003 rad.

The phase is sensitive to heights through the delay in the troposphere: one metre is
0.025 rad. An image of the sea made with a height of 30 instead of 26.5 m was off by
0.09 rad.

### Amplitude

Pixels are the square root of beta nought, as in the RSLC. The scale factor in `EXT_CAL` is
tied to how isce3 normalises (`prep_rangecomp` in focus.py), which `focus` follows. At
first our power was 1.2 dB too high: the range filter with a Kaiser taper was not
normalised in the same way as isce3's. This was found by running isce3's own functions
on 16 x 300 pixels. They reproduce the RSLC there (coherence 1.00000, 0.0005 rad,
0.003 dB). What remains, +0.1 dB of power in
HH, is mostly incoherent: the coherent part of the amplitude is within 0.06 dB, over land
even 0.003 dB.

### GPU against CPU

Vulkan `f32` on lavapipe against the CPU in `f64`, both with `2x6`, with all corrections. The
limits are for pixels above -20 dB of the peak:

| | Pixels above -20 dB | Phase, at most | Magnitude, at most | rms |
|---|---|---|---|---|
| Limit | | 5e-3 rad | 1e-3 | |
| Harbour, A/HH | 413 | 5.4e-4 rad | 4.5e-4 | 1.1e-4 |
| Harbour, A/HV | 3274 | 5.8e-4 rad | 5.0e-4 | 9.9e-5 |
| Whole swath, lines 3000 to 3024, A/HH | 11684 | 6.7e-4 rad | 7.0e-4 | 9.6e-5 |
| Sea, 64 x 512 pixels at line 5000, sample 8000 | 29270 | 1.4e-3 rad | **1.04e-3** | 1.6e-4 |
| The same without corrections | 29149 | 1.3e-3 rad | **1.06e-3** | 1.6e-4 |

In the patch of sea, where nearly all pixels are above -20 dB, one pixel in 29000 is slightly
beyond the limit in magnitude, with the corrections and without. So they make no difference
between the backends, as they should not. Without corrections and with 32 taps, the
harbour had 5.6e-4 rad and 4.0e-4 on the radar grid, 4.2e-4 rad and 2.9e-4 on the
geographic one.

### Speed

See [performance.md](performance.md), also for what the corrections cost: 0.6 s for the harbour.

## What real data required

Each line is the harbour patch with one setting changed, before the corrections above.

| Change | Along track | Range | Coherence |
|---|---|---|---|
| None | +0.04 m | +0.02 m | 0.981 |
| `--timing stop-and-go` | -23.4 m | +0.02 m | 0.03 |
| `--range-delay none` | +0.84 m | +51.97 m | 0.02 |
| `--troposphere off` | +0.09 m | +3.29 m | 0.64 |
| `--doppler 0` | unreliable | unreliable | 0.37 |
| `--doppler attitude` (attitude of the L0B) | +0.03 m | +0.03 m | 0.975 |
| `--range-window none` | +0.04 m | +0.02 m | 0.970 |
| `--balance intervals` | +0.04 m | +0.02 m | 0.981 |
| `--balance none` | +0.04 m | +0.02 m | 0.980 |

- **Exact timing.** The shift is the expected one: half the way flown in 6.9 ms.
- **Range delay.** -53.24 m. It does not come out of the internal calibration, but was
  measured on corner reflectors in Oklahoma (`EXT_CAL`, `commonDelay` in the RSLC). It
  refers to the first sample of the replica as the start of the pulse. This crate centres
  the pulse, which differs by 1.25 m, so with a calibration value the axis follows isce3.
- **Troposphere.** isce3's `tsx` model, 2.3 m at the zenith. The RSLC contains it.
- **The beam does not point to zero Doppler**, but to about 950 Hz (A) or 1010 Hz (B):
  the antenna's azimuth beam is 0.9° off. isce3 has this number in its default
  configuration (`azimuth_boresight_deg`), and the measured patterns confirm it; see
  [ancillary.md](ancillary.md). With the attitude it gives the table in the RSLC. The
  aperture of a pixel lies about 2.3 s before its zero-Doppler time.
- **Beam and window.** The RSLC is focused to 6 m along track without a window, and
  in range with a replica tapered by a Kaiser window of 1.6.
- **Pulse intervals and gaps.** The default is now `resampled`, which estimates regular pulses without gaps: 0.9994 in
  coherence here ([gaps.md](gaps.md)). Of the three ways to weight the recorded pulses, `gaps` is the best
  (harbour, A/HH; without the corrections above it hardly mattered):

  | `--balance` | Amplitude, coherent part | Difference from the RSLC, relative power | Coherence |
  |---|---|---|---|
  | `gaps` | +0.003 dB | -17.1 dB | 0.9901 |
  | `intervals` | -0.312 dB | -16.9 dB | 0.9897 |
  | `none` | -0.311 dB | -16.5 dB | 0.9888 |

  It restores the amplitude; the gain in coherence is small. In a simulation with gaps in a random place in
  most pulses the amplitude is 0.997 of the true one with compensation instead of 0.867
  (`tests/l0b.rs`).
- **The first 615 pulses are invalid**: `calType` 255 and no valid sub-swath, though
  the samples are not zero. 14 more pulses are for calibration.
- **`basebandPhaseCorrection`** is the constant 2.880 rad here, as the receive window
  never moves. Across a move it is right, too: [tokyo.md](tokyo.md#where-the-receive-window-moves).
- **The chirp is as expected.** An early correlation of only 0.955 with
  `chirpWaveform` came from `l0b_info`, which was off by 0.2 samples. It is 1.0000.

### Interference

The RSLC's metadata names the method: "tone-rank", with blocks of 512 pulses and 1024
samples, after removal of the calibration tone. `--rfi on` does the same (`src/rfi.rs`,
after `isce3/signal/rfi_tone_rank.py`): in each block, spectral bins with a
power beyond what 0.05 % of undisturbed ones have are replaced from the pulses before and
after. This is not the eigenvalue method (ST-EVD) that isce3 also has.

Checks against the RSLC's own record of what it found (`metadata/RFI`, 30 x 52 blocks
in A, 30 x 14 in B): mean power, ratio of interference and share of pulses hit agree to
4e-5 or better in all but the outermost blocks in range.

**The outermost blocks differ because of a defect in isce3.** Blocks at the edges of the
swath are only partly filled, and isce3 leaves in the rest what the previous block of
pulses had there. Ours is zero. In the first block of pulses, where nothing was left
over, both agree to 5e-7. This concerns the first 512 and the last 1000 or so raw
samples. At near range it does not show in the image; in the last 256 fully recorded
samples of A the coherence is lower than elsewhere (0.94 HH, 0.95 HV), which may or may not
be this.

Strong targets are not harmed here: see "Impulse response", the ships in particular. Much
stronger ones are, see [tokyo.md](tokyo.md#interference).

## Coverage

A pixel is fully focused if it was recorded throughout the processed beam. Lines of
the RSLC grid (1520 per second, line 0 at 20:28:46):

| Sample | Slant range | Fully focused here | RSLC, from line |
|---|---|---|---|
| 900 | 889.9 km | 1150 to 8769 | 1152 |
| 13000 | 965.5 km | 1600 to 8874 | 1601 |
| 25800 | 1045.4 km | 2067 to 8974 | 2067 |

An earlier version of this table had 22 to 24 lines of difference. That was a mistake:
its limits were taken from `.coverage`, which has whole percent, so that 99.5 % counts as
100. The program's own summary (`fully_focused`) is exact. The 0 to 2 lines that remain are due
to isce3's approximate length of the aperture (`get_sar_duration`), which is up to 2.2
lines more on each side.

Sample 600 is never fully focused here. The RSLC goes on after line 9000 with the next L0B
granule. The fully focused part of this file is thus about 4.6 to 5 s of 8 s.

`.coverage` has the share for each pixel, and `--min-coverage` blanks those below a
limit.

## Corner reflectors

None of the reflectors in NISAR's files (versions 004 to 008) is in this scene, or
within 6000 km of it. `nisar-bp reflectors` measures position errors and impulse responses
of those in an image; [ancillary.md](ancillary.md) lists the sites. On simulated echoes with a
survey a year old the error is 1 mm, and a survey that is wrong by 2 m is found out
(`tests/l0b.rs`). Tides of the solid Earth and the ionosphere are allowed for only
if asked (`--tide`, `--tec`); at L band the latter can be metres.

## Open

Resolved since: filling the gaps ([gaps.md](gaps.md)) brought the coherence to 0.998 to 0.999, the HV amplitude over the sea to
within 0.01 dB, and the 0.012 m along track over land, which were unexplained, to 0.004 m. The reasons,
in [tokyo.md](tokyo.md#why-the-coherence-is-098-and-not-1):

- A coherence of 0.98 instead of 1. isce3 resamples the pulses to a uniform interval (`BLU`) and fills
  the gaps thereby, while we back-projected the pulses as they are. From pulse times and gaps
  alone this predicts 0.990 for clutter and 0.971 for receiver noise.
- In HV over the sea the coherent part of our amplitude is up to 0.3 dB below the RSLC's. HV over the
  sea is largely noise, for which the same calculation gives -0.4 dB, against -0.1 dB for clutter.

Not verified:

- **Absolute position and radiometry** of this scene. All calibration values are taken over
  from NISAR. [reflectors.md](reflectors.md) has corner reflectors in another one.
- VV and VH, which this acquisition does not have. VV is in [reflectors.md](reflectors.md#second-site-oklahoma).
- Changes of the pulse mode within an aperture; right-looking passes; a bandwidth of 80 MHz.
  [tokyo.md](tokyo.md) covers 40 MHz and moves of the receive window, [reflectors.md](reflectors.md)
  a descending pass and one in quad-pol.
- Terrain of high relief. The island is low; one patch at Mount Fuji is in [tokyo.md](tokyo.md).

Missing for a full product:

- Apertures that span several L0B granules.
- Ionosphere: only on request ([ionosphere.md](ionosphere.md)). The RSLC does not correct it either.
- Tides of the solid Earth.

## Pictures

Without the corrections, in `/data/out/run/`, not in the repository: `geo_harbour.png` (map projection, north
up), `harbour.png`, `harbour_hv.png`, `harbour_b.png` (radar grid), `ship1.png` to
`ship3.png`, `zerodop.png` (wrong centroid). Next to each is the complex image and a
text file with all parameters. The runs with corrections are
in `/data/out/cal/`, those with the present defaults in `/data/out/merged/`.
