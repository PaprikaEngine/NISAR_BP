# Focusing real NISAR data

`nisar-bp focus` applied to an L0B product, compared with the official RSLC product
of the same pass. **The data focus**: over land, the image agrees with the RSLC to
0.04 m, with a coherence of 0.98. Not reproduced are the RSLC's absolute phase and
power, which vary with range, and its suppression of interference; see "Open".

- L0B: `NISAR_L0_PR_RRSD_038_024_A_148S_20261212T202843_20261212T202851_P05036_F_J_001.h5`
- RSLC: `NISAR_L1_PR_RSLC_038_024_A_017_2005_DHDH_M_20261212T202846_20261212T202902_P05036_N_P_J_001.h5`
- Terrain: Copernicus GLO-30 plus the EGM2008 geoid (`/data/out/dem/`)
- "isce3" is commit `eb8eaf6e` of <https://github.com/isce-framework/isce3>; the
  product was made with 0.25.21. "focus.py" is `nisar/workflows/focus.py` there.

One acquisition was studied: 8 s, frequencies A (20 MHz) and B (5 MHz), HH and HV,
ascending, looking left. The scene is mostly sea, with Tanegashima at far range.

## Use

```sh
# On the grid of the RSLC: lines, samples
nisar-bp focus --input L0B.h5 --rslc RSLC.h5 --radar-grid 7000:7512,24400:24912 \
    --dem dem.tif --geoid geoid.tif --output harbour
nisar-bp compare --image harbour --rslc RSLC.h5

# In latitude and longitude
nisar-bp focus --input L0B.h5 --rslc RSLC.h5 --box 30.715,130.975,30.745,131.01 \
    --spacing 0.00005 --dem dem.tif --geoid geoid.tif --output geo
```

The outputs are `.c64` (complex `f32`), `.coverage`, `.txt` (parameters) and `.png`. While
it runs there is also `.progress`; `--resume` goes on with such an image.
Without `--rslc` the orbit and attitude in the L0B product are used, and the range
delay, which that product does not contain, is missing: +52 m in range here.

## Result

All runs use the defaults, which are the RSLC's own parameters as found in isce3 and
in the product, fixed before the first image was made. Nothing was fitted.

### Position, orbit of the RSLC

"Pixels" correlates complex pixels. A pixel is 4.45 m along track by 6.25 m in range.
± is the standard deviation over chips of 128 x 128 pixels (64 x 64 for the swath).

| Patch | Along track | Slant range | Coherence |
|---|---|---|---|
| Harbour, A/HH | +0.039 ± 0.018 m | +0.024 ± 0.017 m | 0.981 |
| Harbour, A/HV | +0.041 ± 0.020 m | +0.040 ± 0.037 m | 0.906 |
| Harbour, B/HH | +0.040 ± 0.026 m | +0.077 ± 0.087 m | 0.954 |
| Swath of 64 lines, A/HH | +0.008 ± 0.024 m | +0.014 ± 0.034 m | see below |
| Ship at 932 km | -0.009 m | -0.006 m | 0.975 |
| Ship at 957 km | +0.007 m | +0.001 m | 0.984 |
| Ship at 962 km | -0.008 m | +0.005 m | 0.989 |

This is agreement with the RSLC, not absolute accuracy: no surveyed target was used.

### Position, forecast orbit of the L0B

On a radar grid the orbit nearly cancels, since it also places the pixels: +0.070 m
along track, +0.023 m in range, coherence 0.979. On the *geographic* grid it matters.
The forecast orbit is 20.3 m ahead of the RSLC's medium-precision one, 2.8 m to the
right and 11.2 m below it, and the image moves accordingly:

| | East | North |
|---|---|---|
| Measured (correlation of magnitudes) | -13.6 m | +15.1 m |
| Predicted from the two orbits | -14.1 m | +14.5 m |

A product for mapping therefore needs a better orbit than that in the L0B.

### Impulse response

Bright, compact targets, this image / RSLC. They are ships and buildings, not
corner reflectors, so their widths are not the resolution of the system. That both
images show the same response is the point.

| Line, sample | Along, -3 dB | Range, -3 dB | Along PSLR | Range PSLR |
|---|---|---|---|---|
| 7171, 24550 | 5.80 / 5.80 m | 7.13 / 7.15 m | -10.9 / -10.7 dB | -12.2 / -11.8 dB |
| 7130, 24526 | 6.22 / 6.22 m | 7.51 / 7.53 m | -17.8 / -17.6 dB | -15.0 / -14.9 dB |
| 7061, 24562 | 4.59 / 4.59 m | 6.96 / 7.00 m | -4.4 / -4.3 dB | -7.5 / -7.5 dB |
| 6371, 7638 (ship) | 6.75 / 6.80 m | 7.55 / 7.62 m | -5.0 / -4.8 dB | -10.1 / -10.0 dB |

For a point, theory gives 0.886 x 6 m x 0.895 (speed on the ground over that in
orbit) = 4.8 m along track. In range it gives 0.886 x 7.49 m = 6.64 m without a
window; the first target has 6.63 m then, and 7.13 m with the Kaiser window.

### Phase

The RSLC carries `exp(-j 4π r / λ)` with `r` the range of the *grid*; focus.py
(`get_range_deramp`) says so, and `focus --radar-grid` applies it. What remains,
ours minus RSLC, is smooth. Within the harbour patch: mean +1.054 rad, -0.10 rad
from near to far range, +0.01 rad along track, and 0.004 rad of scatter between cells
of 64 x 64 pixels. Across the swath it is not constant:

| Slant range, km | 896 | 921 | 940 | 966 | 992 | 1017 | 1037 |
|---|---|---|---|---|---|---|---|
| A/HH phase, rad | 2.79 | 2.15 | 2.68 | 2.58 | 2.05 | 1.66 | 1.08 |
| A/HH power, dB | -17.8 | -17.9 | -17.9 | -18.5 | -18.4 | -20.0 | -19.5 |
| A/HH coherence | 0.966 | 0.951 | 0.956 | 0.938 | 0.914 | 0.885 | 0.976 |
| A/HV minus A/HH phase, rad | -3.03 | -3.09 | -3.10 | 3.10 | 3.14 | 3.13 | 3.14 |

The absolute power means nothing, as our images are not calibrated; its variation
over 3 dB does.

- The phase is that of range, not time: 1.6 s earlier it is the same to 0.04 rad, and
  the power to 0.6 dB.
- HH and HV have the same curve to about 0.1 rad.
- **Likely cause: the antenna pattern.** focus.py divides the compressed pulses by
  the *complex* two-way elevation pattern; we do not. The pattern comes from a file
  that is not public with the product, and the product's own
  `elevationAntennaPattern` is 1 everywhere. So this could not be checked. Range
  spreading, which the RSLC also corrects, is only 1.4 dB over the swath.

### GPU against CPU

Vulkan `f32` on lavapipe against the CPU in `f64`, on two real patches:

| | Harbour, radar | Harbour, geographic | Limit |
|---|---|---|---|
| Largest phase difference above -20 dB of the peak | 5.6e-4 rad | 4.2e-4 rad | 5e-3 |
| Largest relative magnitude difference, same pixels | 4.0e-4 | 2.9e-4 | 1e-3 |
| Largest phase difference above -40 dB | 2.0e-3 rad | 2.4e-3 rad | |

### Speed

See [performance.md](performance.md). The figures on this page were made with the
interpolation by 32 taps, the default at that time. With the present default, `2x6`, the
comparison with the RSLC gives the same coherence, phase and offsets in the harbour.

## What real data required

Each line is the harbour patch with one setting changed.

| Change | Along track | Range | Coherence |
|---|---|---|---|
| None | +0.04 m | +0.02 m | 0.981 |
| `--timing stop-and-go` | -23.4 m | +0.02 m | 0.03 |
| `--range-delay none` | +0.84 m | +51.97 m | 0.02 |
| `--troposphere off` | +0.09 m | +3.29 m | 0.64 |
| `--doppler 0` | unreliable | unreliable | 0.37 |
| `--doppler attitude` | +0.03 m | +0.03 m | 0.975 |
| `--range-window none` | +0.04 m | +0.02 m | 0.970 |
| `--balance intervals` | +0.04 m | +0.02 m | 0.981 |
| `--balance none` | +0.04 m | +0.02 m | 0.980 |

- **Exact timing.** The shift is the expected one: half the way flown in 6.9 ms.
- **Range delay.** `commonDelay` in the RSLC, -53.24 m. It refers to the first sample
  of the replica as the start of the pulse. This crate centres the pulse, which
  differs by 1.25 m, so with a calibration value the axis follows isce3.
- **Troposphere.** isce3's `tsx` model, 2.3 m at the zenith. The RSLC contains it.
- **The beam does not point to zero Doppler**, but to about 950 Hz (A) or 1010 Hz (B):
  the antenna's azimuth beam is 0.9° off (`azimuth_boresight_deg`,
  `share/nisar/defaults/focus.yaml`). The L0B does not say so. Attitude plus this angle
  is nearly as good as the table in the RSLC. The aperture of a pixel lies about
  2.3 s before its zero-Doppler time.
- **Beam and window.** The RSLC is focused to 6 m along track without a window, and
  in range with a replica tapered by a Kaiser window of 1.6.
- **Pulse intervals and gaps.** Weighting pulses hardly matters here: coherence does
  not tell the three settings apart, and by the residual power the simpler
  `intervals` is even 0.1 dB better than the default `gaps`. The default restores the
  amplitude, 0.3 dB here. In a simulation with gaps in a random place in most pulses
  it is 0.997 of the true one instead of 0.867 (`tests/l0b.rs`).
- **The first 615 pulses are invalid**: `calType` 255 and no valid sub-swath, though
  the samples are not zero. 14 more pulses are for calibration.
- **`basebandPhaseCorrection`** is the constant 2.880 rad here, as the receive window
  never moves. How it acts across a move remains untested.
- **The chirp is as expected.** An early correlation of only 0.955 with
  `chirpWaveform` came from `l0b_info`, which was off by 0.2 samples. It is 1.0000.

### Interference

Coherence falls to 0.87 in HH and 0.63 in HV over the sea. The RSLC was cleaned of
the calibration tone and of interference; `focus` does neither. Test: range
frequencies at which our power exceeds the RSLC's by over 1.5 dB, chosen on 24 lines,
were removed, and the coherence measured on 24 *other* lines:

| | Frequencies removed | Coherence before | after |
|---|---|---|---|
| A/HH, 8 ranges | 1 to 10 % | 0.88 to 0.97 | 0.93 to 0.97 |
| A/HV, 8 ranges | 8 to 17 % | 0.67 to 0.86 | 0.91 to 0.95 |

So most of the loss is narrow-band power that only our image has. In HV it is 20 to
110 % of the signal. The lines most obvious in the raw data (0, 4.12 and 9.88 MHz) are
only a part of it. The remaining loss is not explained.

## Coverage

A pixel is fully focused if it was recorded throughout the processed beam. Lines of
the RSLC grid (1520 per second, line 0 at 20:28:46):

| Sample | Slant range | Fully focused here | RSLC, from line |
|---|---|---|---|
| 900 | 889.9 km | 1130 to 8788 | 1152 |
| 13000 | 965.5 km | 1578 to 8895 | 1602 |
| 25800 | 1045.4 km | 2043 to 8997 | 2067 |

The 22 to 24 lines (0.015 s) of difference are not explained. Sample 600 is never
fully focused here. The RSLC goes on after line 9000 with the next L0B granule. The
fully focused part of this file is thus about 4.6 to 5 s of 8 s.

`.coverage` has the share for each pixel, and `--min-coverage` blanks those below a
limit.

## Open

Unexplained:

- The constant phase, +1.05 rad in the harbour in HH.
- The 0.04 m along track over land, seen in both polarisations and both frequencies,
  but not on ships. It is twice the scatter between chips.
- In B/HH the phase across the swath has another shape than in A/HH: the difference
  goes from -1.0 to +0.5 rad.
- The sign of `differentialPhase` for HV (-2.915 rad). HV minus HH is about 3.14 rad,
  which leaves 0.23 rad with either sign.

Not verified:

- The antenna pattern as the cause of the phase and power curves.
- Absolute position, and radiometry. Point responses on corner reflectors.
- Changes of the receive window or pulse mode within an aperture; right-looking or
  descending passes; bandwidths of 40 and 80 MHz; other acquisitions.
- Terrain of high relief. The island is low.

Missing for a full product:

- Removal of interference and of the calibration tone.
- Correction of the antenna pattern, and radiometric and phase calibration.
- Apertures that span several L0B granules.
- Orbit files other than those within the L0B and RSLC products.
- Ionosphere. The RSLC does not correct it either.

## Pictures

In `/data/out/run/`, not in the repository: `geo_harbour.png` (map projection, north
up), `harbour.png`, `harbour_hv.png`, `harbour_b.png` (radar grid), `ship1.png` to
`ship3.png`, `zerodop.png` (wrong centroid). Next to each is the complex image and a
text file with all parameters.
