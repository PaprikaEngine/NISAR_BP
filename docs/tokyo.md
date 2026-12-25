# A second acquisition: Tokyo, 40 MHz

What `focus` does with a product that differs from the one it was developed on
([real-data.md](real-data.md), "Tanegashima" below): twice the bandwidth, ten times as long,
a receive window that moves, a city, and strong interference.

`NISAR_L0_PR_RRSD_037_139_A_156S_20261208T195623_20261208T195739_P05036_F_J_001.h5`,
24.2 GB, ascending, left-looking, 8 December 2026.

The first study had no RSLC of this pass: it checked position against the public browse image
and OpenStreetMap, and phase only by consistency. The product has since become available,
`NISAR_L1_PR_RSLC_037_139_A_019_4005_DHDH_A_20261208T195626_20261208T195651_P05036_N_P_J_001.h5`,
and "Against the official RSLC" below is the comparison. **What the first study found holds.**
Sections without a remark are as they were.

## Result

It focuses, with ancillary files only (`MOE`, `NRP`, `EXT_CAL_05`, `ANTPAT`, `INT_CAL_04`), and
**the complex image agrees with the official RSLC**: over the city to 0.002 m, 0.004 rad and
0.23 dB, with a coherence of 0.98. Position and phase are as good as at 20 MHz; the coherence is
lower by 0.01 and the power higher by 0.1 dB, most of which follows from how each processor
treats gaps.

**Since then gaps are filled as isce3 does, and the coherence is 0.999**, everywhere closer to the RSLC than below:
[gaps.md](gaps.md) has the tables. Unless stated otherwise the numbers on this page are from before, which
`--balance gaps` still gives.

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
the L0B names in its own run configuration. The RSLC of this pass used the same files and the same
delay; see below.

## Against the official RSLC

Nothing is taken from the RSLC but the places of its pixels, and nothing was fitted to it. All
corrections are on, `--rfi on` included, as in the product. Scripts:
`/data/out/tokyo_rslc/analysis/`.

### How the RSLC was made

From its `metadata/processingInformation`, run configuration included:

| | RSLC | Ours |
|---|---|---|
| L0B, orbit, attitude | this file, `MOE_20261209T132336`, `NRP_20261210T024342` | the same |
| Calibration, patterns | `EXT_CAL_05`, `INT_CAL_04`, `ANTPAT_20231129` | the same |
| Range delay A, B | **-57.125 m**, -19.65 m | the same |
| Phase of HV, scale factors | -2.9147 rad, those of `EXT_CAL_05` | the same |
| Doppler centroid | geometric, azimuth angle 0.9° | the same |
| Windows, resolution along track | Kaiser 1.6 in range, none along track; 6 m | the same |
| Processed bandwidth along track, range | 1263.7 Hz; 40 and 5 MHz | the same |
| Troposphere | `tsx`, for each pixel | the same, **now for each pixel too** |
| Interference | tone-rank, 512 x 1024, 0.0005; calibration tone removed | the same |
| Terrain | "Modified Copernicus for NISAR" 1.3, biquintic | Copernicus GLO-30 + EGM2008 |
| Pulses | regridded to a uniform interval (`BLU`), which fills gaps | **as they are**, weighted; the same as isce3 since |
| Range interpolation | Knab, 9 samples | 6 taps on a finer grid |
| Program | isce3 0.25.21, r05.03.5 | |

The delay at 40 MHz, open until now, is thus what the product uses. The configuration of the
Tanegashima product differs only in inputs, frame and dates. No setting of ours had to change.

### Result

Pixels recorded completely. ± is the standard deviation over chips. "Amplitude" is that of the part
coherent with the RSLC. The strips are 24 lines over the whole swath; no strip was
used for any choice. "Parts" are 8 equal parts in range.

| | Along | Range | Coherence | Phase | Power | Amplitude |
|---|---|---|---|---|---|---|
| City, A/HH, 1536 x 3072 | -0.002 ± 0.009 m | +0.001 ± 0.006 m | 0.980 | -0.004 rad | +0.23 dB | +0.06 dB |
| City, A/HV | -0.002 ± 0.007 m | +0.001 ± 0.005 m | 0.983 | -0.003 rad | +0.20 dB | +0.05 dB |
| City, B/HH, 1536 x 384 | +0.000 ± 0.008 m | +0.008 ± 0.032 m | 0.980 | -0.004 rad | +0.20 dB | +0.03 dB |
| City, B/HV | +0.001 ± 0.006 m | +0.015 ± 0.022 m | 0.984 | -0.004 rad | +0.17 dB | +0.03 dB |
| Window moves, A/HH, 1536 x 1536 | +0.003 ± 0.011 m | +0.003 ± 0.006 m | 0.940 | -0.003 rad | -0.10 dB | -0.64 dB |
| Window moves, A/HV | +0.005 ± 0.010 m | +0.003 ± 0.007 m | 0.918 | -0.003 rad | -0.43 dB | -1.17 dB |
| Strip, line 8000, A/HH | +0.001 m | +0.003 m | 0.971 | -0.004 rad | +0.16 dB | -0.10 dB |
| Strip, line 20000, A/HH | -0.001 m | +0.003 m | 0.970 | -0.002 rad | +0.21 dB | -0.06 dB |
| Strip, line 20000, A/HV | +0.001 m | +0.004 m | 0.977 | -0.002 rad | +0.19 dB | -0.02 dB |
| Strip, line 20000, B/HH | +0.008 m | +0.067 m | 0.972 | -0.002 rad | +0.19 dB | -0.07 dB |
| Strip, line 20000, B/HV | +0.001 m | +0.043 m | 0.978 | -0.003 rad | +0.17 dB | -0.02 dB |
| Strip, line 36000, A/HH | +0.001 m | +0.004 m | 0.975 | -0.003 rad | +0.22 dB | -0.01 dB |
| *Tanegashima, harbour, A/HH* | *+0.012 m* | *+0.002 m* | *0.990* | *-0.004 rad* | *+0.09 dB* | |
| *Tanegashima, strip, line 3000, A/HH* | *+0.002 m* | *-0.000 m* | *0.983* | *-0.004 rad* | *+0.11 dB* | *-0.03 dB* |

| Across the swath | Phase, peak to peak | Phase, slope | Power, peak to peak | Coherence of the parts |
|---|---|---|---|---|
| Line 8000, A/HH | 0.002 rad | +0.001 rad | 0.18 dB | 0.96 to 0.98 |
| Line 20000, A/HH | 0.008 rad | -0.004 rad | 0.43 dB | 0.80 to 0.98 |
| Line 20000, A/HV | 0.003 rad | -0.001 rad | 0.46 dB | 0.88 to 0.98 |
| Line 20000, B/HH | 0.009 rad | -0.004 rad | 0.55 dB | 0.77 to 0.98 |
| Line 20000, B/HV | 0.005 rad | -0.001 rad | 0.46 dB | 0.87 to 0.98 |
| Line 36000, A/HH | 0.004 rad | +0.002 rad | 0.09 dB | 0.97 to 0.98 |
| *Tanegashima, line 3000, A/HH* | *0.002 rad* | *+0.001 rad* | *0.07 dB* | *0.98, first part 0.89* |

Point-like targets in the city have the same responses. A/HV, this image / RSLC:

| Line, sample | Along, -3 dB | Range, -3 dB | Along PSLR | Range PSLR | Phase | Power |
|---|---|---|---|---|---|---|
| 34064, 7653 | 5.24 / 5.26 m | 3.74 / 3.75 m | -16.2 / -16.3 dB | -15.8 / -15.7 dB | -0.002 rad | +0.16 dB |
| 33174, 7913 | 5.23 / 5.25 m | 3.75 / 3.75 m | -17.6 / -17.8 dB | -16.7 / -16.8 dB | -0.003 rad | +0.15 dB |
| 33683, 7454 | 5.43 / 5.44 m | 3.57 / 3.58 m | -20.3 / -20.6 dB | -10.3 / -10.3 dB | +0.009 rad | +0.14 dB |
| 33096, 8248 | 5.25 / 5.27 m | 3.60 / 3.61 m | -17.7 / -17.9 dB | -13.6 / -13.3 dB | -0.003 rad | +0.12 dB |
| 34048, 8602 | 5.15 / 5.16 m | 3.54 / 3.55 m | -16.3 / -16.2 dB | -11.7 / -11.7 dB | -0.011 rad | +0.15 dB |

### Why the coherence is 0.98 and not 1

**Because of the gaps that transmitted pulses cut into the echoes.** Pulses are longer here than at
Tanegashima (32.7 against 20.6 µs), so more is cut: 7.2 instead of 5.0 % of all samples. isce3 fills
the gaps by interpolation between pulses; we leave them and restore the amplitude. A gap
sends a little of the energy of each scatterer along track, up to some 18 km.

`blu.py` and `kern.py` compute this from pulse times and gaps, isce3's formulas and an ideal antenna,
without any image:

| Predicted | Tokyo A | Tokyo B | Tanegashima A | B |
|---|---|---|---|---|
| Coherence of ours with isce3's, clutter | 0.986 | 0.987 | 0.990 | 0.990 |
| ... receiver noise | 0.959 | 0.961 | 0.971 | 0.970 |
| Amplitude of a point target, isce3 | -0.16 dB | -0.16 dB | -0.11 dB | -0.11 dB |
| ... ours | -0.06 dB | -0.07 dB | -0.04 dB | -0.05 dB |

| Energy sent beyond 30 lines, relative to the scatterer, Tokyo A | |
|---|---|
| Ours | -13.3 dB |
| isce3 | -17.9 dB |
| Difference of the two | -14.7 dB |

Applied to a map of the power in the RSLC, the last row predicts how far the images
differ, in 154 parts of the strips and the window patch (A/HH): the correlation with
what is measured is 0.99 (in dB), and the prediction is 1.7 dB too low, with a scatter of 1.0 dB. HV: 0.99,
2.6 dB too low.

- So **dark water near bright land has a low coherence** (0.80 at line 20000, samples 39000 to 41000 and beyond
  46000). There the RSLC, too, holds energy from the land: some 10 to 20 % of its power by
  the prediction.
- The patch where the window moves is such a place, dark with land behind it. That explains most of its
  lower coherence; the prediction is 3.2 dB too low there, more than elsewhere. Phase and position
  are as good as in other places, so the treatment of the move is right.
- The 5 % of the power that is too much is in part this energy. Of the +0.12 to +0.2 dB on point
  targets, 0.10 dB is predicted.
- **This was a weakness of ours, not of the RSLC.** Regridding brings the far sidelobes down
  by 4.6 dB by this calculation. It is done now, and the difference is gone but for 0.001 to 0.003 in coherence:
  [gaps.md](gaps.md). That confirms the explanation.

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
It comes with the delays in `EXT_CAL`. Which band is right cannot be told from this scene, and **the bands
must not be combined without aligning them**. Corner reflectors at Rosamond, on another pass, show B to
be the one that is far off there, and in Oklahoma, with the opposite sign ([reflectors.md](reflectors.md#band-b)).

**The RSLC of this pass has the same offset**, measured between its own images:

| | HH | HV |
|---|---|---|
| Tokyo, city | -7.18 ± 0.12 m | -7.38 ± 0.12 m |
| Tokyo, north | -7.44 ± 0.10 m | -7.31 ± 0.27 m |
| Yokohama | -7.18 ± 0.08 m | -7.22 ± 0.18 m |
| Far range | -8.85 ± 0.21 m | -8.84 ± 0.27 m |
| Tanegashima, for comparison | -18.19 ± 0.29 m | |

So it is not an error of ours. The arithmetic is: without the delays of `EXT_CAL`, A minus B is +30.3 m
at 40+5 MHz and +15.4 m at 20+5 MHz. The instrument thus changes the offset between its bands by
14.9 m (99 ns) from mode to mode, but `EXT_CAL_05` changes the delay of A by only 3.9 m and has one
value for 5 MHz, whatever A is. One value for B cannot fit both modes. The ionosphere is no
explanation: it puts A 0.1 to 0.2 m *further* than B ([ionosphere.md](ionosphere.md)). No document was found that gives the 99 ns or its cause,
nor the -1.6 m from near to far range.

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
  usable patches to tell (-0.08 ± 0.24 m).

**The RSLC has both offsets, of the same size** (`pol.py`: correlation of magnitudes in chips of 128 x 128
pixels, halves of the azimuth spectrum for the halves of the beam; ± standard error):

| Along track, A | Ours, city | RSLC, city | RSLC, north | Yokohama | Far range |
|---|---|---|---|---|---|
| HH minus HV | -0.178 ± 0.018 m | -0.183 ± 0.019 m | -0.205 ± 0.015 m | -0.149 ± 0.021 m | -0.161 ± 0.026 m |
| First minus second half, HH | +0.248 ± 0.032 m | +0.269 ± 0.033 m | +0.199 ± 0.023 m | +0.235 ± 0.025 m | -0.223 ± 0.046 m |
| ... HV | +0.252 ± 0.036 m | +0.236 ± 0.033 m | +0.190 ± 0.023 m | +0.238 ± 0.027 m | -0.251 ± 0.053 m |

"Far range" is lines 20000 to 21536. Of seven patches in A, one has no offset between HH and HV (lines 33000 to
34536 at mid swath, +0.01 ± 0.06 m, only 96 chips). In B, HH minus HV is -0.30 ± 0.06 m in ours and -0.33 ± 0.06 m in the RSLC. So these are in the
echoes, and neither processor removes them: isce3 corrects the pattern in elevation only, as we do. No error
of ours is behind them. That the azimuth pattern causes the offset between the halves
remains plausible and unproven; the cause of that between HH and HV is unknown.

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
| `--block 300` against 512, before | **7.2e-3 rad, 6.6e-3** | 2.1e-3 |
| ... without pattern and removal of interference | 7.0e-3 rad, 7.7e-3 | 2.2e-3 |
| ... and with `--troposphere off` | 7.7e-4 rad, 1.3e-3 | 7.7e-4 |
| ... and one Doppler and `--balance none` | 6.3e-4 rad, 3.6e-4 | 1.1e-4 |

- GPU and CPU are within the limits of 5e-3 rad and 1e-3.
- `2x6` is accurate at 40 MHz. The pattern costs more than at 20 MHz (2.3e-4 rms).
- **Images did depend on the division into blocks**, by more than the limit for GPU against CPU: echoes
  were looked up with one atmospheric delay per block, that of its middle. The delay falls by 24 mm for
  50 m of height, so this mattered most in mountains. The direction of the beam and the
  compensation of the pulse density were also those of the block.

**Fixed.** Delay, beam and density are now those of each pixel, in both backends
(`backproject_corrected`; the error in `f32` is derived in `src/bp_vulkan.rs`). A/HH, `--block 300`
against 512, above -20 dB of the peak:

| | Before | Now |
|---|---|---|
| City, 600 x 600, at most | 6.5e-3 rad, 6.7e-3 | 8.4e-4 rad, 5.3e-4 |
| ... rms | 3.1e-3 | 1.2e-4 |
| Slope of Mount Fuji, 600 x 600, at most | 0.65 rad, 0.57 | 5.4e-4 rad, 2.7e-4 |
| Slope of Mount Fuji against the RSLC: range | -0.24 ± 0.14 m | -0.000 ± 0.002 m |
| ... coherence | 0.973 | 0.977 |

The numbers for Fuji leave out 12 of 360000 pixels, in layover, where two places have the same range
and the search for the ground, which goes along a line from pixel to pixel, finds the other one
when it starts at the edge of a block. These still depend on the blocks.

GPU against CPU is as before: 2.9e-4 rad and 3.4e-4 at most in the city.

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

**The official RSLC has the same flaw**, to the same degree (`yard_rslc_on_off.png`; 512 x 768 pixels, regions
chosen on the image without removal):

| | RSLC | Ours, on | Ours, off |
|---|---|---|---|
| The yard (brightest 2 %), power | 27.1 dB | 27.2 dB | 28.5 dB |
| ... coherence with the RSLC | | 0.9995 | 0.981 |
| Water (darkest 10 %), power | -6.0 dB | -5.6 dB | -8.4 dB |
| Whole patch, coherence with the RSLC | | 0.995 | 0.964 |

**Our detection is that of the product.** Its `metadata/RFI` gives, for blocks of pulses and range,
mean power, ratio of interference and share of pulses hit. In all blocks but the last of the pulses and
the outermost in range, ours agree to 1.1e-5, 1.5e-5 and one pulse of 512. The last block of pulses
differs because isce3 ends it where the RSLC ends; the outermost in range because of the defect
of isce3 described in [real-data.md](real-data.md#interference).

isce3 has no safeguard that we lack: `rfi_tone_rank.py` at the commit studied has thresholds, a
limit for the length of gaps and a mode that only detects, and nothing that tells a bright
echo from interference. **So the default stays `--rfi off`, and the method stays as it is.** Use
`--rfi on` to reproduce the product, and where there is interference; `--rfi off --caltone on` gives the
better image of the yard. (The pictures of the first study were made without `--caltone on`; at the yard
it changed nothing measurable.)

## The blobs on the river

Rows of blobs with fringes over water, best seen on the Sumida river in `tokyo_quicklook.png`. **They are far
sidelobes along track of one very bright target, caused by the gaps.** The RSLC has them too, weaker and
narrower.

- The target is at line 34108, sample 7439 of the RSLC, 54 dB, 2.5 to 4.2 km from the blobs. The intervals
  between pulses repeat after 173 pulses, 90.6 ms, and so do the gaps at one range. That is a row of copies along
  track, 160 m or 36 lines apart, as observed.
- `blobs.py` predicts them from pulse times and gaps of the L0B alone, both for our sum and for isce3's
  regridding. Places, slant, spacing and width agree, and so does what regridding leaves: only the
  far-range end of each blob (`blobs_predicted_observed.png`):

| On the river | Ours: predicted, observed | RSLC: predicted, observed |
|---|---|---|
| Strongest, below the target | 49.9, 48.6 dB | 50.4, 47.2 dB |
| Mean, below the target | 62.9, 62.2 dB | 69.3, 65.5 dB |
| Profile along track, correlation | 0.62 | 0.80 |

- With the next brightest target as the source (line 33683), the prediction is 5 to 11 dB too weak and the blobs
  too narrow. Azimuth ambiguities would be 28 km away from their source. They are there with and without removal of interference, so they are no residue of that.

With gaps filled, ours are the same as those of the RSLC ([gaps.md](gaps.md#the-blobs-on-the-river)).

The halo along track of the yard probably has the same cause in part; removal of interference adds to it.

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

In `/data/out/tokyo_rslc/`: `city_rslc_ours.png`, `blobs_predicted_observed.png` and
`yard_rslc_on_off.png`, with the images compared and the scripts.

## Open

Unexplained:

- The 99 ns by which the offset between A and B changes from mode to mode, and which band is right
  here. At Rosamond, which has corner reflectors, B is the one that is far off, by 5.5 m in slant
  range against 1.7 m for A, and A and B differ by 3.8 m instead of 7.3 m: [reflectors.md](reflectors.md).
- The offset between HH and HV along track. It is in the RSLC as well.
- The cause of the difference between the halves of the beam, as above.

Explained since, by filling the gaps ([gaps.md](gaps.md)):

- The power of point targets, 0.12 to 0.2 dB too high: 0.02 to 0.04 dB are left.
- The difference from the RSLC, 1.7 dB (HH) and 2.6 dB (HV) more than predicted from the gaps: it went with
  them, so the prediction was too low, not its cause wrong.

Known and not done:

- Telling bright echoes from interference. isce3 does not, either.

Not verified:

- Absolute position to better than some metres, and radiometry, in this scene. No corner reflectors are
  in it, and agreement with the RSLC shows only that both use the same calibration.
- That -57.125 m is *right* at 40 MHz. It is what the product uses. Reflectors on another pass, at
  Rosamond, agree with it to some 0.6 m ([reflectors.md](reflectors.md)).
- That the difference of terrain models does not matter in mountains: one patch, at Mount Fuji, was compared.
- Only small parts of the file were focused, not all 76 s.
- A real GPU.
