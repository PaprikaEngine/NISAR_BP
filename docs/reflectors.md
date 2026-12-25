# Absolute accuracy: corner reflectors at Rosamond and in Oklahoma

The first comparison of the processor with something that is known independently: surveyed
corner reflectors on the dry lake at Rosamond, California. Everything else in these
documents compares with the official product or with ourselves. A second site, on an ascending pass in
another mode and with NISAR's own files for orbit and ionosphere, is under [Second site: Oklahoma](#second-site-oklahoma),
which also compares the two. In short, in range and along the track, after correction of ionosphere and tide:
Rosamond -0.12 and -0.21 m, Oklahoma +0.02 and +0.26 m in band A; band B is off by +3.9 and by -3.2 m in range.
Up to there, everything is about Rosamond.

Product: `NISAR_L0_PR_RRSD_039_013_D_238S_20261224T023847_20261224T024155_P05036_F_J_001.h5`,
descending, left-looking, 24 December 2026, 357867 pulses. Band A has 40 MHz at 1239 MHz, band B
5 MHz at 1293.5 MHz. Surveys: `NISAR_ANC_CORNER_REFLECTORS_008.csv`.

## Result

All 13 reflectors, HH, measured minus predicted, mean ± standard deviation. Gaps are filled
([gaps.md](gaps.md)), and the ionosphere can be corrected ([ionosphere.md](ionosphere.md)); each line says what it uses.

| | `--balance` | ionosphere and tide | along track | slant range |
|---|---|---|---|---|
| A, as delivered (the default of `reflectors`) | `resampled` | neither | -0.172 ± 0.061 m | **+1.668 ± 0.027 m** |
| A, corrected, before gaps were filled | `gaps` | forecast map, tide | -0.217 ± 0.064 m | -0.118 ± 0.027 m |
| **A, corrected: current best** | `resampled` | forecast map, tide | **-0.209 ± 0.061 m** | **-0.120 ± 0.026 m** |
| B, as delivered | `resampled` | neither | -0.188 ± 0.124 m | **+5.56 ± 0.46 m** |
| B, corrected, before gaps were filled | `gaps` | forecast map, tide | -0.186 ± 0.122 m | +3.82 ± 0.49 m |
| B, corrected: current best | `resampled` | forecast map, tide | -0.218 ± 0.123 m | +3.91 ± 0.45 m |

"Forecast map, tide" is `--ionex COD0OPSP0D_20263580000_01D_01H_GIM.INX --tec-below 0.71 --tide on`: CODE's map, forecast by
a day, with 0.71 of its content taken to be below the satellite. After an estimate of the troposphere, too, which
the program does not correct, and with the uncertainty of the corrections, **A is left with -0.3 ± 0.5 m in range**, and
along the track with -0.2 m, or down to -0.9 m with other maps (those were run with `--balance gaps` only).

- **The range delay of -57.125 m at 40 MHz** agrees with the ground to about 0.3 ± 0.5 m. The
  ionosphere, about 1.7 m and known from forecast global maps only, sets that limit. There is no
  evidence for another value, and none was put in.
- **The time along the track** fits the ground to about 0.2 m, 30 µs. A gradient of the ionosphere could hide up to
  about 0.7 m, so the time as such is right to some 0.1 ms. An error of 1 ms, 7 m, is ruled out, and so is stop-and-go
  processing, which is off by 21 m.
- **As delivered**, without a correction for the ionosphere, an image of this pass is 1.7 m too far in
  slant range (2.7 m on the ground) and 0.2 m off along the track.
- **Band B is wrong** by 3.8 m relative to A. Our images are not to be trusted to better than
  that in B. The cause is unknown. With `resampled`, B minus A is 3.9 m as delivered and 4.0 m corrected.

This is one pass over one site, and all 13 reflectors are within 3.4 km of slant range and 0.4 s.
It is one measurement of the offset, not 13. The scatter shows how precise the images are, not how accurate.

The numbers are those with the atmospheric delay, the beam and the pulse density of each pixel
([real-data.md](real-data.md)). They were first measured with those of each block, which here is the patch
around one reflector. The change is negligible, as each reflector is within metres of the middle of its
patch, whose delay was used: no position changed by more than 0.3 mm, no width by more than 1 mm,
no cross-section by more than 0.015 dB (A/HH, A/HV and B/HH). The ensembles, in m, along and range:

| | per block | per pixel |
|---|---|---|
| A/HH | -0.180 ± 0.065, +1.670 ± 0.028 | -0.180 ± 0.064, +1.670 ± 0.028 |
| A/HV | +0.058 ± 0.411, +1.485 ± 0.252 | +0.058 ± 0.411, +1.485 ± 0.252 |
| B/HH | -0.155 ± 0.122, +5.466 ± 0.502 | -0.155 ± 0.122, +5.466 ± 0.502 |

(The standard deviation of A/HH along the track is 0.06453 and 0.06449 m, on either side of a rounding.)

Since then, gaps are filled ([gaps.md](gaps.md#corner-reflectors)), and single reflectors in A move by up to 3 cm. All conclusions
stand. **Except for the table under "Result", the tables on this page are from before**, with neither ionosphere nor tide;
`--balance gaps` gives them.

## Repeating it

```sh
nisar-bp reflectors --input L0B.h5 --csv CORNER_REFLECTORS.csv --channel A/HH \
    --orbit MOE.xml --attitude NRP.xml --ext-cal EXT_CAL.yaml --antenna-pattern ANTPAT.h5 \
    --int-cal INT_CAL.h5 --rfi on --dem dem.tif --geoid geoid.tif --output rosamond
# corrected for ionosphere and tide: add  --ionex MAP.INX --tec-below 0.71 --tide on
```

One call predicts which reflectors can be seen, focuses a patch around each of those (never the scene),
measures, and prints the tables and the statistics below; `rosamond.csv` and `rosamond.txt` have
the same. `--tide on --tec FILE` corrects for the tide and the ionosphere
([command](ionosphere.md#with-nisars-file)). It takes about half a minute on the CPU, `--breakdown` a few minutes: that repeats
everything with each correction left out. `--search` (30 m) limits the distance to the predicted
place and `--min-rcs` (20 dB m²) the cross-section worth looking for. The back-projector is the one in double
precision on the CPU; `--backend vulkan` gives the same means and standard deviations to the millimetre.

## Which reflectors can be seen

A trihedral reflector returns little unless the radar is inside its opening. `azimuth` in the
file is the heading of the front edge of its base, and it **looks 90° to the right of that**, as in
isce3's `cr_to_enu_rotation`: 170° looks to the west. The page of the array at `uavsar.jpl.nasa.gov` says
the same of thirteen of them. `tilt` raises the direction of 35.26° in which the open corner points.

A reflector is predicted to be visible if it is in service at the time, on the side the radar
looks to, inside the receive window for the whole aperture, faces the radar, and has enough cross-section.

| Of 69 in service (212 surveys) | | |
|---|---|---|
| Visible | 13 | N00R to N12R, 2.4 m, 31 to 33 dB m² expected |
| Recorded, face away | 17 | N13R to N27R, S28R, S34R; 70° to 82° off |
| Not recorded | 30 | Oklahoma, central and northern California, Indiana, Missouri |
| On the other side | 9 | Alaska |
| Rejected in measurement | 0 | |

`NZ01` is left out, as its latitude in the file is impossible. The radar is in the west-north-west (288°) of
the 13, 51° above the horizon and 15° to 21° off their axis. The incidence angle is 38.8° to 39.2°. All
have the complete aperture, and the receive window moves 4.3 s or more before the middle of it, outside.
Their `validity` is 5: shape and position are good, the file does not vouch for radiometry.
Of the 17 that face away nothing is seen, as predicted: `array_map.png`.

## Method

- The surveyed position is moved from the survey to the pass with the velocity in the file
  (-0.031 m in range, +0.001 m along the track).
- Zero-Doppler time and slant range follow from the orbit (`MOE`). They are compared with the place of the
  peak in a patch on the radar grid, upsampled, measured as in `src/analysis.rs`.
- All corrections of `focus` are on: exact light time, `EXT_CAL` delays, antenna pattern,
  `INT_CAL`, attitude (`NRP`), weights for gaps (now by default filling them), isce3's static troposphere.
- **Not** in the prediction: the tide of the solid Earth, which the command prints (IERS Conventions
  2010, `src/tides.rs`, checked with their example to better than 6 mm), and the ionosphere. `--tide on` adds
  the first to the prediction; `--tec` or `--ionex` correct the image for the second
  ([ionosphere.md](ionosphere.md)). The tables below are without both.
- The error expected from clutter is `δ sqrt(3 / (2 SCR)) / π` for a resolution δ (Bamler and Eineder,
  IEEE GRSL 2(2), 2005).
- The surveys are of the lower vertex, in IGS20, with 2 cm according to that page.

## Each reflector, A/HH

m, dB, dB m². ± is what clutter explains.

| | along | ± | range | ± | SCR | width along | width range | PSLR along | PSLR range | ISLR along | ISLR range | RCS |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| N12R | -0.270 | 0.024 | +1.676 | 0.017 | 38.9 | 5.19 | 3.62 | -16.9 | -15.7 | -14.4 | -13.5 | 31.1 |
| N11R | -0.109 | 0.025 | +1.676 | 0.017 | 38.5 | 5.23 | 3.62 | -17.1 | -16.1 | -14.7 | -13.4 | 31.0 |
| N10R | -0.160 | 0.027 | +1.691 | 0.019 | 37.8 | 5.15 | 3.62 | -16.8 | -15.8 | -14.0 | -13.5 | 30.9 |
| N09R | -0.251 | 0.022 | +1.664 | 0.015 | 39.7 | 5.18 | 3.65 | -17.3 | -16.6 | -14.6 | -13.8 | 31.9 |
| N08R | -0.225 | 0.024 | +1.700 | 0.017 | 38.8 | 5.19 | 3.62 | -17.0 | -14.8 | -14.4 | -13.3 | 31.2 |
| N07R | -0.183 | 0.023 | +1.691 | 0.016 | 39.3 | 5.15 | 3.66 | -16.7 | -15.8 | -14.0 | -14.0 | 31.9 |
| N06R | -0.091 | 0.024 | +1.633 | 0.016 | 39.0 | 5.24 | 3.63 | -17.2 | -15.3 | -14.8 | -13.4 | 31.4 |
| N05R | -0.192 | 0.024 | +1.692 | 0.016 | 39.0 | 5.19 | 3.63 | -17.4 | -15.5 | -14.5 | -13.6 | 31.2 |
| N04R | -0.210 | 0.024 | +1.686 | 0.017 | 38.7 | 5.22 | 3.61 | -17.4 | -15.1 | -14.6 | -13.2 | 31.3 |
| N03R | -0.100 | 0.020 | +1.622 | 0.014 | 40.4 | 5.13 | 3.65 | -16.5 | -16.0 | -13.8 | -14.1 | 32.2 |
| N02R | -0.207 | 0.023 | +1.680 | 0.016 | 39.1 | 5.16 | 3.66 | -16.8 | -15.5 | -14.1 | -13.9 | 31.1 |
| N01R | -0.248 | 0.026 | +1.617 | 0.018 | 38.2 | 5.17 | 3.66 | -17.2 | -15.3 | -13.9 | -13.9 | 30.8 |
| N00R | -0.088 | 0.027 | +1.679 | 0.019 | 37.7 | 5.16 | 3.65 | -16.4 | -15.3 | -14.1 | -13.8 | 31.3 |

The scatter in range, 0.028 m, is little more than the 0.016 m from clutter and the 0.02 m of the
survey give together. Along the track it is 0.064 m where clutter gives 0.024 m. There is no significant trend
with range (+0.009 ± 0.007 m per km), time or height, but the array is too small and too flat to exclude one.

### Bands and polarisations

| | found | along | range | mean SCR |
|---|---|---|---|---|
| A/HH | 13 | -0.180 ± 0.064 | +1.670 ± 0.028 | 38.8 dB |
| A/HH, interference left in | 13 | -0.191 ± 0.092 | +1.675 ± 0.041 | 33 dB |
| A/HV | 13 | +0.058 ± 0.411 | +1.485 ± 0.252 | 19.3 dB |
| B/HH | 13 | -0.155 ± 0.122 | +5.466 ± 0.502 | 28.0 dB |
| B/HV | 0 | | | below 15 dB |

HV is 23 dB below HH, as it should be small for a trihedral. What there is comes from Faraday rotation and
crosstalk. Interference has to be removed to find it. Its position only confirms that of HH roughly.

### Response and radiometry

| Mean of 13 | A/HH | expected | B/HH | expected |
|---|---|---|---|---|
| -3 dB width along track | 5.18 m | 5.11 m | 5.16 m | 5.1 m |
| -3 dB width in range | 3.64 m | 3.58 m | 29.3 m | 28.7 m |
| PSLR along, range | -17.0, -15.6 dB | -16.5, -16.8 dB | -16.6, -13.9 dB | |
| ISLR along, range | -14.3, -13.7 dB | | -12.2, -10.0 dB | |
| Cross-section over theory | -0.12 ± 0.44 dB | 0 | +0.10 ± 0.42 dB | 0 |

Focusing is as good as theory to 2 % in width. ISLR has clutter in it. The cross-section is the peak
of β0 times the two -3 dB widths (isce3's "box" method), and theory is the formula of isce3 for a
triangular trihedral seen from this direction. Without removal of interference it is +0.08 dB in A and +0.73 dB
in B; without a DEM +0.01 dB in A. The constants are NISAR's own, which come from other reflectors of this kind.
The mesh of these is perforated, and the file does not call them good for radiometry.

The phase at the predicted range is scattered over the whole circle. 1 rad is 19 mm of range,
the accuracy of the survey, so this says nothing.

## What each correction does

A/HH, change of the mean when it is left out (`--breakdown`):

| Left out | along | range | standard deviation then (along, range) |
|---|---|---|---|
| Exact light time (stop-and-go) | **-21.194 m** | +0.001 m | 0.075, 0.027 m |
| Range delay (0 instead of -57.125 m) | +0.868 m | **+57.119 m** | 0.066, 0.028 m |
| Troposphere | +0.040 m | **+2.650 m** | 0.065, 0.029 m |
| Removal of interference | -0.011 m | +0.005 m | **0.092, 0.041 m** |
| Antenna pattern and calibration | -0.002 m | 0.000 m | 0.065, 0.028 m |
| Weights for gaps and intervals | +0.002 m | -0.001 m | 0.064, 0.027 m |
| DEM (reflector heights are used anyway) | +0.001 m | 0.000 m | 0.065, 0.028 m |
| Second half of the beam | +0.130 m | +0.042 m | 0.094, 0.028 m |
| First half of the beam | -0.105 m | -0.044 m | 0.094, 0.032 m |

The halves of the beam differ by 0.24 m along the track, as they do by 0.31 m at Tokyo
([tokyo.md](tokyo.md#consistency), where the official RSLC has it too). That is some 0.08 rad of quadratic phase at the ends of the aperture. It is unexplained; a
curved ionosphere is one candidate.

## Error budget

| m | range | along | from |
|---|---|---|---|
| Measured minus predicted | **+1.67** | **-0.18** | A/HH; mean known to 0.01, 0.02 |
| Tide of the solid Earth | +0.11 | -0.03 | computed, 0.01 |
| Troposphere beyond the static model | +0.16 ± 0.05 | 0.00 | pressure at three airports, 945.7 hPa at the site; 4.7 mm of water vapour, 0.04 m of the 0.16 |
| Ionosphere | **+1.68 ± 0.5** | +0.04, other maps up to +0.70 | CODE's map, forecast by a day, 0.71 of it; see below |
| Survey, drift of the plate | ± 0.02 | ± 0.02 | drift of 0.03 is in the prediction |
| Focused at the wrong range before | | +0.02 | Doppler rate |
| **Left** | **-0.28 ± 0.5** | **-0.22, or down to -0.9 with other maps** | |

**Ionosphere.** [ionosphere.md](ionosphere.md#rosamond) has the method, the sources and all variants. NISAR's own TEC
file, and rapid or final maps for the day, were not published yet. The map used is a forecast, chosen by
how it did on the 15 days before. The delay is 1.56 to 1.70 m with the four maps there are, so
the maps are not the main doubt; that is the share of the content below the satellite. 0.71 ± 0.2 is from the topside in
NISAR's files of two other days. An earlier version of this table assumed 0.85 and had 2.0 ± 0.5 m, and
-0.6 ± 0.5 m left. With 0.45, which the total in NISAR's files suggests, +0.3 m would be left, instead of -0.28 m.
Independently, HV over HH of the reflectors, if all of it were Faraday rotation, gives about 7.5 TECU,
2.0 m. Crosstalk makes that uncertain by about 5 TECU.

The remainder is well within the uncertainty: there is no evidence for an error of the range delay, and none
smaller than some 0.5 m can be excluded. NISAR determined its delay on reflectors in Oklahoma with the
ionosphere removed and the same static troposphere, so 0.3 m of tide and troposphere may in part be absorbed in it.

`errors.png` (see "Files of Rosamond") shows the budget of the earlier version.

### Band B

The dispersive difference between the bands is 0.2 m at most, but B is 3.8 m further than A. Townscape a
few kilometres away shows the same without any reflector: 3.6 ± 0.4 m. **At Tokyo it is 7.2 ± 0.2 m**
with the same method, so it is no constant that a better delay for B would remove. Against the ground B is wrong
by +3.4 ± 0.5 m here. The grids of the bands start 4 samples of A apart from one pass to
the other; whether that has to do with it was not found out. Nothing was changed.

## Against NISAR's own numbers

- **Requirement** L2-PSR-454, absolute geolocation: ±10 % of the resolution of the SLC (Calibration and
  Validation Plan, JPL D-80829, draft V0.9 of 2018, table 4-1). At 40 MHz that is about 0.4 m in range and 0.5 m along
  the track. A later version may differ.
- **Reached**, by the project itself: about 0.2 m in range on average for 40 MHz HH in Oklahoma, after
  correction of the ionosphere (Fattahi et al., Fringe 2026). For geocoded images they report 8 m east-west before
  and 0.7 ± 0.6 m after it on descending passes.
- **Here**: 1.67 m in range without and -0.3 ± 0.5 m with all corrections. That is compatible with the
  requirement and does not show that it is met. Along the track, 0.18 m is within it, as long as the
  unknown part of the ionosphere is left aside.

## Second site: Oklahoma

Product: `NISAR_L0_PR_RRSD_034_062_A_201S_20261028T114511_20261028T114624_P05036_F_J_001.h5`, **ascending**,
left-looking, 28 October 2026, 11:45 UTC (before dawn), 73 s. It is the first **quad-pol** product read: pulses
in H and V alternate, 1543 of each per second, at a constant interval. Band A has 20 MHz and 20 µs pulses, band B 5 MHz and
5 µs, sent with H only. The files are better than at Rosamond: precise orbit (`POE`) and pointing (`PRP`),
and NISAR's `TEC` file for the time. The method is the same.

**Only 4 of the 17 reflectors face an ascending pass**: N01K, N04K, N13K and N15K (2.8 m, 35.1 to 35.7 dB m²
expected, 10° to 13° off their axis). All 4 were found and measured, none rejected. 11 are recorded but
face west, 74° to 84° off; N08K and N09K are outside the swath. The last surveys before the pass count
(9 May 2025, 12 December 2025, 16 April 2026), from version 008 of the file; with versions 005 to 007 the means move by 7 mm at most.
**They are two groups**, N13K and N15K in the south, N01K and N04K 26 s later, so four numbers are not four independent ones.

### Result

Measured minus predicted, m, mean ± standard deviation of the 4:

| | along track | slant range |
|---|---|---|
| A/HH, as delivered | +0.125 ± 0.116 | +1.194 ± 0.080 |
| **A/HH, NISAR's TEC file and tide** (what NISAR's geocoding corrects, and the tide) | **+0.261 ± 0.225** | **+0.019 ± 0.071** |
| ... without the shift along the track | +0.084 ± 0.116 | +0.019 ± 0.071 |
| A/HH, CODE's rapid map x 0.71 and tide (method of Rosamond) | +0.160 ± 0.111 | -0.993 ± 0.071 |
| ... CODE's rapid map x 0.35 and tide | +0.131 ± 0.114 | +0.101 ± 0.075 |
| A/VV, as delivered | +0.152 ± 0.097 | +1.196 ± 0.045 |
| A/VV, TEC file and tide | +0.289 ± 0.209 | +0.022 ± 0.036 |
| B/HH, as delivered | +0.037 ± 0.103 | **-2.104 ± 0.193** |
| B/HH, TEC file and tide | +0.159 ± 0.195 | **-3.166 ± 0.209** |
| B/HH, CODE x 0.71 and tide | +0.068 ± 0.098 | -4.078 ± 0.210 |

A/HV, A/VH and B/HV show none of the 4 (below 15 dB over the clutter).

**The zero in range is partly circular.** `EXT_CAL_05` has -53.240 m for 20 MHz. According to its notes, that is the
average of *ionosphere-corrected* offsets of RSLCs "over the Oklahoma corner reflectors", from 20 November 2025
to 17 February 2026: these very reflectors, eight to eleven months before, with the static troposphere, as RSLCs have. Tide and the
rest of the troposphere are not mentioned. So +0.02 m shows that the processor, the orbit and the TEC file reproduce
NISAR's calibration on a later day and in this mode. It does not show that the delay is right in
absolute terms: an error of NISAR's electron content that is always the same is in the delay, too, and cancels.

Each reflector, A/HH, TEC file and tide (m, dB, dB m²; ± is what clutter explains):

| | along | ± | range | ± | SCR | width along | width range | PSLR along | PSLR range | ISLR along | ISLR range | RCS | theory |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| N15K | +0.017 | 0.043 | -0.009 | 0.060 | 33.7 | 5.18 | 7.36 | -17.8 | -16.5 | -13.7 | -13.3 | 36.3 | 35.7 |
| N13K | +0.124 | 0.025 | -0.063 | 0.035 | 38.5 | 5.17 | 7.36 | -17.1 | -16.6 | -14.3 | -13.9 | 36.0 | 35.6 |
| N01K | +0.478 | 0.040 | +0.102 | 0.056 | 34.4 | 5.23 | 7.38 | -13.9 | -16.7 | -10.8 | -13.8 | 36.6 | 35.6 |
| N04K | +0.426 | 0.050 | +0.047 | 0.070 | 32.5 | 5.18 | 7.23 | -16.7 | -15.1 | -13.6 | -12.0 | 35.7 | 35.1 |

| Mean of 4 | A/HH | A/VV | expected | B/HH | expected |
|---|---|---|---|---|---|
| -3 dB width along, range, m | 5.19, 7.33 | 5.22, 7.34 | 5.1, 7.15 | 5.19, 28.97 | 5.1, 28.35 |
| PSLR along, range, dB | -16.4, -16.2 | -17.2, -16.2 | range: -16.8 | -16.0, -13.7 | range: -16.6 |
| ISLR along, range, dB | -13.1, -13.2 | -13.9, -13.1 | | -11.6, -10.3 | |
| Cross-section over theory, dB | +0.64 ± 0.27 | +0.70 ± 0.20 | 0 | +0.46 ± 0.22 | 0 |

Vulkan gives the same to 1 mm.

### Electron content

| At the pass, TECU | |
|---|---|
| NISAR's file: total, above the satellite, below | 4.8, 1.8, **3.0** (its own errors: 1.0 to 2.3 and 3.2 to 3.7) |
| Share below, 1 - top / total | 0.63 |
| CODE, ESA, EMR (Canada), IGS and JPL maps | 8.7, 9.0, 8.3, 10.1, 10.4 (JPL's contains 2 TECU of offset) |
| UPC, rapid | 7.0 |
| 1 - top / CODE, the definition that gave 0.71 | 0.80 |
| Below / CODE | **0.35** |

Again NISAR's total is some 4 TECU below the maps. With the maps and 0.71 the range would be 1.0 m too short here (-0.66 to
-1.47 m with other centres' maps). This does not decide which electron content is right, as the delay was fitted with NISAR's.
It does show **how to use the delays: with NISAR's TEC files**, or a share that matches them. At Rosamond a share of
0.35 to 0.45 instead of 0.71 leaves +0.7 to +0.5 m in range before the troposphere, not -0.12 m. The near zero there was partly luck.

### Trends across the array

A/HH, slopes with standard errors from the scatter; `p` is for a two-sided t test with 2 degrees of freedom:

| over | range, TEC and tide | along, as delivered | along, TEC and tide |
|---|---|---|---|
| slant range, 966 to 1008 km | +2.1 ± 2.4 mm/km (p = 0.5) | +5.1 ± 3.0 mm/km (0.2) | +10.9 ± 4.8 mm/km (0.15) |
| incidence, 41.3° to 44.5° | +0.027 ± 0.032 m/° (0.5) | +0.068 ± 0.039 m/° (0.2) | +0.145 ± 0.063 m/° (0.15) |
| time, 26.6 s | +4.3 ± 2.0 mm/s (0.2) | +8.0 ± 1.7 mm/s (0.04) | +16.2 ± 1.4 mm/s (0.01) |
| height, 256 to 480 m | +0.51 ± 0.21 mm/m (0.13) | +0.92 ± 0.19 mm/m (0.04) | +1.85 ± 0.17 mm/m (0.01) |

- **Range: no significant trend.** Over the 42 km there are, only a slope of more than some 0.013 m per km is excluded (95 %), 2 m over the
  whole swath of 163 km, so this is a weak test of geometry and mapping.
- **Along the track the northern pair is 0.19 m further on than the southern one**, 4 times what clutter explains, in HH and in VV alike.
  Slant range, time and height go together in the two groups (correlations 0.86 to 1.00), so its cause cannot be told from them:
  a velocity or time scale wrong by 1 ppm, or simply a change of the ionospheric gradient by 0.07 TECU per 10 s.
- **NISAR's TEC file makes this worse**: its shifts, -0.04 and -0.26 m, double the scatter, in HH and in VV. A shift of the opposite sign
  would reduce the scatter to 0.04 m. But the sign follows from the physics, is that of isce3 and is tested end to end
  ([ionosphere.md](ionosphere.md#model)), and two groups are one degree of freedom. The gradients in the file, steps of 0.1 TECU,
  are of the size of its rounding. **The shift along the track from these files is not verified, and here it did not help.**

### Orbit and pointing

| A/HH, TEC file and tide | along | range |
|---|---|---|
| `POE`, `PRP` | +0.261 ± 0.225 | +0.019 ± 0.071 |
| `POE`, attitude of the L0B | +0.260 ± 0.208 | +0.019 ± 0.068 |
| Orbit of the L0B (forecast), `PRP` | -3.379 ± 0.228 | **+8.278 ± 0.112** |
| Both of the L0B | -3.381 ± 0.210 | +8.277 ± 0.121 |

The forecast orbit is 4.0 m behind and 10.9 m below the precise one, and the image errs by just that. Pointing does not matter for positions.
No `MOE` file for this day was at hand, so precise against medium was not compared.

### Error budget

| m, A/HH | range | along | from |
|---|---|---|---|
| Measured minus predicted | +1.19 ± 0.04 | +0.13 ± 0.06 | standard error of the mean of 4 |
| Ionosphere | +1.15; ± 1.4 by the file's own errors, up to 2.6 with maps | -0.18 with the file, -0.09 with CODE | |
| Tide of the solid Earth | +0.03 ± 0.01 | +0.02 ± 0.01 | computed |
| **After documented corrections** | **+0.02** | **+0.26, or +0.08 without the shift** | |
| Troposphere beyond the static model | +0.29 ± 0.05 | 0 | pressure at airports, radiosonde of Norman at 12 UTC, 26.6 mm of water vapour: 0.08 m dry, 0.21 m wet |
| Orbit, survey, drift since the survey | ± 0.03 each | ± 0.03 each | drift is in the prediction |
| Clutter | ± 0.03 | ± 0.02 | on the mean |
| **Left** | **-0.27** | | |

The delay was fitted without the wet troposphere, in winter. Part of its average is in the delay, so the -0.27 m
are at least in part the difference between a humid October morning and dry winter days, not an error.

### Side by side

| | Rosamond | Oklahoma |
|---|---|---|
| Pass, band A | descending, 40 MHz, dual-pol | ascending, 20 MHz, quad-pol |
| Orbit, ionosphere | medium, forecast map x 0.71 | precise, NISAR's TEC file |
| Reflectors | 13 in 3.4 km and 0.4 s | 4 in 42 km and 26.6 s |
| Range, as delivered | +1.668 ± 0.027 | +1.194 ± 0.080 |
| Range, ionosphere and tide | -0.120 ± 0.026 | +0.019 ± 0.071 |
| ... and troposphere | -0.28 | -0.27 |
| Along, as delivered | -0.172 ± 0.061 | +0.125 ± 0.116 |
| Along, ionosphere and tide | -0.209 ± 0.061 | +0.261 ± 0.225 |
| Halves of the beam, second minus first, along | +0.24 m | +0.10 m |
| B/HH, ionosphere and tide, range | **+3.91 ± 0.45** | **-3.17 ± 0.21** |

(The difference between the halves scatters by up to 0.17 m between the reflectors at Oklahoma, so it is not significant there.)

- **Range.** With NISAR's own files the 20 MHz images reproduce NISAR's calibration to a few cm. In absolute terms the accuracy is limited
  by the electron content, on whose level NISAR's file and the maps differ by 0.7 to 1.5 m of delay here.
- **Along the track.** The offset of Rosamond is **not reproduced**: it has the opposite sign. A wrong time tag,
  say of the start instead of the centre of the pulse (10 µs or 0.07 m at 20 MHz, 16 µs or 0.11 m at 40 MHz), would shift both the same way; what the
  two have in common is -0.02 m as delivered. So **there is no evidence for a systematic error of the time**, and one of much more than
  0.2 m or 30 µs is unlikely, as far as the unknown gradients of the ionosphere allow to say. A shift of half a pulse is too small to be confirmed or excluded by this. Neither the specification
  ("UTC transmit time tag") nor isce3 says which part of the pulse is meant.
- An error of the surveys or of the frame towards north would change its sign between ascending and descending passes,
  and 0.15 m would do. So would the ionosphere. Two passes over two sites cannot separate them.

### Band B against A at four sites

**A is right and B is wrong, at both sites, but with different signs.** With the same delay of -19.65 m from `EXT_CAL_05`:

| | A, bandwidth and pulse | B, pulse | B minus A in range | delay that would put B on A |
|---|---|---|---|---|
| Oklahoma, reflectors | 20 MHz, 20.0 µs | 5.0 µs | **-3.18 ± 0.13 m** | -16.5 m |
| Rosamond, reflectors | 40 MHz, 32.7 µs | 4.4 µs | +4.0 ± 0.1 m | -23.6 m |
| Tokyo, RSLC and own images | 40 MHz, 32.7 µs | 4.4 µs | +7.2 m, +8.9 m at far range | -26.9 m |
| Tanegashima, RSLC | 20 MHz, 20.6 µs | 4.4 µs | +18.2 m | -37.9 m |

In Oklahoma, patches of plain ground show it without any reflector (amplitudes of A and B correlated; ± from the scatter of the chips):

| B minus A, m | |
|---|---|
| 900, 945, 985, 1030 km, 11:45:38.5 | -3.2 ± 0.3, -3.3 ± 0.3, -3.1 ± 0.3, -3.0 ± 0.5 |
| 985 km, 11:45:18.5, 28.5, 48.5 | -3.6 ± 0.4, -3.3 ± 0.2, -3.1 ± 0.4 |
| 985 km, 11:45:58.5, 78.5 | -1.9 ± 0.4, -1.6 ± 1.2 (few chips; 68.5 s had too few) |

It is constant over 130 km of range, unlike at Tokyo, and over the first 30 s, in which the receive window
moves three times. The value at 58.5 s is 3 standard errors off. Whether the offset changes there was not settled.


- **It is no constant per mode**: Rosamond and Tokyo have the same mode and differ by 3.2 m. The delays needed
  span 21 m, less than one sample of B (24.98 m). A delay for each mode cannot repair this, so **none is proposed, and none was applied**;
  the last column holds for these passes only. `EXT_CAL_01` had -37.7 m, `EXT_CAL_05` has -19.65 m, a similar change.
- **No documented origin was found.** `INT_CAL` has no delays; the `waveform` file has pulse lengths and frequencies, `param-prime`
  trigger and converter delays common to both bands; the specification of the L0B does not mention the delay of its filters; isce3 only
  remarks that the ranges in the product are assumed to have been corrected for them. NISAR's list of known issues says that
  band B needs better *radiometric* calibration, and nothing of its range.
- **Two leads**, not established:
  1. isce3 counts the delay from the first sample of the replica. Its centre is then not half a pulse later, unless the pulse
     is a whole number of samples long. For 4.4 µs at 6 MHz that puts B 5.0 m too far, for 5.0 µs at 6 MHz not at all. (In A it is
     +1.25 m for 20.6 µs at 24 MHz, 0 for 20.0 µs and -0.6 m for 32.7 µs at 48 MHz. If the delay of
     -53.24 m comes from one of the two 20 MHz modes, the other is off by 1.25 m in the official RSLC as well.)
  2. In all four products `slantRange` of B starts at the smallest delay of the receive window (`RD + WD`) plus a constant, to
     5 cycles of 240 MHz, though a sample of B is 40 cycles. If the samples in truth lie on a fixed grid of 40 cycles, the
     start is wrong by the remainder, which differs from pass to pass but not within one. With lead 1, and up to a whole
     sample, this gives +11.2 m for Tokyo and +8.1 m for Rosamond relative to Oklahoma (10.4 and 7.2 m were seen), but some
     17 m for Tanegashima, where 21.4 m were seen. `bgrid.py` prints the numbers.

  To settle it takes more passes in one mode, or a word from the project.

### Against NISAR's numbers

From the slides cited [above](#against-nisars-own-numbers), for reflectors in Oklahoma: RSLC, 40 MHz HH, about 0.2 m in range on average after correction of
the ionosphere. GSLC, median and median deviation, in m, east (X) and north (Y):

| | X | Y | along the track, from both |
|---|---|---|---|
| Ascending, without TEC | -3.22, 0.53 | -1.31, 0.23 | -0.6 |
| ... TEC below the satellite | -0.56, 0.74 | -0.37, 0.47 | -0.25 |
| ... total TEC | +0.22, 0.57 | +0.10, 0.31 | +0.05 |
| Descending, without TEC | +8.19, 2.12 | -2.45, 0.80 | +0.8 |
| ... TEC below the satellite | +0.72, 0.63 | +0.14, 0.40 | -0.3 |
| ... total TEC | -0.82, 0.59 | +0.85, 0.38 | -0.7 |

The last column is ours, from the headings of 348.5° and 191.5° and assuming measured minus surveyed, which the
signs of X without TEC suggest. It is within the scatter, and it is no more constant than ours. **NISAR publishes no
number along the track** that we could find. The requirement of ±10 % of the resolution, some 0.75 m in range at 20 MHz and 0.5 m along
the track, is met here with NISAR's TEC file, with the reservation about the circular calibration; without it, it is not met in range.

### Repeating it

`/data/out/oklahoma/oklahoma.sh NAME CHANNEL [options]`, for example `oklahoma.sh a_hh_tec_tide A/HH --tec FILE --tide on`. In `/data/out/oklahoma/`:
`runs/` (tables; `off` and `tec_tide` for each channel, `cod71`, orbits, `breakdown`), `array_map.png`, `errors.png`, `trends.png`, `analysis/` (scripts and
their output: `share`, `troposphere`, `trends`, `ab` for the bands, `bgrid`, `fig`), `ionex/`, `weather/`, `dem/`.

Products in quad-pol need the measurements of the transmitters told apart, as the telemetry has a row for every pulse in either polarisation.
Before, `--antenna-pattern` refused them. This is now done as in isce3 (`deinterleave` in `src/antenna.rs`). Results at Rosamond are the same, byte for byte.

## Files of Rosamond

In `/data/out/final/`, the six runs of the table under "Result", named `a_hh_` or `b_hh_` and `off_resampled`, `iono_gaps` or
`iono_resampled`, with `reflectors.sh` that made them. Those with `off_resampled` and `iono_gaps` have `.csv` files identical to the earlier
ones of `gapfill/reflectors/` and `iono/`. In `/data/out/iono/`, the tables with the ionosphere corrected. In `/data/out/rosamond_merged/`, the tables of the command with a delay for each pixel, named as
below. In `/data/out/rosamond/`, those with a delay for each block, and the figures and scripts:

| | |
|---|---|
| `array_map.png` | the array in A/HH, with those that face the radar and those that do not |
| `response_n06r.png` | chip and cuts of N06R |
| `errors.png` | the 13 errors, and the budget in range |
| `a_hh`, `a_hv`, `b_hh`, `b_hv` | `.csv` and `.txt` of the command; `_norfi`: interference left in |
| `a_hh_breakdown`, `b_hh_breakdown` | with each correction left out |
| `analysis/` | scripts for ionosphere, troposphere, Faraday rotation, A against B, figures |

## Not verified

- **The electron content**, the largest term. NISAR's file and the global maps differ by a factor of almost 3 below the
  satellite in Oklahoma, and the reflectors cannot decide, as NISAR's delay was fitted with such files. Rosamond with
  NISAR's file, which was not published yet, would show whether the two sites agree. The sign of the Faraday rotation was not checked.
- The range delay at 40 MHz to better than some 0.5 m, and that at 20 MHz independently of NISAR's reflectors.
- **The shift along the track from NISAR's TEC files**: in Oklahoma it doubles the scatter.
- Which part of the pulse its time refers to. The effect, 0.07 to 0.11 m, is less than what is uncertain.
- Why band B is off, and by an amount that changes; the delay of B as such.
- The cause of the 0.24 m between the halves of the beam at Rosamond.
- Dependence on range, height or time in the scene: 13 reflectors in one row and 4 in two groups cannot separate them.
- The official RSLCs of these passes were not at hand. NISAR's reflector-based numbers were taken from slides.
- 80 MHz, right-looking geometry, and the 11 reflectors in Oklahoma that face descending passes. VH only as "not visible".
- Radiometry beyond consistency with NISAR's constants. Cross-polar radiometry not at all.
- Orbit: the medium-precision one at Rosamond, the precise one in Oklahoma, never both for one pass. An error of some centimetres would be in the numbers.
