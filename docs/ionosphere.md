# Ionosphere

At 1239 MHz an electron content of 10 TECU along the line of sight delays an echo by 2.6 m, one way.
`focus` and `reflectors` can correct this, from NISAR's own `TEC` files or from global maps.
It is **off by default**: the official RSLC does not have it either, and images are compared with that.

```sh
nisar-bp focus      ... --tec NISAR_ANC_TEC_....json            # NISAR's own file
nisar-bp reflectors ... --ionex MAP.INX --tec-below 0.71        # global maps
nisar-bp ionosphere --input L0B.h5 --orbit MOE.xml --tec FILE   # only print the delays
```

`--iono-azimuth off` leaves out the shift along the track. The code is `src/ionosphere.rs`.

## Result

| | |
|---|---|
| Delay in band A below the satellite, NISAR's file | 1.28 to 1.81 m at Tokyo, 0.95 to 0.99 m at Tanegashima |
| The same from CODE's rapid maps and a share of 0.71 | 1.85 to 2.37 m, 1.70 to 2.02 m |
| Rosamond, slant range, before | +1.670 ± 0.028 m |
| ... with a map forecast by a day (share 0.71) and the tide of the solid Earth | **-0.118 ± 0.027 m**, but the correction itself is uncertain by **some 0.5 m** |
| Rosamond, along the track, before and after | -0.180 ± 0.064 m, **-0.217 ± 0.064 m**; other maps give down to -0.87 m |
| Offset between bands A and B | **not** explained by it: the ionosphere gives +0.1 to +0.2 m, observed are -18.2 to +3.2 m. The cause is in the L0B: [band-b.md](band-b.md) |
| Oklahoma, slant range, before and after, NISAR's file and tide | +1.194 ± 0.080 m, **+0.019 ± 0.071 m**; with CODE's rapid map x 0.71 -0.99 m |
| Oklahoma, along the track | +0.125 ± 0.116 m, +0.261 ± 0.225 m: the shift from NISAR's file **doubles the scatter** |

The reflector numbers in this table and under "Rosamond" were measured with `--balance gaps`. Gaps are now filled by default
([gaps.md](gaps.md)); with that, the corrected ensemble of A/HH is **-0.209 ± 0.061 m along the track and -0.120 ± 0.026 m in range**
([reflectors.md](reflectors.md#result)). The uncertainties of the correction are the same.

The ± of the reflectors is the scatter of 13 in one place, not the accuracy. That the range comes
out near zero is encouraging and no proof: with the share that NISAR's own files suggest it would
be about +0.5 m (see "Rosamond").

## What the official processor does

From the source of isce3, commit `eb8eaf6e`:

- **The RSLC is not corrected.** `python/packages/nisar/workflows/focus.py` uses
  `dry_troposphere_model` and nothing else for the atmosphere, and its configuration has no TEC
  file. The two RSLC products here have `dry_troposphere_model: tsx` and no TEC file in their configuration.
- **The GSLC and GCOV are**, if a TEC file is given: `nisar/workflows/geocode_corrections.py` and
  `gcov.py`. Both range and azimuth then are corrected. This happens when the RSLC is resampled:
  the corrections are added to the time and range at which a pixel is looked up.
- **Range**, `isce3/atmosphere/tec_product.py`, `tec_lut2d_from_json_srg`:
  `Δr = K (tot - top) 10¹⁶ / (f² cos θ)`, `K` = 40.31 m³/s². `tot` is the vertical content up to the GNSS
  satellites and `top` that above NISAR. `θ` is the angle of incidence on the ellipsoid.
  The values `Nr` and `Fr` apply at near and far range; between, and between times, it is bilinear.
- **Azimuth**, `tec_lut2d_from_json_az`: `Δt = -2 K / (c f_FM f) · dT/dt · 10¹⁶` with
  `f_FM = -2 v² f / (c r)`, that is `Δt = K r / (v² f²) · dT/dt`. Differences of successive samples, vertical
  content, valid half way between the samples.
- If any sample of the scene has `topTec..DataFlag` = 1, the *total* content is used, without subtraction.
- **The phase is not corrected.** The GSLC is flattened with the geometric range
  (`flatten_with_corrected_srange=False`), so the phase of the ionosphere stays in the image.

## Model

`src/ionosphere.rs` does the same, with these differences:

| | isce3 | here |
|---|---|---|
| Applied to | the lookup in the finished RSLC | each pixel, when it is focused |
| Between near and far range | linear in the delay | linear in the vertical content, then mapped; at most some 1 cm different |
| `Nr`, `Fr` are at | the ends of the radar grid | the ranges the file's lines of sight have, look angles of 30.0° and 41.2° |
| Flagged topside | total content for the scene | same, and the output says `TOTAL` |

At the samples of the file both give the same delay to 1 mm, and the same shift to 0.3 % (unit tests).

**Delay.** Per pixel, in f64 on the CPU, on the same route as the delay of the troposphere: the pixel is
moved away from the antenna by it. So the CPU and Vulkan back-projectors get it without a change.

**Phase.** The envelope is late by `Δ`, the carrier early by `Δ`. The correction moves the envelope to its
place and leaves the phase as it is, advanced by `4π Δ / λ`, as in the official RSLC and GSLC. Correcting
the phase from maps would be pointless: 1 TECU is 13.6 rad. Phases can be compared with the RSLC as before.

**Shift along the track.** The phase advance is `Δ(t)` along the aperture. The phase of the echo is that of a range
`R + v² (t - t₀)² / (2R) - Δ(t)`; its minimum, where the target appears, is at `t₀ + R Δ' / v²`. So an
electron content that *rises* along the track makes targets appear *later*. This sign, and the size, are
those of isce3. The end-to-end test in `tests/l0b.rs` has echoes made this way, with a late envelope and
an early carrier: the target is 6.3 m and 5.1 m off without the correction, 0.02 m and 0.001 m with it.

**What isce3 neglects**, and so do we:

- The angle of incidence on the ground instead of that at 450 km: the delay is some 4 % too large, 0.07 m at Rosamond.
  For maps we use the thin layer of the map (`Mapping::Shell`), which has not got this error.
- In the azimuth shift: the line of sight to a *fixed* target moves through the layer at only
  about 0.6 of the speed of the swath, but the content along it is 1.25 times the vertical one, and `v²` should be
  `v` times the speed on the ground. Together the true shift is about 0.84 of that computed.
- The change of the delay between zero Doppler and the middle of the beam, 2 s apart: 1 to 2 cm at middle
  latitudes, perhaps 0.2 m near the equatorial anomaly.

## Sources

### NISAR's TEC files

JSON, one per day, 25 hours in steps of 10 s, published about a day later (collection `NISAR_TEC` at ASF).
The fields that are read are in [ancillary.md](ancillary.md#tec-files). There was no
specification at hand; the meaning of the fields is from isce3 and from checks on two files:

- The satellite in the file is that of the `MOE` orbit, 10.37 m lower and within 3 mm along the track.
- Pierce points are at 452 to 455 km, on lines of sight with look angles of 30.0° and 41.2°, to the left.
- Values are vertical: content does not rise from near to far range as `1 / cos θ` would.

The program refuses a file if

- it does not reach from 10 s before the first to 10 s after the last pulse. The message names both spans;
- it has gaps of more than 30 s there, or no valid samples;
- its satellite is more than 1 km from the orbit given, or its lines of sight are on the other side.

**Their accuracy.** The file gives 2.7 TECU for the bias of the receiver and about ±4 TECU for the topside in the
passes here, more than the topside itself (1.8 to 3.5 TECU). Some 8 % of all samples have more content above the
satellite than in total. 2.7 to 4 TECU are 0.9 to 1.3 m of slant delay. The steps between samples, 0.15 TECU in the
median, are partly noise, and each 0.15 TECU is some 0.4 m along the track. `totTec` is rounded to
0.1 TECU. The shift from these files is therefore of the size of its error.

### Global maps (IONEX)

These have the vertical content up to the GNSS satellites at 20 000 km, every 2.5° by 5° and 15 min to 2 h.
Between maps we interpolate in time with maps turned with the Sun, as the format recommends. JPL's
files say that they contain an offset of 2 TECU; the program repeats such remarks and does not subtract it.

**The share below the satellite** has to be given with `--tec-below`; there is no default, because it is the
weakest point:

| 30 evening passes at 30° to 42° N, in the two TEC files | |
|---|---|
| `tot`, NISAR | 6.7 TECU |
| `top`, NISAR | 2.6 ± 0.4 TECU (standard error; systematic error see above) |
| total, CODE rapid | 9.1 TECU |
| **1 - top / CODE** | **0.71**, used here |
| 1 - top / tot | 0.61 |
| (tot - top) / CODE | 0.45 |

NISAR's total is 2 to 4 TECU below that of most centres, all day long. If the maps are right, 0.71
follows; if NISAR's total is right, 0.45 of a CODE map. In the literature the content above
satellites like JASON (1336 km) is given as about 10 % of the total by day and up to 60 % at night
(Yizengaw et al., J. Atmos. Sol.-Terr. Phys., 2008; only the abstract was seen). It is evening here,
so this excludes neither. We take **0.71 with an uncertainty of about 0.2**.

## Tokyo and Tanegashima

Vertical content below the satellite, delay one way, and shift on the ground, at slant ranges of 889, 971
and 1053 km:

| | TECU | A, m | B, m | along, A, m |
|---|---|---|---|---|
| Tokyo, start, NISAR | 4.05, 3.90, 3.75 | 1.28, 1.37, 1.46 | 1.18, 1.26, 1.34 | +0.45 to +0.54 |
| Tokyo, end (76 s later) | 4.92, 4.79, 4.65 | 1.56, 1.68, 1.81 | 1.43, 1.54, 1.66 | -0.17 to +0.41 |
| Tokyo, CODE rapid x 0.71 | 6.5 to 6.0 | 2.01, 2.19, 2.37 to 1.85, 2.02, 2.18 | 1.84, 2.01, 2.17 to 1.70, 1.85, 2.00 | -0.06 to -0.38 |
| Tanegashima, NISAR | 3.07, 2.74, 2.41 | 0.99, 0.98, 0.95 | 0.89, 0.88, 0.86 | -0.26 to +0.10 |
| Tanegashima, CODE rapid x 0.71 | 5.4 to 5.5 | 1.70, 1.86, 2.02 | 1.54, 1.68, 1.83 | about -0.09 |

Along the swath the delay changes by up to 0.25 m, during the take of Tokyo by up to 0.35 m. The two sources
differ by 0.3 to 1.1 m, and along the track not even the sign agrees.

**A against B.** The ionosphere puts A further away than B, by the difference of `1 / f²`:

| A minus B, m | NISAR's file | maps x 0.71 | observed |
|---|---|---|---|
| Tokyo | +0.11 to +0.15 | +0.16 to +0.19 | -7.2 to -8.9 |
| Tanegashima | +0.09 to +0.10 | +0.16 to +0.20 | -18.2 |
| Rosamond | | +0.14 | -3.8 |
| Oklahoma | +0.11 | | +3.2 |

It is 20 to 200 times too small, with the wrong sign except in Oklahoma; from near to far range at Tokyo it changes by +0.04 m where
-1.6 m are observed. Correcting it makes the disagreement slightly larger.

**In an image.** A patch of Tokyo (A/HH, 256 x 512 pixels at 908 km) focused with NISAR's file is displaced from the
official RSLC by -1.391 m in range and -0.636 m along the track, and without it by -0.003 and +0.003 m. Predicted
are -1.38 and -0.62 m. Without the option the image is the same, byte for byte, as before this
was added (on the CPU, with `--balance gaps`, which these patches used). With it, Vulkan and CPU differ by at most 4e-4 rad and 2e-4 in magnitude in pixels down to 20 dB below the peak.
The delays take 0.05 to 0.1 s of 10 to 20 s.

## Rosamond

There was **no TEC file** for 24 December 2026 yet, and no rapid or final map. What public servers had
without an account (25 December, 03:00 UTC):

| File | From | Kind | Every | Vertical total | 
|---|---|---|---|---|
| `COD0OPSP0D_20263580000_01D_01H_GIM.INX` | gssc.esa.int | CODE, **forecast** by 1 day | 1 h | 7.3 TECU |
| `COD0OPSP1D_20263580000_01D_01H_GIM.INX` | gssc.esa.int | CODE, forecast by 2 days | 1 h | 6.7 |
| `uadg3580.26i` | chapman.upc.es | UPC, real time | 15 min | 6.9 |
| `usrg3580.26i` | chapman.upc.es | UPC, real time | 15 min | 7.3 |

The first was chosen before the reflectors were looked at: on the 15 days before, at this place and time, it
was -0.65 ± 0.94 TECU from the mean of the rapid maps of four centres (JPL's less its 2 TECU); `uadg` was -2.50 ± 0.75,
`usrg` -4.17 ± 1.13. This bias is not corrected. All 13 reflectors, A/HH, m:

| | along | range | removed: along, range |
|---|---|---|---|
| Nothing | -0.180 ± 0.064 | +1.670 ± 0.028 | |
| CODE, 1 day | -0.248 ± 0.064 | -0.009 ± 0.027 | +0.044, +1.679 |
| **CODE, 1 day, and tide** | **-0.217 ± 0.064** | **-0.118 ± 0.027** | tide: -0.032, +0.109 |
| CODE, 2 days | -0.463 ± 0.065 | +0.109 ± 0.028 | +0.262, +1.561 |
| `uadg` | -0.522 ± 0.065 | +0.051 ± 0.028 | +0.320, +1.619 |
| `usrg` | -0.904 ± 0.064 | -0.030 ± 0.028 | +0.703, +1.699 |
| A/HV, CODE, 1 day, and tide | +0.018 ± 0.414 | -0.302 ± 0.254 | |
| B/HH, CODE, 1 day, and tide | -0.186 ± 0.122 | +3.820 ± 0.494 | +0.040, +1.540 |

Vulkan gives the same to the millimetre. Along the track the change is 0.02 m more than what was removed: an
image focused 1.68 m too far away has a slightly wrong Doppler rate, and the beam is 2.1 s from
zero Doppler. Widths, sidelobes and cross-sections do not change.

**Uncertainty of the correction in range**, 1.68 m:

| | m |
|---|---|
| The map: ± 0.94 TECU | ± 0.2 |
| ... its bias of -0.65 TECU, if the rapid maps are right | the delay would be 0.15 larger |
| The share, 0.71 ± 0.2 | ± 0.5 |
| Together | **± 0.5** |

With a share of 0.45 the delay is 1.06 m and the range is off by +0.5 m instead of -0.12 m. The troposphere beyond the
static model, estimated as +0.16 ± 0.05 m in [reflectors.md](reflectors.md#error-budget), is not corrected by the
program; with it -0.12 m becomes -0.28 m.

**Along the track** nothing can be concluded: the maps give shifts from +0.04 to +0.70 m, so the
corrected error is between -0.2 and -0.9 m, and none of them resolves gradients over the 20 km of an aperture.

### With NISAR's file

Once the file whose span covers 24 December 2026, 02:38 to 02:42 UTC, is in `/data/anc/`:

```sh
nisar-bp reflectors --csv /data/anc/NISAR_ANC_CORNER_REFLECTORS_008.csv --channel A/HH \
    --input /data/NISAR_L0_PR_RRSD_039_013_D_238S_20261224T023847_20261224T024155_P05036_F_J_001.h5 \
    --orbit /data/anc/NISAR_ANC_J_PR_MOE_20261224T132611_20261222T205942_20261224T025942.xml \
    --attitude /data/anc/NISAR_ANC_L_PR_NRP_20261224T234340_20261223T155942_20261224T215942.xml \
    --ext-cal /data/anc/NISAR_LSAR_EXT_CAL_20250730T000000_05.yaml \
    --antenna-pattern /data/anc/NISAR_ANTPAT_20231129T093104_01.h5 \
    --int-cal /data/anc/NISAR_LSAR_INT_CAL_20250730T000000_04.h5 --rfi on \
    --dem /data/out/rosamond/dem/Copernicus_DSM_COG_10_N34_00_W119_00_DEM.tif,/data/out/rosamond/dem/Copernicus_DSM_COG_10_N34_00_W118_00_DEM.tif \
    --geoid /data/out/rosamond/dem/us_nga_egm08_25.tif --output /data/out/iono/a_hh_tec \
    --tide on --tec /data/anc/NISAR_ANC_TEC_<created>_<start>_<end>_s015.json
```

`/data/out/iono/rosamond.sh a_hh_tec A/HH --tide on --tec FILE` is the same. Both fill gaps (`--balance resampled`, the
default); add `--balance gaps` to compare with the table above. The two files for other
days are refused.

## Oklahoma

The only pass with reflectors and NISAR's own file ([reflectors.md](reflectors.md#electron-content)). Below the satellite the file has 3.0 TECU,
0.63 of its total, but only **0.35 of CODE's rapid map**, 8.7 TECU. With the file the range comes out at +0.02 m, with the
map and 0.71 at -0.99 m. NISAR fitted its range delay on these reflectors after correcting the ionosphere, presumably with
such files. So this shows that **the delays and the files belong together**, not that the electron content is right.
With maps, a share of 0.35 to 0.45 fits the delays better than the 0.71 used at Rosamond.

## Not verified

- The absolute electron content. NISAR's files and the maps disagree by more than the reflectors would need.
- The share below the satellite at Rosamond on that day.
- NISAR's file at Rosamond. The shift along the track: on 4 reflectors in Oklahoma it made the scatter worse.
- isce3 was read, not run. The comparison is with its formulas at the samples of the file.
- A flagged pass, right-looking geometry, versions of the TEC file other than 015.
- Ionospheric structure smaller than some 70 km, which neither source has, and scintillation.
- The dispersion within the band: at 40 MHz the delay differs by 6 % between its edges, 0.1 m here.
  Neither isce3 nor we correct it.
- Estimating the content from the image itself (split band, Faraday rotation) was not tried.

Tables and scripts are in `/data/out/iono/`: `a_hh_*`, `a_hv_*`, `b_hh_*` for Rosamond, `*_delays.txt`,
`tokyo_*` for the patch, `ionex/` for the maps, and `share.py`, `stat.py`, `cmp.py`, `passes.py`.
