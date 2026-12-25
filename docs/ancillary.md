# Ancillary files

What focusing needs beyond an L0B product. The files are public, at ASF, in the
collections named below. `focus` reads them; none is in this repository.

The RSLC product lists its inputs in `metadata/processingInformation/inputs`. For the
product studied in [real-data.md](real-data.md) these are **the same versions as used
here**, except for the terrain:

| | Official RSLC (isce3 0.25.21) | Here |
|---|---|---|
| Orbit | `NISAR_ANC_J_PR_MOE_20261213T132527_20261211T205942_20261213T025942.xml` | same |
| Attitude | `NISAR_ANC_L_PR_NRP_20261214T034334_20261212T195942_20261214T004442.xml` | same |
| External calibration | `NISAR_LSAR_EXT_CAL_20250730T000000_05.yaml` | same |
| Internal calibration | `NISAR_LSAR_INT_CAL_20250730T000000_04.h5` | same |
| Antenna pattern | `NISAR_ANTPAT_20231129T093104_01.h5` | same |
| Terrain | Modified Copernicus DEM for NISAR, version 1.3 | Copernicus GLO-30 + EGM2008 |
| L0B | the granule used here and the next one (`..._156S_20261212T202851_...`) | the first only |

`EXT_CAL_05` says it was derived with `INT_CAL_02`, but the product was made with `_04`.
Both were followed as they are.

## What is read

| File | Collection | Option of `focus` | Read by | What |
|---|---|---|---|---|
| `MOE` (also `POE`, `NOE`, `FOE`), XML | `NISAR_OE` | `--orbit` | `ancillary::parse_orbit` | Earth-fixed positions and velocities |
| `NRP` (also `PRP`, `FRP`), XML | `NISAR_RP` | `--attitude` | `ancillary::parse_attitude` | quaternions of the L-band antenna, scalar first; the S-band section is ignored |
| `EXT_CAL`, YAML | `NISAR_ANC_AUX` | `--ext-cal` | `ancillary::ExternalCalibration` | common and differential delay, differential phase, radiometric scale factor, reference range, validity. A slope of the factor other than 0 is refused |
| `ANTPAT`, HDF5 | `NISAR_ANC_AUX` | `--antenna-pattern` | `antenna` | `/RX##{H,V}/elevation/{angle,copol_pattern}`: complex beams of the 12 feeds |
| `INT_CAL`, HDF5 | `NISAR_ANC_AUX` | `--int-cal` | `antenna` | `/{H,V}POL/timeToAngle`, `/angleToCoefficient`: weights on receive; `/channelAdjustment`: gains of the channels |
| `TEC`, JSON | `NISAR_TEC` | `--tec` | `ionosphere::TecFile` | electron content, see below |
| `CORNER_REFLECTORS`, CSV | `NISAR_ANC_AUX` | `reflectors --csv` | `reflectors` | surveyed positions, dates, velocities, validity |

Only the versions in the first table, versions 004 to 008 of the reflectors, and one precise orbit (`POE`)
and pointing (`PRP`) were read. These have the same layout as `MOE` and `NRP`; `NOE`, `FOE` and `FRP` were not
tried.

Details that are easy to get wrong:

- **Overrides in `EXT_CAL`** (`Override 20 MHz`) are chosen by the bandwidth of the
  channel. An entry that is there replaces the default one; the rest stays. At 20 MHz
  only the common delay changes, from -57.125 to -53.240 m. There is none for 40 MHz, so the
  default applies, as in isce3.
- **The delay refers to the start of the transmitted pulse**, as in isce3; see
  [real-data.md](real-data.md).
- **`Differential Phase` is subtracted**: the image is multiplied by `exp(-j phase)`.
- **`INT_CAL` holds no delay** for the image. The delays in `EXT_CAL` are measurements on
  corner reflectors in Oklahoma, as its notes say: averages from 20 November 2025 to 17 February 2026, corrected for the
  ionosphere. A test there is therefore partly circular ([reflectors.md](reflectors.md#second-site-oklahoma)).
- **The azimuth angle of the beam, 0.9°, is in none of these files as a number.** isce3
  has it in its default configuration, with the remark that it should move to a file.
  The azimuth cuts in `ANTPAT` agree with it: all 12 beams peak at 0.9° (they are given
  every 0.1°), and the middle between their -3 dB points is at 0.900° (H) and 0.883° (V)
  on average. `focus::NISAR_BORESIGHT` is 0.9°.
- **`NZ01`** in versions 007 and 008 of the reflectors is at latitude 169.18, longitude
  -44.71: probably swapped. It is left out, with a message.

Not needed so far: `CHANNEL_DATA`, `DITHER_SEQUENCES` and the `waveform` and
`param-prime` files. The L0B records what the radar did.

## Orbit and attitude of the L0B

An L0B product has a forecast orbit and attitude of its own (`--orbit l0b`,
`--attitude l0b`). At this acquisition they differ from the files above, which are
identical to what the RSLC contains (0.0 m, 2e-16 in the quaternions):

| Forecast minus `MOE` / `NRP` | |
|---|---|
| Along track, right, up | +20.34, +2.8, -11.25 m |
| Rotation around x, y, z of the antenna | about -15, -7, -23 mdeg |

## TEC files

`NISAR_ANC_TEC_<created>_<start>_<end>_s015.json`: electron content on two lines of sight, near range (`Nr`) and
far range (`Fr`), every 10 s for 25 h. Two files were read, of version 015. No specification was at
hand; how the meanings were found is in [ionosphere.md](ionosphere.md#sources).

| Field | Meaning | Use |
|---|---|---|
| `productType` | `TEC` | anything else is refused |
| `product version` | `015` | in the records |
| `invalidData` | -999.9 | samples with this value are left out |
| `utc` | time of the sample | |
| `xSat`, `ySat`, `zSat` | satellite, Earth-fixed, m | must be within 1 km of the orbit |
| `xIppNr` ..., `xIppFr` ... | where the line of sight crosses 450 km, m | gives the slant range and the side |
| `totTecNr`, `totTecFr` | vertical content up to the GNSS satellites, TECU | |
| `topTecNr`, `topTecFr` | vertical content above NISAR, TECU | subtracted |
| `topTecNrDataFlag`, `topTecFrDataFlag` | 1: the topside is not to be trusted | then the total is used, as in isce3 |
| `totTecErrNr`, `topTecErrNr`, ... `Fr` | their errors, TECU | read, not used for the correction |

Not used: `x/y/zTpp..` (points at 2350 km), `nTpp..`, `utcSecRcv..`, `totTecGIMErr..`, `receiverBias..`.

IONEX files (`--ionex`) are not NISAR's; see [ionosphere.md](ionosphere.md#global-maps-ionex).

## Corner reflectors

`nisar-bp reflectors --csv FILE (--rslc RSLC.h5 | --image NAME) [--orbit FILE.xml]` looks
for them in an image on a radar grid. `nisar-bp reflectors --csv FILE --input L0B.h5` needs no
image: it predicts which can be seen and focuses a patch around each. What came of it
at Rosamond is in [reflectors.md](reflectors.md). `azimuth` is the heading of the front edge of the
base, and a reflector looks 90° to the right of it. **None is in the acquisition of Tanegashima**: the
nearest, in Alaska, is 6172 km away. The sites in version 008, by position:

| Site | Latitude | Longitude | Reflectors |
|---|---|---|---|
| Oklahoma, USA | 34.17 to 36.75 | -99.31 to -97.17 | N01K to N17K |
| Alaska, USA | 63.80 to 64.87 | -148.11 to -145.16 | N01A to N05A, N31A, N32A, S01A, S02A |
| Rosamond, California | 34.80 to 34.81 | -118.10 to -118.03 | N00R to N27R, S28R, S34R |
| Central California | 36.12 to 37.06 | -120.88 to -120.44 | ECR1 to ECR8 |
| Northern California | 38.69 to 38.85 | -121.90 to -121.66 | VQ01, VQ02, VQ04 |
| Indiana | 38.68 | -85.90 | VQ03 |
| Missouri | 38.85 | -90.47 | VQ05 |
| New Zealand (see above) | -44.71 ? | 169.18 ? | NZ01 |

An L0B product over Rosamond has the most in one place. Not all are in service at all
times; the command takes this from the file.
