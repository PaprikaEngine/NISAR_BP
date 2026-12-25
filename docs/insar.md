# Interferometry of repeated passes

`interferogram` combines two images of `focus --box`, `sbas` makes a time series from three or
more. Neither needs HDF5. The code is `src/insar.rs`, `src/unwrap.rs`, `src/sbas.rs`, `src/maps.rs` and
`src/insar_commands.rs`.

**What is verified.** Phase, sign, baseline, unwrapping and inversion are verified by simulation, from raw
echoes for the first two. On real data there is **one** pair, Tokyo, 26 November and 8 December 2026: it is
coherent and the images coincide, but its displacements were compared with nothing. **No time
series was made from real data.**

## Phase and sign

`focus` multiplies each pulse by `exp(+j 4π/λ (R + delay))`, with `R` the range to the pixel on the terrain
model. So an image holds no phase of the range to the pixel, whatever the orbit, and there is no
"flat earth" or topography to subtract. What is left in `first · conj(second)`:

```
φ = -4π/λ · D  - (radians per metre) · h  + atmosphere + noise
D = -λ/4π · φ
```

- `D`: **displacement towards the radar** from the first image to the second. Subsidence is
  negative. One cycle is λ/2 = 0.121 m.
- `h`: error of the terrain model, ground minus model. `<name>.radians_per_metre.f32` is the change of `φ` per metre, and
  its size is `4π/λ · B⊥ / (R sin θ)`. A baseline of 300 m gives one cycle for some 240 m. The baseline is positive where the second orbit is displaced
  to the side the radar looks to.
- Baselines come from nine positions of the antenna that `focus` now writes to `<name>.txt` (`antenna`). For older
  images they are computed from the orbit file named there.

`tests/l0b.rs::two_passes_differ_by_the_motion_only` simulates raw echoes in two L0B files, orbits 294 m apart, and focuses them
with `Focuser`:

| | Phase, rad | Expected |
|---|---|---|
| Target on its pixel, either orbit | -0.0009 | 0 |
| Lowered by 20 mm in the second pass, 15.36 mm away from the radar | +0.8097 | +0.8098 |
| Focused with a troposphere that the echoes lack | -0.0248 | -0.0248 |

## Commands

```sh
nisar-bp interferogram --first 20261126_HH --second 20261208_HH --output pair --unwrap
nisar-bp sbas --list images.txt --output series --reference 35.668,139.812,150
```

`nisar-bp help` lists the options. Each map is written as `<name>.<map>.f32` (little-endian, row by row, NaN where there
is nothing) and `.png`, `<name>.txt` describes them.

`interferogram` refuses images on different grids, always, and images processed differently unless
`--allow-differences` is given. It averages 8 x 8 pixels (`--looks`), and writes phase, coherence and amplitude. On request it
filters (`--filter`, Goldstein and Werner), removes a plane (`--deramp`) or the tide of the solid Earth (`--tide on`), and unwraps.
It measures by correlating amplitudes how well the images coincide, and does **not** resample them.
An offset of more than some tenths of a metre means a wrong range axis or orbit; correct that instead.

`sbas` uses the pairs up to `--max-days` and `--max-baseline`, unwraps each, checks the sums around triplets, corrects whole cycles where most pairs
agree (`--repair`), and solves for the phase at each date by weighted least squares, then for velocity and terrain error
(`--dem-error`). Velocity (mm/yr) and displacement (mm, one map per date) are positive towards the radar and relative to `--reference`.
Cells whose pairs do not connect all dates are left out, not bridged.

### Limits of the methods

- **Unwrapping**, without `snaphu`, is minimum-cost flow (Costantini) with costs from the coherence. It needs less than half a cycle between
  neighbouring cells for most of the scene. It cannot know of a jump along a closed line, such as a tall building or a
  fault, nor of whole cycles between areas separated by water: those are joined by the smallest jump, and `<name>.areas.f32` tells them apart.
- **`--filter` flattens steep deformation**; see the table below.
- **`--deramp`** also removes real deformation of that shape. It is off by default.
- There is no estimate of the atmosphere from the series itself, and no filter in time.
- Spectra are not reduced to their common band. On level ground this loses, for a baseline of 300 m, 1.4 % of the spectrum at 40 MHz and
  2.7 % at 20 MHz, for 500 m 2.3 and 4.6 %: not worth a filter. For band B (5 MHz) it is 18 % at 300 m.

## Simulation

`examples/repeat_passes.rs`: ten passes in 120 days, up to 340 m to either side, over 3 x 3 km of hills with 300 000 scatterers;
40 MHz, 10 m along the track, pixels of 5 m, cells of 40 m. A bowl sinks, an area rises by 10 mm on day 60, and in a block the terrain model is 20 m too low.
"Atmosphere" adds a random smooth delay of 4 mm rms to each date. In the last two, noise and
temporal change lower the coherence to 0.55. 25 pairs of up to 48 days each. Errors are rms.

| | Clean | Atmosphere | Fast bowl |
|---|---|---|---|
| Sinking of the bowl along the line of sight, mm/yr | 34.5 | 34.5 | 1143 |
| Closure of triplets, rad | 0.008 | 0.19 | 0.19 |
| Velocity, mm/yr | 1.6 | 13.9 | 9.8 |
| Velocity found at the deepest place | -35.9 | -39.9 | -1133 |
| Displacement at a date, mm | 0.2 to 0.5 | 6.5 to 11.4 | about 4 |
| Terrain error, in the block and elsewhere, m | 0.7, 0.9 | 3.7, 9.4 | 3.6, 3.5 |

- The clean error of velocity is nearly all one constant, -1.6 mm/yr: the noise of the reference, here only 8 cells. **Use a large reference.**
- **Four months do not measure 30 mm/yr through an atmosphere of 4 mm.** `--deramp` did not help (13.9), as the delays are not planes; `--filter 0.5` gave 10.8.
- With the fast bowl `--filter 0.5` found -1038 instead of -1143 mm/yr, 48 mm/yr rms in the bowl instead of 15.
- No pair above had residues. With cells of 20 m there were 171, 0.017 % of the triplet sums were off by whole cycles, and 49 phases were corrected.
  In a unit test with 0.9 rad of noise (729 residues) 0.28 % of the cells are wrong.

The smaller tests in `tests/insar.rs` check two pairs with baselines of -245 and +239 m: phase -0.0009 ± 0.0106 and +0.0015 ± 0.0109 rad where the model
is right, coherence 0.998. Where it is 25 m too low, +0.457 (expected +0.480) and -0.444 rad (-0.467).
These are 5 % too small, which was not explained; the edges of the block and the slope of the hills may contribute.

## Tokyo: first real pair

`/data/out/insar/real/pair*`, from the L0B products of 26 November (`POE`, `PRP`) and 8 December (`MOE`, `NRP`), track 139.

| | |
|---|---|
| Baseline | -46.6 m perpendicular; one cycle for 1379 m |
| Offset of the images, median | 0.00 m along the track, 0.04 m in range |
| Mean coherence, cells of 8 x 8 pixels | 0.536; median 0.81 in the brighter half, 0.18 in the darkest quarter, mostly water |
| Phase where the coherence is at least 0.3 | -1.264 rad ± 0.515 |
| Plane | -0.0004 rad per row, +0.0011 per column: 0.34 rad (6.5 mm) from west to east |
| Unwrapped | 94 % of the coherent cells, in 15 areas; 59 residues in 41 630 loops |

The mean phase means nothing: it holds the constants of orbit, clock and ionosphere, and 5.09 rad of tide. What varies within the city is not
interpreted: atmosphere, buildings that the model lacks and motion are all possible. Orbits of different quality were used, as
no `POE` file for December existed yet. **A comparison with the official GUNW product of a pair would verify the sign on real data.**

### Checks of the commands only

These are **not interferometry**, there is no second pass in them (except in the last two rows):

| | Coherence | |
|---|---|---|
| Image with itself | 1.000 | phase 0, offset 0, no residues |
| HH with HV | 0.323 | offset -0.01 m in range; refused without `--allow-differences` |
| First half of the aperture with the second (`--look`) | 0.120 | as expected: they share no Doppler band |
| Pair, both with `--tec` | 0.478 | without: 0.478 in the same area; phase differs by 0.006 rad on average |
| Pair, only one with `--tec` | 0.381 | **0.42 m apart in range**; refused without `--allow-differences` |

## A time series of Tokyo

One command for each date. The L0B file can be deleted afterwards; an image takes 50 MB.

```sh
cargo build --release --features hdf5
scripts/insar_tokyo.sh L0B.h5 POE.xml PRP.xml [TEC.json]      # writes /data/out/insar/tokyo/<date>_HH.*

ls /data/out/insar/tokyo/*_HH.txt | sed 's/\.txt$//' > images.txt
nisar-bp sbas --list images.txt --output series --reference 35.668,139.812,150
```

The reference above is an example: choose a place known to be stable. Both dates above were made with this script.

### The same for all dates

`focus` records these, and both commands refuse images that differ in them:

- box, spacing, terrain model and geoid;
- versions of `EXT_CAL`, `INT_CAL` and `ANTPAT`: a different range delay moves the images. The script names the versions;
- troposphere on (the static model cancels to less than 1 mm), interference and calibration tone, azimuth resolution, treatment of gaps;
- **`--tec` for all dates or none**: see the table above. The phase of the ionosphere (13.6 rad for each TECU) is *not* removed by it, only the
  displacement. A shift along the track from these files is as large as its error, so the script turns it off.

### For each date

At ASF, all public; the collections are those of [ancillary.md](ancillary.md).

| File | Collection | CMR id | |
|---|---|---|---|
| L0B, `NISAR_L0_PR_RRSD_<cycle>_139_A_156S_...` | `NISAR_L0B_RRSD_PROVISIONAL_V1` | C2853089814-ASF | track 139, about 21 to 24 GB |
| `NISAR_ANC_J_PR_POE_*.xml` | `NISAR_OE` | C2727908375-ASF | 16 to 19 days later; until then `MOE`, the next day |
| `NISAR_ANC_L_PR_PRP_*.xml` | `NISAR_RP` | C2727912431-ASF | about 3 weeks later; until then `NRP` |
| `NISAR_ANC_TEC_*.json` | `NISAR_TEC` | C3622219145-ASF | optional |

The calibration files are in `NISAR_ANC_AUX`, C3622222871-ASF. Names of orbit, pointing and TEC files end with the span they
cover; the script refuses those that do not cover the pass.

As of 25 December 2026 the catalogue lists the passes 20260623, 0705, 0717, 0810 (half the size), 0822, 0903, 0915, 0927, 1009, 1021, 1102, 1114, 1126, 1208 and 1220. Those up to 1009, and one of two versions of 1021,
come from another version of the L0B processor (`P05023`, not `P05036`), which was not tried here. No `PRP` was found for 1114.

### What to watch

- `slantRange` in L0B products can be off by a sample ([band-b.md](band-b.md)). At 40 MHz this was not seen, but it would show in the
  offsets that `interferogram` prints. Check them for each new date.
- The tide of the solid Earth changes by 0.05 rad over this area in the pair above. `--tide on` removes it.
- The ionosphere is the largest unknown at this wavelength. Nothing here estimates it from split bands.
