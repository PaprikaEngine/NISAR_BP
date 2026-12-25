# Band B lies up to 18 m from band A: why

In NISAR's products band B (5 MHz) is displaced in slant range against band A, by an amount that changes from product to
product: -3.2 m in Oklahoma, +4.0 m at Rosamond, +7.2 m at Tokyo, +18.1 m at Tanegashima (always **B minus A**; positive: B is further
away). The official RSLCs have the same offsets.

**Finding.** `slantRange` in the L0B products is wrong by up to one sample, in B by up to 25 m and in A at 20 MHz by up to 6 m. It starts
as if the samples lay on the grid of the pulses whose receive window opens first. They lie on the grid of other pulses. The error
is a multiple of 3.1 m, constant within a product, and follows from the telemetry in the product. This was
**inferred from four products, and then predicted a fifth**, with the prediction written down first: -42.28 m between the bands, measured
-42.44 ± 0.02 m ([blind test](#blind-test-on-a-fifth-product)). It is still an inference. No document says so, the software that writes the L0B was not seen, and NISAR's
[list of known issues](https://nisar-docs.asf.alaska.edu/provisional-known-issues/) (read in December 2026) does not mention it.

What is well established, and what is not:

| | |
|---|---|
| The offset belongs to the L0B *product*, neither to the mode nor to the scene nor to our processing | measured, see the first two sections |
| The rule for its size, for B | found on four products; **confirmed on a fifth**. The other rule that fitted the four is falsified |
| The absolute position of B after the correction | one constant from four reflectors in Oklahoma; at 40+5 MHz, other sites are then within 1 to 2 m |
| That A at 20 MHz has the error, too | supported by a step of 3.6 m in A between two products; not tested on reflectors |

Figures: `/data/out/bband/band_b.png`, and `/data/out/bband2/blind.png` for the blind test. Up to there, "all" and "the four" products are the first four.

## Measured in the raw data

`rawxc.py` takes blocks of 128 consecutive pulses, compresses each band with its analytic pulse and splits them into 72 angles along the track. That
gives images of the same ground from the same pulses, whose amplitudes are correlated. There is no orbit, terrain or
calibration file in it. The range of each band is `slantRange` minus half the length of its own pulse. A control, with B from
1200 pulses later, shows no correlation. ± is from a jackknife. A tick is a cycle of 240 MHz, 0.6246 m; a sample is
40 ticks in B, 10 in A at 20 MHz, 5 in A at 40 MHz.

| | Mode | B minus A, raw, m | ticks | expected in our images, m | seen in images, m |
|---|---|---|---|---|---|
| Oklahoma | 20+5, quad-pol | -37.25 ± 0.02 | -59.64 ± 0.04 | -3.7 | -3.18 ± 0.13 (reflectors) |
| Rosamond | 40+5 | -39.15 ± 0.02 | -62.68 ± 0.04 | +3.9 | +4.03 ± 0.13 (reflectors) |
| Tokyo | 40+5 | -36.04 ± 0.02 | -57.71 ± 0.04 | +7.1 | +7.21 ± 0.11 (city); RSLC +7.18 ± 0.12 |
| Tanegashima | 20+5 | -18.42 ± 0.19 | -29.5 ± 0.3 | +18.9 | +18.05 ± 0.34 (harbour); RSLC +18.19 ± 0.29 |

"Expected" adds the delays of `EXT_CAL_05` and the offset of the replica (below), so the raw data alone predict the images to 0.1 to 0.9 m.

**Within a product nothing changes.** Over 8 positions of the receive window in Oklahoma the values are -37.18 to -37.34 m, over the
first 7 at Tokyo -35.94 to -36.13 m (the eighth has no signal), over 19 at Rosamond -38.7 to -39.3 m: scatter of the size of the errors (0.03 to 0.45 m). Over 180 km of range
they are the same within 0.5 m. So two earlier observations are not errors of the range axis:

- *Oklahoma, -1.9 m late in the pass* came from few chips. The raw data have -37.3 ± 0.1 m there, as elsewhere.
- *Tokyo, +8.9 m at far range* follows the place, not the range. A map of the RSLC (`rslc_map.py`) has
  +7.2 ± 0.2 m in most cells at all ranges, and connected areas with +8.2 to +9.7 m, some of them at mid swath. The raw
  data, with resolution cells of 200 m, do not show it. It depends on the scene. Why was not found out.

## The offset jumps where the L0B product changes

The RSLC of Tanegashima was made from two consecutive L0B products of one pass, which meet at 20:28:51. Between its own images (`rslc_time.py`):

| Zero Doppler | B minus A in the RSLC, m |
|---|---|
| 20:28:46.5 to 51.6, six values | +16.5 ± 1.2, +17.4 ± 1.0, +17.9 ± 0.8, +17.1 ± 0.9, +17.9 ± 0.5, +17.5 ± 0.6 |
| 52 to 56 | sea |
| 20:28:56.6 to 61.7, six values | -0.4 ± 0.3, +0.3 ± 0.3, -0.2 ± 0.2, +0.2 ± 0.3, +0.4 ± 0.1, +0.2 ± 0.1 |

**Some 18 m within one image.** An earlier version of this page added "without a change of mode". That was wrong, as the second L0B, not at hand then, shows:
the first is 20+5 MHz, the second 40+5 MHz, and the RSLC says `isMixedMode = True`. The change of mode accounts for +3.8 m
of the jump, in the other direction; the error of `slantRange` for -21.9 m ([below](#blind-test-on-a-fifth-product)).

## How it comes about

What the four products show (`meta.py`, `starts.py`, `untouched.py`):

1. The receive window opens `W = RD + WD` ticks after the pulse. `W` changes about every 10 s, in steps of 5 ticks.
2. `slantRange` starts at `min W` plus a constant, exact to a tick (for B less the length of the pulse of A, as B is sent
   after it). The constant for B is the same in all four.
3. The first valid sample of a pulse in B is `(W - min W) / 40`, rounded down, plus the start that the telemetry of the beamformer has. This
   holds at all 35 positions of the window.
4. Rounding down would leave a scatter of up to 35 ticks, 22 m, within a product. It is not there. So the processor has resampled the pulses to one grid.
5. **Which one can be seen.** On board, 32 samples at a time are quantised with a common scale. Pulses that were left alone
   still have these blocks, beginning at their first sample; resampled ones do not. Left alone were *only* pulses with
   the largest remainder of `(W - min W)` by the length of a sample:

| | B: remainders that occur | left alone | A: remainders | left alone |
|---|---|---|---|---|
| Oklahoma | 0, 5, 10, 15, 20, 35 | 35 | 0, 5 | 5 |
| Tokyo | 0, 5, 10, 15, 25 | 25 | 0 | all |
| Rosamond | 0, 5, 10, 15, 20, 25, 30 | 30 | 0 | all |
| Tanegashima | 0 | all | 0 | all |

Such a pulse was put at a whole sample below its true place, by the remainder. As it was not resampled, that is the error of `slantRange`,
and all others were fitted to it: **the error is minus the largest remainder**, -35, -25, -30 and 0 ticks in B, and -5, 0, 0, 0 in A.

It predicts the differences between products of the same mode, in which all delays cancel:

| Difference of B minus A | predicted | measured |
|---|---|---|
| Tokyo minus Rosamond, same mode and pulses | +5 ticks | **+4.98 ± 0.05** |
| Tanegashima minus Oklahoma | +30 (+35 from B, -5 from A) | **+30.1 ± 0.3** |

Without the error in A the second would be 35, which is excluded. Left over, B minus A is -29.6 and -29.5 ticks at 20 MHz, and -32.7 and
-32.7 at 40 MHz. The difference between the modes is that of the filters of A.

## Blind test on a fifth product

`NISAR_L0_PR_RRSD_038_024_A_156S_20261212T202851_20261212T202959_P05036_F_J_001.h5`, the second L0B of the pass at Tanegashima. When it came, two rules fitted
the four products: **rule 1**, that above; **rule 2**, a grid fixed at `W mod 40 = 25`, applied only if the window moves. The predictions were written from the
metadata alone (`prediction.md`, 07:33:01 UTC on 25 December 2026, sha256 `b4577dc3…267c76`), then the pulses left alone were looked for
(`prediction_blocks.md`), then it was measured (`notes.log`). Not blind was B minus A in the RSLC, known from the table above.

`min W` is 1406660, 20 modulo 40, and the remainders are 0, 5, 20, 25, 30 and 35. So the rules differ by 30 ticks, 18.7 m.
A, at 40 MHz, has no error by either rule, nor has the first product in any band.

| | rule 1 | rule 2 | no error | measured |
|---|---|---|---|---|
| Error of `slantRange` in B | -35 ticks, -21.86 m | -5 ticks, -3.12 m | 0 | |
| **B minus A, raw data** | **-42.28 m** | -23.54 m | -20.42 m | **-42.44 ± 0.02 m** (-67.95 ticks) |
| Pulses left alone | remainder 35 | `W mod 40 = 25` | all | remainder 35 only (ratio 0.93, others 1.00) |
| B minus A in images (not blind) | +0.8 m | +19.6 m | +22.7 m | ours +0.4 ± 0.6; RSLC there +0.5 ± 0.3, table above +0.2 ± 0.1 |
| B, second product minus first | -21.86 m | -3.12 m | 0 | RSLC against terrain -22.2 ± 0.4; shared ground -20.8 ± 1.0 and -25.0 ± 0.4 m |

The raw data are equal in all 7 positions of the window (-42.37 to -42.97 m, errors 0.05 to 0.67) and at all ranges (-42.31 to -42.66 m). The control has no correlation.

**Rule 1 is confirmed for B**: 0.16 m off, where 0.5 m was set beforehand as the limit. **Rule 2 is falsified**: 18.9 m off, limit 1.56 m. One value does not fit: on Mageshima, B moves by
3.2 m more than predicted, just beyond the 3 m that were set for a falsification by this comparison. It is a small island full of man-made structures, 84 chips in B, seen from
two angles, and A does not show it there. The raw data and the other two values do not support it, but it was not explained.

### Band A across the seam

isce3 compresses each L0B by itself, with its own `slantRange` and the delay for the bandwidth of the input (-53.240 and -57.125 m), filters A of the second to 1219 to 1239 MHz,
and adds both on one grid. No raw data are joined, and the products are not aligned with each other. We do the same: our A from the first product lies on the RSLC within 1 mm (earlier runs), from the second within
0.01 m, and B within 0.01 m. So a step between our images is one of the RSLC.

A second minus A first, in slant range:

| | |
|---|---|
| Predicted from reflectors, if A in Oklahoma has the error of -3.12 m | -4.5 m |
| Predicted from B minus A in the raw data | -3.8 m |
| Predicted from reflectors, if A has no error in Oklahoma | -1.4 m |
| **Shared ground, Tanegashima** | **-3.63 ± 0.14 m** |
| **Shared ground, Mageshima** | **-3.45 ± 0.26 m** |
| RSLC against terrain, after less before | -4.15 ± 0.42 m |
| Control, same method within the first product, and within the second | +0.06 ± 0.04 m, +0.06 ± 0.06 m |

"Shared ground" was seen by the last pulses of the first product and the first of the second, in neighbouring parts of the beam (Doppler 260 to 660 and 0 to 400 Hz); the amplitudes are correlated.
"Against terrain" compares the RSLC with an image simulated from the Copernicus DEM, Tanegashima before and Osumi after the seam; the error is from the scatter of parts
of the scene. What is common to both sides cancels.

**Band A of the official RSLC has a step of some 3.6 m in slant range, 5 to 6 m on the ground, at the seam**, over water, between Tanegashima and Osumi.
`slantRange` of A is right in both products by the rule. The step comes from the delays: isce3's rounding of the replica gives 1.25 and -0.62 m, and -53.240 m was fitted in Oklahoma, where `slantRange` of A
appears to be 3.1 m too small. The registered range for that was -3.3 to -5.0 m, and -0.7 to -2.1 m against it, so **the error of A at 20 MHz
in Oklahoma is supported**. It is not proven: the step could have another cause of the same size in the delay of the 20 MHz mode, and it is 0.9 m less than the reflectors give,
as much as is unexplained elsewhere on this page.

A at 40 MHz agrees with the reflectors at Rosamond. By the same measure **A in the first product, and in the RSLC before the seam, lies some 4 m too far in slant range**.

The first run of these comparisons used a coarser interpolation of the peak, wrong by up to 0.8 m in B. A known shift (`al.py`) showed it. The numbers here are from after the correction,
which is good to 0.02 m in A and 0.35 m in B; those before are in `before_fix/` and lead to the same verdicts.

## What else was tested

| Hypothesis | Predicts | Verdict |
|---|---|---|
| A delay for each mode, or for each bandwidth as in `EXT_CAL` | Tokyo and Rosamond equal | differ by 3.11 ± 0.03 m |
| Order or time of the two pulses, `(T_A ± T_B) / 2`, pulse of A not subtracted | the same; between the 20 MHz products 0 or 90 m | no. `slantRange` of B contains the length of the pulse of A, exactly |
| isce3 counts from the first sample of the replica, 5.0 m for 4.4 µs at 6 MHz | the same | real, but no explanation: it is equal in three of the four |
| Samples follow the receive window | up to 22 m within a product | less than 0.2 m |
| Samples on a grid fixed in time, start by `min W` (the lead noted earlier) | +5 and +20 ticks | the second is +30 |
| Grid fixed at `W mod 40 = 25` if the window moves | -23.54 m in the fifth product | -42.44 m |
| Offset of the carrier against the replica | an offset of the spectrum of the echoes | centred to 0.01 to 0.06 MHz; and equal for equal modes |
| Pulse intervals not a whole number of samples | drift from pulse to pulse | all are multiples of 40 ticks |
| Quad-pol, dithering | nothing for Tokyo and Rosamond | no |
| Ionosphere | -0.1 to -0.2 m | too small |

**isce3** takes `slantRange` as it is (`Raw.getRanges`, `focus.py`), chooses the delay by bandwidth only, and adds it. The two sub-pulses
get no other treatment. The function `range_delay_sequential_tx_from_raw` says what it relies on: "It is assumed that slant ranges of A
and B properly represent the start of a first valid samples". We do the same, hence millimetres between our B and that of the RSLC.

The calibration must suffer from it, too. The delays in `EXT_CAL` are averages over passes whose errors differ. For
5 MHz it went from -37.7 m (version 01, one pass) to -19.65 m (04 and 05).

## `--band-b-alignment empirical`

Off by default: without it B is what an RSLC has. With it `focus` and `reflectors` use, for band B, instead of the delay in the calibration file

```text
-38.34 m  -  error of slantRange  -  offset of the replica (-5.0 m at 4.4 µs, 0 at 5.0 µs)
```

**-38.34 m is empirical**: it makes the mean of the four reflectors in Oklahoma zero (-19.65 + 3.17 - 21.86). Nothing was fitted elsewhere.
Slant range, measured minus predicted for reflectors with ionosphere and tide, and B minus A:

| | B before | B after | A | B minus A before | after |
|---|---|---|---|---|---|
| Oklahoma, reflectors (fitted) | -3.166 ± 0.209 | -0.007 ± 0.211 | +0.019 ± 0.071 | -3.18 | -0.03 |
| **Rosamond, reflectors** | +3.914 ± 0.451 | **-1.014 ± 0.447** | -0.120 ± 0.026 | +4.03 | -0.89 |
| **Tokyo, city** | | | | +7.21 ± 0.11 | **-0.85 ± 0.08** |
| **Tanegashima, harbour** | | | | +18.05 ± 0.34 | **-5.04 ± 0.30** |

- **Some 0.9 m are unexplained** at Rosamond and Tokyo. The difference between raw data and reflectors in Oklahoma, 0.4 m, is part of it.
- **At Tanegashima 5.0 m are left.** By the same model 4.4 m of them are an error of *A*: its delay of -53.24 m comes from Oklahoma, where
  `slantRange` of A may be 3.1 m too small, as in our product, while here it is right; and the replica adds 1.25 m. That would
  leave 0.7 m. The step of A at the seam supports it. There is no reflector to test it, and **A is not corrected**.
- **In the fifth product** the option changes the delay by -1.83 m, so B minus A goes from +0.5 or +0.2 m to about -1.3 or -1.6 m. It does not help there. In products of this mode, B is
  left 0.9 to 1.6 m too near, so the constant from Oklahoma may be off by that for 4.4 µs and 40 MHz. It was not changed.
- The results without the option, A and B, are byte for byte those of before. Against the RSLC, B moves by -7.94 ± 0.06 m (Tokyo) and -23.43 ± 0.23 m
  (Tanegashima), where the delay changes by -8.07 and -23.69 m. So with the option an image no longer lies on the RSLC.
- `l0b_info` prints the error of `slantRange` for every channel (`Channel::range_start_error`).

## Consequences

- B must not be combined with A, for instance for the ionosphere by split spectrum, without aligning them, **for each L0B product anew**.
  An RSLC made from several can have jumps.
- An RSLC of mixed mode has a step in A, too, 3.6 m in the one examined.
- A at 20 MHz can be off by 3.1 m from product to product, in the RSLC as well. At 40 MHz a sample is 5 ticks, so there is no error.
  The +0.02 m on the reflectors in Oklahoma hold for products with the same error of A as that one, not for the 20 MHz mode as such. An absolute accuracy better than some 4 m cannot
  be claimed for A at 20 MHz elsewhere, Tanegashima included.

## Open

- Confirmation by the project. One product predicted is one test; the pulses left alone (`untouched.py`) check the rule for any other, which the program does not do.
- **A test of A at 20 MHz on two products of that mode** with different remainders, best with reflectors. The seam compares 20 with 40 MHz, so it needs the delays of both.
- B on Mageshima, 3.2 m from the prediction.
- The remaining 0.9 m, and the 1 to 2 m by which some areas at Tokyo differ.
- Which value of -38.34 m is right to better than a metre.
- 77 MHz, products of other versions of the L0B processor, and those with data missing.

## Files

In `/data/out/bband/`: `rawxc.py` and `rawfit.py` (raw data; `raw_*.txt` have the values by window and range), `meta.py`, `untouched.py`, `quant.py`,
`blocks.py`, `spectra.py`, `rslc_time.py`, `rslc_map.py`, `far_rslc.py`, `images.py`, `verify.sh` with its tables in `runs/`, and `band_b.png` by `fig.py`.

Blind test, in `/data/out/bband2/`: `prediction.md`, `prediction_blocks.md` and `notes.log` with times and hashes; `meta2.py`, `predict.py`, `untouched2.py`; `raw2.txt`; `foc.sh` and `seam.sh` (images),
`mkgrid.py` (the grid; `focus` refuses an RSLC of mixed mode with the L0B of another centre frequency); `off.py`, `seam.py`, `osumi.py`, `demsub.py` (comparisons), each with its `.txt`; `rslcmeta.txt`; `blind.png` by `fig.py`.
