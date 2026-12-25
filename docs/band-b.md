# Band B lies up to 18 m from band A: why

In NISAR's products band B (5 MHz) is displaced in slant range against band A, by an amount that changes from product to
product: -3.2 m in Oklahoma, +4.0 m at Rosamond, +7.2 m at Tokyo, +18.1 m at Tanegashima (always **B minus A**; positive: B is further
away). The official RSLCs have the same offsets.

**Finding.** `slantRange` in the L0B products is wrong by up to one sample, in B by up to 25 m and in A at 20 MHz by up to 6 m. It starts
as if the samples lay on the grid of the pulses whose receive window opens first. They lie on the grid of other pulses. The error
is a multiple of 3.1 m, constant within a product, and follows from the telemetry in the product. This is
**inferred from four products**. No document says so, the software that writes the L0B was not seen, and NISAR's
[list of known issues](https://nisar-docs.asf.alaska.edu/provisional-known-issues/) (read in December 2026) does not mention it.

What is well established, and what is not:

| | |
|---|---|
| The offset belongs to the L0B *product*, neither to the mode nor to the scene nor to our processing | measured, see the first two sections |
| The rule for its size | explains four numbers without a fitted one; the rule itself was found on these products |
| The absolute position of B after the correction | one constant from four reflectors in Oklahoma; other sites are then within 1 m |
| That A at 20 MHz has the error, too | only from differences between B and A, not tested on the ground |

Figure: `/data/out/bband/band_b.png`.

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

**Some 18 m within one image, without a change of mode.** No property of the instrument, the pulse or the calibration does
that. The second L0B was not at hand, so this value was not predicted.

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

## What else was tested

| Hypothesis | Predicts | Verdict |
|---|---|---|
| A delay for each mode, or for each bandwidth as in `EXT_CAL` | Tokyo and Rosamond equal | differ by 3.11 ± 0.03 m |
| Order or time of the two pulses, `(T_A ± T_B) / 2`, pulse of A not subtracted | the same; between the 20 MHz products 0 or 90 m | no. `slantRange` of B contains the length of the pulse of A, exactly |
| isce3 counts from the first sample of the replica, 5.0 m for 4.4 µs at 6 MHz | the same | real, but no explanation: it is equal in three of the four |
| Samples follow the receive window | up to 22 m within a product | less than 0.2 m |
| Samples on a grid fixed in time, start by `min W` (the lead noted earlier) | +5 and +20 ticks | the second is +30 |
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
  leave 0.7 m. There is no reflector to test it, and **A is not corrected**.
- The results without the option, A and B, are byte for byte those of before. Against the RSLC, B moves by -7.94 ± 0.06 m (Tokyo) and -23.43 ± 0.23 m
  (Tanegashima), where the delay changes by -8.07 and -23.69 m. So with the option an image no longer lies on the RSLC.
- `l0b_info` prints the error of `slantRange` for every channel (`Channel::range_start_error`).

## Consequences

- B must not be combined with A, for instance for the ionosphere by split spectrum, without aligning them, **for each L0B product anew**.
  An RSLC made from several can have jumps.
- A at 20 MHz can be off by 3.1 m from product to product, in the RSLC as well. At 40 MHz a sample is 5 ticks, so there is no error.

## Open

- **The rule may be another one that agrees here.** In all three products with moving windows the pulses left alone have
  `W mod 40 = 25`. So the grid may also be a fixed one, applied only if the window moves. Both give the same errors for these four products, but
  not for others. A look for the pulses left alone (`untouched.py`) decides it for any product; the program does not do that.
- Confirmation by the project, or by more products. The next L0B of the pass at Tanegashima would be a real prediction: from its `RD` and `WD`
  follows whether the jump of 18 m is right.
- An independent test of A at 20 MHz: reflectors seen in two products with different remainders.
- The remaining 0.9 m, and the 1 to 2 m by which some areas at Tokyo differ.
- Which value of -38.34 m is right to better than a metre.
- 77 MHz, products of other versions of the L0B processor, and those with data missing.

## Files

In `/data/out/bband/`: `rawxc.py` and `rawfit.py` (raw data; `raw_*.txt` have the values by window and range), `meta.py`, `untouched.py`, `quant.py`,
`blocks.py`, `spectra.py`, `rslc_time.py`, `rslc_map.py`, `far_rslc.py`, `images.py`, `verify.sh` with its tables in `runs/`, and `band_b.png` by `fig.py`.
