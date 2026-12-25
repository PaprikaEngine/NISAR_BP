# Transmit gaps and varying pulse intervals

NISAR varies the interval between its pulses, and is blind for a pulse length whenever it transmits. Each pulse
therefore lacks some stretches of range (5.0 % of all samples at 20 MHz, 7.2 % at 40 MHz), elsewhere in each. This
page is about what the official processor does with that, what `focus` does, and what it changes.

**`focus` now estimates pulses at regular intervals and without gaps before it does anything else, as isce3 does**
(`--balance resampled`, the default). The coherence with the RSLC rises from 0.98 to 0.999, and from 0.77 to
0.99 at worst on dark water. Before, pulses were used as they are, with weights; that is still there as `--balance gaps`.

## What isce3 does

From the source at commit `eb8eaf6e` (`resample` in `nisar/workflows/focus.py`, `cxx/isce3/focus/Presum.icc`,
`cxx/isce3/core/Kernels.icc`, `pybind_isce3/focus/Presum.cpp`), its `defaults/focus.yaml`, and the RSLC's own record,
which has `azimuthPresumming: BLU`, `presum_blu: true`, `nominal_antenna_size: azimuth: 12.0`, `zero_fill_gaps: true`:

- **When**: after interference is removed, before range compression, so on raw samples. Only if the intervals vary.
- **Output times**: as many as there are pulses, from the first on, at the mean interval.
- **Estimate**: for each output time and raw sample, the sum of the recorded pulses, multiplied by
  `exp(-j 2π f_D (t_j - t))` with the Doppler centroid `f_D` of that time and range, with the weights `w` that solve
  `Σ_j R(t_i - t_j) w_j = R(t - t_i)`. Noise is not modelled.
- **Autocorrelation `R`**: that of echoes through a uniformly illuminated antenna of `L` = 12 m, whose two-way power
  pattern is sinc⁴. It is a piecewise cubic, and zero beyond `L / v` = 1.6 ms. (The measured pattern is not used,
  nor the processed bandwidth.)
- **Pulses per output sample**: all within `L / v` on both sides, 5 to 7, less those in a gap.
- **In a gap**: only the pulses that recorded the sample take part, and the weights are solved for again. Nothing
  makes up for what cannot be known, so the amplitude is a little low there. With no pulse at all the sample is 0.
- **Where the receive window moves**: the valid samples change like at any gap. Nothing else is special.
- **Calibration pulses** (one in 1024): not treated. The product calls their samples valid, though no pulse was sent, and
  isce3 takes them for echoes.
- **Afterwards** all pulses count the same. The antenna pattern is that of the nearest pulse.

## Why the same in back-projection

A pixel is a linear function of the echoes, `Σ_k h(t_k) s(t_k)`. The best linear estimate of a linear function of a random process is that
function of the best estimates. So the three options come down to one:

| Option | |
|---|---|
| Regular pulses, estimated from the recorded ones | Chosen |
| Fill only the gaps, keep the recorded pulses with their intervals as weights | The same estimate at other times; as good (table below), no simpler |
| Optimal weights for each pixel, no interpolation | Mathematically the first option again: pulse `j` gets `Σ_k h(t_k) w_kj`. But this depends on pixel, pulse and which part of the chirp was lost, so it cannot be applied after range compression, nor kept out of the shader |

Before compression a gap has sharp ends; after it, it is as wide as the pulse and partial. Range migration between
the pulses used is at most 0.3 m, a tenth of a sample at 40 MHz, and is neglected, as in isce3. What the estimates need beyond the echoes is only the centroid
of the whole beam, a function of time and range, so they do not depend on blocks, pixels, `--look` or the
backend. **The shader is unchanged**, and so is its error bound: it receives other pulses, not other work.

Predicted from pulse times and gaps of the L0B and an ideal 12 m antenna (`design.py`, no image used; five ranges).
"Far" is what a target leaves beyond 30 lines (134 m) along the track, relative to the main lobe:

| | Tokyo: far energy | target | noise | Tanegashima: far energy | target | noise |
|---|---|---|---|---|---|---|
| No gaps, regular | -29.4 dB | 0 | 0 | -29.4 dB | 0 | 0 |
| No gaps, varying, weighted by interval | -28.7 dB | +0.00 dB | +0.03 dB | -29.1 dB | -0.00 dB | +0.01 dB |
| Gaps, `intervals` | -12.8 dB | -0.68 dB | -0.30 dB | -14.1 dB | -0.45 dB | -0.21 dB |
| Gaps, `gaps` (before) | -13.0 dB | -0.06 dB | +0.33 dB | -14.1 dB | -0.04 dB | +0.23 dB |
| Only gaps filled | -18.1 dB | -0.15 dB | +0.56 dB | -19.4 dB | -0.10 dB | +0.38 dB |
| **`resampled`, as isce3** | **-18.1 dB** | -0.16 dB | +0.57 dB | **-19.4 dB** | -0.11 dB | +0.39 dB |
| ... from pulses within 2 `L / v` | -18.9 dB | -0.15 dB | +0.83 dB | -20.2 dB | -0.11 dB | +0.52 dB |
| ... and 1.5 times as many pulses | -18.9 dB | -0.15 dB | +0.82 dB | -20.3 dB | -0.11 dB | +0.53 dB |
| ... and noise of -10 dB in the model | -18.5 dB | -0.89 dB | -0.37 dB | -19.8 dB | -0.82 dB | -0.49 dB |

- The far energy falls by 5.1 to 5.3 dB. What is left, 11 dB above that without gaps, is what the neighbours cannot tell.
- **Better than isce3 is possible, but by 0.8 dB only**, for 0.1 to 0.3 dB more noise. Not done.
- Filling raises the noise by 0.24 dB (Tokyo) and 0.16 dB (Tanegashima) over `gaps`.

## Simulation

Raw echoes through a 12 m antenna, pulse intervals like NISAR's (423 to 621 µs, repeating after 173 pulses), gaps computed
from the pulses in the air, L0B file, the whole of `focus` on the CPU, 6 m resolution, 20 MHz
(`table_of_gaps` in `tests/l0b.rs`). "Far" is again beyond 130 m. The dark ground is speckle 2 km from a target 60 dB
brighter than a pixel of it; coherence and power are relative to the image without gaps.

| | Amplitude | Phase | Place | PSLR | ISLR | Far energy | Highest beyond 500 m | Noise | Dark ground: coherence, power |
|---|---|---|---|---|---|---|---|---|---|
| No gaps, regular | 0 | 0 | 0.0 mm | -19.3 dB | -16.6 dB | -32.5 dB | -64.2 dB | 0 | 1, 0 |
| No gaps, varying, `none` | -0.000 dB | -0.0000 | -0.0 mm | -19.4 dB | -15.8 dB | -23.1 dB | -38.0 dB | -0.13 dB | 0.962, -0.00 dB |
| ... `intervals` | +0.000 dB | -0.0000 | -0.0 mm | -19.3 dB | -16.6 dB | -32.5 dB | -64.2 dB | -0.09 dB | 1.000, -0.01 dB |
| ... `resampled` | +0.002 dB | +0.0005 | -0.5 mm | -19.4 dB | -16.4 dB | -32.3 dB | -59.5 dB | -0.06 dB | 0.999, +0.14 dB |
| Gaps, `none` | -0.310 dB | +0.0000 | -0.0 mm | -19.3 dB | -15.3 dB | -21.1 dB | -36.3 dB | -0.27 dB | 0.569, +3.51 dB |
| ... `intervals` | -0.301 dB | +0.0000 | +0.0 mm | -19.3 dB | -16.1 dB | -24.8 dB | -42.4 dB | -0.22 dB | 0.646, +2.79 dB |
| ... `gaps` (before) | -0.018 dB | +0.0000 | +0.0 mm | -19.3 dB | -16.2 dB | -26.3 dB | -46.6 dB | +0.07 dB | 0.768, +2.18 dB |
| ... **`resampled`** | -0.065 dB | +0.0003 | -0.6 mm | -19.4 dB | -16.5 dB | **-31.6 dB** | **-54.9 dB** | +0.17 dB | **0.956, +0.33 dB** |

At this range fewer pulses are hit than on average (3.5 % of the amplitude is lost, not 5 %), so all numbers are milder than above.
Noise is the mean of 8000 pixels, good to about 0.05 dB. **If nothing is missing, weights by interval are slightly better than resampling**
(-64.2 against -59.5 dB); with gaps it is the other way round, by far.

## Real data

All against the official RSLC, corrections as in [real-data.md](real-data.md) and [tokyo.md](tokyo.md), pixels recorded completely.
"Before" is `gaps`. Nothing was adjusted after the first image was seen. Parts are 8 equal ones in range.

| | | Coherence | of the parts | Phase | Power | Coherent amplitude | Along | Range |
|---|---|---|---|---|---|---|---|---|
| **Tokyo**, city, A/HH | before | 0.9803 | 0.974 to 0.984 | -0.004 rad | +0.23 dB | +0.06 dB | -0.002 m | +0.001 m |
| | after | **0.9990** | 0.999 to 0.999 | -0.003 rad | +0.03 dB | +0.02 dB | -0.000 m | -0.000 m |
| City, A/HV | before | 0.9832 | 0.977 to 0.988 | -0.003 rad | +0.20 dB | +0.05 dB | -0.002 m | +0.001 m |
| | after | **0.9991** | 0.999 to 0.999 | -0.003 rad | +0.03 dB | +0.02 dB | -0.001 m | +0.000 m |
| City, B/HH | before | 0.9800 | 0.976 to 0.985 | -0.004 rad | +0.20 dB | +0.03 dB | +0.000 m | +0.008 m |
| | after | **0.9989** | 0.999 to 0.999 | -0.003 rad | +0.03 dB | +0.02 dB | +0.000 m | -0.001 m |
| City, B/HV | before | 0.9837 | 0.976 to 0.990 | -0.004 rad | +0.17 dB | +0.03 dB | +0.001 m | +0.015 m |
| | after | **0.9990** | 0.999 to 0.999 | -0.003 rad | +0.03 dB | +0.02 dB | -0.000 m | +0.000 m |
| Window moves, A/HH | before | 0.9399 | 0.921 to 0.960 | -0.003 rad | -0.10 dB | -0.64 dB | +0.003 m | +0.003 m |
| | after | **0.9979** | 0.998 to 0.998 | -0.003 rad | +0.03 dB | +0.01 dB | +0.000 m | -0.000 m |
| Window moves, A/HV | before | 0.9184 | 0.898 to 0.942 | -0.003 rad | -0.43 dB | -1.17 dB | +0.005 m | +0.003 m |
| | after | **0.9969** | 0.997 to 0.997 | -0.003 rad | +0.03 dB | +0.00 dB | +0.000 m | -0.000 m |
| Line 8000, A/HH | before | 0.9707 | 0.961 to 0.975 | -0.004 rad | +0.16 dB | -0.10 dB | +0.001 m | +0.003 m |
| | after | **0.9987** | 0.998 to 0.999 | -0.003 rad | +0.03 dB | +0.02 dB | +0.000 m | -0.000 m |
| Line 20000, A/HH | before | 0.9699 | 0.798 to 0.979 | -0.002 rad | +0.21 dB | -0.06 dB | -0.001 m | +0.003 m |
| | after | **0.9976** | 0.995 to 0.999 | -0.002 rad | +0.03 dB | +0.01 dB | +0.000 m | -0.000 m |
| Line 20000, A/HV | before | 0.9766 | 0.882 to 0.982 | -0.002 rad | +0.19 dB | -0.02 dB | +0.001 m | +0.004 m |
| | after | **0.9984** | 0.997 to 0.999 | -0.002 rad | +0.03 dB | +0.01 dB | -0.000 m | +0.000 m |
| Line 20000, B/HH | before | 0.9715 | 0.774 to 0.982 | -0.002 rad | +0.19 dB | -0.07 dB | +0.008 m | +0.067 m |
| | after | **0.9982** | 0.985 to 0.999 | -0.002 rad | +0.03 dB | +0.01 dB | +0.000 m | -0.003 m |
| Line 20000, B/HV | before | 0.9778 | 0.868 to 0.984 | -0.003 rad | +0.17 dB | -0.02 dB | +0.001 m | +0.043 m |
| | after | **0.9985** | 0.992 to 0.999 | -0.003 rad | +0.03 dB | +0.02 dB | +0.001 m | -0.000 m |
| Line 36000, A/HH | before | 0.9747 | 0.968 to 0.981 | -0.003 rad | +0.22 dB | -0.01 dB | +0.001 m | +0.004 m |
| | after | **0.9976** | 0.990 to 0.999 | -0.002 rad | +0.03 dB | +0.01 dB | +0.001 m | +0.000 m |
| **Tanegashima**, harbour, A/HH | before | 0.9901 | 0.849 to 0.997 | -0.004 rad | +0.09 dB | +0.01 dB | +0.012 m | +0.002 m |
| | after | **0.9994** | 0.995 to 1.000 | -0.004 rad | +0.02 dB | +0.01 dB | +0.004 m | +0.000 m |
| Harbour, A/HV | before | 0.9734 | 0.859 to 0.989 | -0.004 rad | +0.14 dB | -0.10 dB | +0.009 m | +0.001 m |
| | after | **0.9987** | 0.996 to 0.999 | -0.003 rad | +0.02 dB | +0.01 dB | +0.003 m | -0.001 m |
| Harbour, B/HH | before | 0.9864 | 0.849 to 0.995 | -0.003 rad | +0.13 dB | +0.01 dB | +0.015 m | -0.003 m |
| | after | **0.9986** | 0.988 to 1.000 | -0.004 rad | +0.03 dB | +0.02 dB | +0.003 m | -0.006 m |
| Sea, line 3000, A/HH | before | 0.9827 | 0.979 to 0.984 | -0.004 rad | +0.12 dB | -0.04 dB | +0.002 m | -0.000 m |
| | after | **0.9987** | 0.998 to 0.999 | -0.003 rad | +0.02 dB | +0.01 dB | +0.000 m | +0.000 m |
| Line 3000, A/HV | before | 0.9782 | 0.972 to 0.983 | -0.003 rad | +0.02 dB | -0.18 dB | +0.002 m | +0.000 m |
| | after | **0.9979** | 0.997 to 0.998 | -0.003 rad | +0.02 dB | +0.01 dB | -0.001 m | +0.000 m |
| Line 3000, B/HH | before | 0.9809 | 0.978 to 0.983 | -0.004 rad | +0.13 dB | -0.04 dB | +0.011 m | +0.012 m |
| | after | **0.9976** | 0.995 to 0.999 | -0.004 rad | +0.04 dB | +0.02 dB | +0.001 m | +0.005 m |
| Line 7600, A/HH | before | 0.9825 | 0.980 to 0.984 | -0.004 rad | +0.11 dB | -0.04 dB | +0.002 m | +0.000 m |
| | after | **0.9986** | 0.998 to 0.999 | -0.003 rad | +0.02 dB | +0.01 dB | -0.001 m | +0.000 m |
| Line 7600, A/HV | before | 0.9783 | 0.972 to 0.984 | -0.003 rad | +0.01 dB | -0.18 dB | +0.005 m | -0.001 m |
| | after | **0.9980** | 0.997 to 0.998 | -0.003 rad | +0.02 dB | +0.00 dB | +0.002 m | -0.001 m |

- **Of the coherence missing to 1, 87 to 97 % is gone** in these patches.
- Nothing got worse. The one offset that grew (harbour, B/HH, range) went from 3 to 6 mm, where a sample is 25 m. Its phase
  changed by 0.001 rad.
- Pixels recorded only partly gain as well: the first part of line 3000 goes from 0.888 to 0.903 (A/HH) and from 0.801 to 0.828 (A/HV).
- Point-like targets in the city, A/HV: power +0.02 to +0.04 dB instead of +0.12 to +0.16 dB, along-track PSLR within 0.06 dB instead of 0.29 dB.
- **An image without `--rfi on` moves towards the RSLC too**: 0.961 to 0.979 in the city. The rest is the interference
  removal, which the RSLC has.

Pictures, not in the repository: `/data/out/gapfill/coherence_before_after.png` (along the swath),
`/data/out/gapfill/blobs_before_after.png`.

### The blobs on the river

Of the target at line 34108, sample 7439, as in [tokyo.md](tokyo.md#the-blobs-on-the-river), A/HH:

| 945 to 565 lines before the target | Before | After | RSLC |
|---|---|---|---|
| Mean above the background, below the target | 62.1 dB | 65.5 dB | 65.5 dB |
| Strongest, below the target | 48.5 dB | 47.3 dB | 47.2 dB |
| Correlation of the map with that of the RSLC | 0.37 | 0.99 | |
| Coherence with the RSLC on the river; power | 0.781; +1.29 dB | 0.989; +0.00 dB | |

The blobs are now those of the RSLC: narrower, and weaker by 3.4 dB on average. **They are not gone, and their brightest pixel
is 1.2 dB brighter than before**, as it is in the RSLC. It lies where several neighbouring pulses are blind to the same part
of the chirp.

### Corner reflectors

The 13 at Rosamond ([reflectors.md](reflectors.md)), mean ± standard deviation, with neither ionosphere nor tide corrected
(with both, see [reflectors.md](reflectors.md#result) and [ionosphere.md](ionosphere.md)):

| | A/HH, `gaps` | A/HH, `resampled` | Change of each |
|---|---|---|---|
| Along track | -0.180 ± 0.064 m | -0.172 ± 0.061 m | +0.008 ± 0.016 m, at most 0.031 m |
| Slant range | +1.670 ± 0.028 m | +1.668 ± 0.027 m | -0.002 ± 0.009 m, at most 0.016 m |
| Width along, range | 5.183, 3.636 m | 5.203, 3.635 m | +0.020, -0.001 m |
| PSLR along, range | -16.97, -15.60 dB | -17.10, -15.52 dB | -0.13, +0.08 dB |
| ISLR along, range | -14.31, -13.65 dB | -14.44, -13.66 dB | -0.13, -0.01 dB |
| Cross-section | 31.33 ± 0.43 dB m² | 31.25 ± 0.41 dB m² | -0.08 ± 0.04 dB |

| Means | `gaps`, along, range | `resampled` |
|---|---|---|
| A/HV | +0.058 ± 0.411, +1.485 ± 0.252 m | +0.034 ± 0.412, +1.475 ± 0.230 m |
| B/HH | -0.155 ± 0.122, +5.466 ± 0.502 m | -0.188 ± 0.124, +5.561 ± 0.458 m |

The means in A/HH move by millimetres, and the scatter becomes a little smaller. **Single reflectors move by up to 3 cm**, more than
millimetres. Clutter alone makes each uncertain by 2.4 cm along and 1.6 cm in range, and the energy that changes near a target (-38 dB) is
as strong as that clutter. In HV (peak 19 dB above clutter) and B (28 dB, cells of 30 m) single ones move by up to 0.32 and 0.42 m, for the same reason.
The conclusions of that page stand.

## Backends, blocks, cost

| Differences above -20 dB of the peak, `resampled` | At most | rms |
|---|---|---|
| Vulkan (lavapipe) against CPU, Tokyo, 512 x 512 | 1.7e-4 rad, 6.6e-5 | 5.9e-5 |
| ... sea at Tanegashima, 64 x 512 | 1.3e-3 rad, **1.1e-3** | 1.6e-4 |
| `--block 300` against 512, Tokyo, CPU | 7.0e-6 rad, 4.6e-6 | 2.7e-6 |
| ... Vulkan | 3.5e-4 rad, 1.8e-4 | 1.1e-4 |

The patch of sea slightly exceeds the limit of 1e-3 in magnitude, in the worst of 29360 pixels, as it did before ([real-data.md](real-data.md#gpu-against-cpu): 1.04e-3).

| | `gaps` | `resampled` |
|---|---|---|
| Harbour, lavapipe, three runs | 4.2, 4.2, 4.2 s | 4.4, 4.2, 4.2 s |
| Tokyo, 512 x 4096, lavapipe, two runs | 26.9, 26.6 s | 27.1, 27.0 s |
| ... of which the estimate | | 0.12 s |
| ... reading and cleaning, one more segment at each end | 1.0 to 1.1 s | 1.5 s |
| Peak memory, 128 x 16384, Tanegashima | 2.45 GB | 2.61 GB |

All of it is on the CPU, in the thread that prepares blocks.

## What is left

A coherence of 0.9990 instead of 1 in the city. Where the rest is, by `rest.py` and an experiment:

- **The ends of the beam.** In most of the along-track spectrum the coherence is 0.9991 to 0.9997. In the city, bins
  at the two ends of the processed band and just outside it hold most of the difference. isce3 approximates the length
  of the aperture (`get_sar_duration`), we cut the beam exactly.
- **The calibration pulses** that isce3 takes for echoes. If we do the same (a modified program), a patch in the city goes from 0.9984 to 0.9988
  and the harbour from 0.9994 to 0.9996. We leave them out, as nothing was sent, and estimate them.
- **isce3's range kernel.** The gain of our image over the RSLC ripples by ±0.1 dB over the range spectrum, and is +0.2 dB at its
  edges. That is what a Knab kernel of 9 samples does, computed from its formula (`knab_ripple.py`), but for a constant of +0.02 dB.
- Dark ground stays lower (0.985 to 0.998 in the worst parts). There the same differences come from bright land elsewhere.
- One place at Tokyo, line 20000, samples 22680 to 22810, has 0.67 to 0.94 with a phase of up to 0.56 rad, before and after. It is the
  steep coast of the Izu peninsula; other heights there (22 m would do) or layover are the likely reason. Not examined.
- The last samples of the swath at Tanegashima (0.94) are the defect of isce3 in [real-data.md](real-data.md#interference).

Not explained: a constant -0.003 rad (0.06 mm of range), and +0.01 to +0.02 dB in the coherent amplitude.

## The default

`resampled` is the default since every patch above agrees better with the RSLC, the simulation says that it is also closer to the
truth, and it costs 1 %. What changes for users of the previous default:

- Images differ by what the tables show: far sidelobes, 0.1 dB in the power of point targets (the calibration in `EXT_CAL` belongs to isce3's
  processing, which has this loss, too), up to 3 cm in the place of single targets.
- Noise is 0.15 to 0.25 dB higher.
- The numbers of pulses in the program's messages count regular pulses.
- `--balance gaps` gives the previous images, `--resume` refuses to mix them.

For a product with constant intervals, isce3 skips this step. Ours does not, but then returns the recorded pulses as they are, except
for what is invalid in some of them. A gap that is at the same range in all pulses cannot be filled by any of these methods.

## Files

In `/data/out/gapfill/`, not in the repository: images with parameters, `before/` (Tanegashima with `gaps`; those of Tokyo are in
`/data/out/tokyo_rslc/`), `reflectors/`, `check/`, and in `analysis/` the scripts: `design.py` (prediction), `all.sh` and `refl.sh` (all runs), `eval.py`,
`blobs.py`, `refl.py`, `rest.py`, `knab_ripple.py`, `fig.py`.
