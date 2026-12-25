# NISAR L0B (RRSD) products

What `src/l0b.rs` assumes about the format, where each item comes from, and what
real data need beyond it. Besides simulated products by JPL, two real products have
been read and focused, and one of them compared with the official image: see "Checks",
[real-data.md](real-data.md) and [tokyo.md](tokyo.md).

## Use

The reader needs libhdf5 and is behind the feature `hdf5`, off by default:

```sh
cargo run --release --features hdf5 --example l0b_info -- FILE.h5 > info.txt
```

This is the first thing to run on a real file. It prints what the reader makes of
the file, an error for each item it cannot read, and then every group, dataset and
attribute as stored. Large datasets are only sampled. Names are defined in one
place, `l0b::paths`.

The binding is `hdf5-metno` 0.15.5, the maintained fork of the `hdf5` crate. It
finds an installed libhdf5 (here 1.14.5, serial) by itself; elsewhere set
`HDF5_DIR`. Its feature `static` builds the library from source instead; that has
not been tried.

## Sources

- **S**: product specification JPL D-102267 Rev G, 8 July 2026 (*not* D-102264):
  <https://cumulus.asf.earthdatacloud.nasa.gov/PUBLIC/DATA/NISAR/NISAR_D-102267_RevG_NASA_SDS_Product_Specification_L0B_RRSD_CRSD_w-esigs.pdf>,
  linked from <https://nisar-docs.asf.alaska.edu/rrsd/>
- **I**: isce3 at commit `eb8eaf6e1b7716e00f4b0038ce9535a8d776bcbb`,
  <https://github.com/isce-framework/isce3>. "Raw.py" and "DataDecoder.py" are in
  `python/packages/nisar/products/readers/Raw/`, "focus.py" in
  `python/packages/nisar/workflows/`.
- **T**: isce3's test products in `tests/data/`, written by JPL's radar echo
  emulator (REE).

## Items the reader uses

Below `/science/LSAR` (or `/science/SSAR`, of which only the name is confirmed, by
isce3's `readers/Base/Base.py`). *Optional* items may be absent.

| Item | Meaning | Confirmed by |
|---|---|---|
| `identification/lookDirection` | `Left` or `Right`; case varies between files | S table 5-2, T |
| `identification/*` (strings) | printed only | S table 5-2, T |
| `RRSD/swaths/frequency{A,B}/tx{H,V,L,R}/rx{H,V}/{HH,...}` | samples, `[pulse, range]` | S 4.3, I Raw.py, T |
| `.../tx?/UTCtime`, `@units` | transmit time, `seconds since <epoch>` | S table 5-3, I Raw.py, T |
| `.../tx?/UTCTime` | older spelling of it | I Raw.py (comment) |
| `.../tx?/slantRange`, `slantRangeSpacing` | m; see "Range" | S table 5-3, I, T |
| `.../tx?/centerFrequency`, `rangeBandwidth` | Hz | S table 5-3, I, T |
| `.../tx?/chirpDuration`, `chirpSlope` | s; Hz/s, signed | S table 5-3, I, T |
| `.../tx?/chirpWaveform` | sampled pulse; optional, shown only | S table 5-3, T |
| `.../tx?/nominalAcquisitionPRF` | Hz; optional, shown only | S table 5-3, T |
| `.../tx?/rangeLineIndex` | pulse counter; optional, shown only | S table 5-3, I, T |
| `.../tx?/numberOfSubSwaths`, `validSamplesSubSwath1..5` | `[start, end)` per pulse | S table 5-3, I Raw.py, T |
| `.../tx?/calType` | 0 HPA, 1 LNA, 2 BYPASS, 255 invalid; optional | S 4.3, I `antenna/transmit_receive_module.py`, T |
| `.../rx?/BFPQLUT` | decoding table, `f32` | S 4.3, I DataDecoder.py, T |
| `.../rx?/basebandPhaseCorrection` | complex factor per pulse; optional | S 4.3 (since Rev F), I Raw.py, focus.py |
| `.../rx?/pulseHasValidSamples` | optional flag per pulse | I Raw.py only; **not in S** |
| `...@isReceiveOnly` on the samples | `True` or `False`; optional | S table 5-3 only (new in Rev G) |
| `RRSD/lowRateTelemetry/orbit/{time,position,velocity}`, `time@units` | ECEF, m and m/s | S 4.5.1 and table 5-5, I `cxx/isce3/core/Serialization.h`, T |

The hypothesis that telemetry is under `RRSD/telemetry` holds for files from
before 2020 only (I, `open_rrsd`), which the reader does not support.

### Samples

Real and imaginary parts are stored as `u16` indices, in a compound type with the
fields `r` and `i`, and a sample is `(LUT[r] + j LUT[i]) * basebandPhaseCorrection`
(S 4.3; the tables of S say "CFloat32", contradicting its text). The table is not
linear. In T it has 65536 entries, up to ±33391. The decoder of isce3 also accepts
complex `f32` and `f16` without a table; so does this one.

The down-conversion refers to the opening of the receive window, so the phase
jumps whenever the window moves, about every 10 s. `basebandPhaseCorrection`
removes this. **It is absent from the files T**. In the second real file the window moves seven
times. Where it does so within an aperture, targets are sharp with the correction and
double without ([tokyo.md](tokyo.md#where-the-receive-window-moves)). If a real file lacks it,
apertures that span such a change will be degraded.

### Range

`slantRange` is `c t / 2`, with `t` counted from the *start* of the pulse. S does
not say so; I does (focus.py: "Range delay is defined relative to _start_ of TX
pulse", and the way it changes the axis on compression), and T confirms it. As
`rangecomp::Chirp` counts from the centre of the pulse, the reader subtracts half
the pulse length from the start of the receive window.

**The start of `slantRange` appears to be wrong by up to one sample** in products in which the receive window moves: up to 25 m in band B,
6 m in A at 20 MHz, nothing at 40 MHz. For B the rule was confirmed by a prediction, for A it is less certain. `Channel::range_start_error` infers it from the telemetry; it is used only with
`--band-b-alignment empirical`. See [band-b.md](band-b.md).

`UTCtime` could refer to the start or the centre of the pulse. That is a few
centimetres along track, and has not been resolved.

### Invalid samples

Invalid are samples outside all sub-swaths, samples that are not finite, pulses
with `pulseHasValidSamples` false, and those with `calType` LNA or BYPASS. During
the latter nothing is transmitted; S 4.3 says not to use them for images. In T
they hold 24 times less power than the others.

- S describes `validSamplesSubSwath` both as marking the gaps (3.7) and as marking
  the valid samples (table 5-3). The latter is right: in T the samples between the
  ranges are zero. That the end is exclusive is in the description attribute in T
  and in I.
- Empty sub-swaths can contain huge fill values, which are clipped as in I.
- Missing pulses are left out of the file, not filled in (S 4.3).

### Replica

It is computed from `chirpSlope` and `chirpDuration`, as in I. `chirpWaveform` is
not used: in two of four files T it agrees with that chirp (correlation above
0.99, first sample at the start of the pulse), but in the other two it is centred
2 MHz lower, although the echoes are not in the one that can be read. `l0b_info`
compares them, and prints the mean frequency of the echoes, which should be small.

Its length matters, as range delays count from its first sample: `floor(fs T + 1)`, rounded up to
an odd number, in I and in both real files (495, 1571 and 27 samples). Use
`Chirp::nisar_replica`; `Chirp::replica` can be two samples shorter.

## Checks

`tests/l0b.rs` writes files and reads them back, up to the focused target. Writer
and reader share one understanding of the format, so this proves the plumbing
only.

`tests/l0b_isce3.rs` reads files T, if they have been downloaded to `data/isce3`
(ignored by git; the commands are in the test). `REE_L0B_out17.h5` holds a point
target of known position. The orbit interpolated to its zero-Doppler time gives
the range in isce3's run configuration to 0.1 mm. Focused, the target is 2 mm
along track and 6 mm across track from the position in isce3's
`REE_CR_INFO_out17.csv`, and the cross-track width is 0.8 % over theory. This
confirms the range reference, time base, frame of the orbit, signs of phase and
chirp, and the decoding.

One real file has been read (cycle 38, December 2026; 20 + 5 MHz, HH and HV). Its
layout is as described here. Focused, it agrees with the official RSLC product to
0.02 m. `tests/real_data.rs` repeats a small part of this if the files are there.
Peculiar to it:

- The first 615 pulses have `calType` 255 and no valid sub-swath (both ends are
  4294967295), but samples that are not zero. `pulseHasValidSamples` is true for them.
- `chirpWaveform` equals the analytic chirp, sampled symmetrically about its middle.
- `orbitType` is `FOE`, a forecast, 20 m off along track.

A second real file (cycle 37, December 2026; 40 + 5 MHz, HH and HV, 76 s) has the same layout, item
by item. It has no pulses with `calType` 255. The receive window moves every 10 s; `slantRange` stays
the same for all pulses, and the valid samples begin elsewhere.

A quad-pol file (cycle 34, October 2026; 20 MHz with HH, HV, VH and VV, and 5 MHz with HH and HV, 73 s, ascending):

- Pulses in H and V alternate. `txH` and `txV` have their own times and `rangeLineIndex`, which count
  in steps of 2, and a pulse in H has one in V next to it. The interval is constant, so the gaps are at fixed ranges.
- **The loop-back measurements in the telemetry have a row for every pulse in either polarisation**, `calType` too. They are told
  apart by `rangeLineIndex` (`src/antenna.rs`). Measurements without transmission are only among the pulses in V.
- `frequencyB/txV` is there, with arrays of samples, but with a carrier and a bandwidth of 0: band B is sent in H only.
- The attributes `description` and `isReceiveOnly` of the samples name the wrong transmitted polarisation. The names of the
  groups are right: reflectors are bright in `txH/rxH` and `txV/rxV`.

## Not confirmed

- `pulseHasValidSamples` other than true, and `isReceiveOnly` other than false, in a file not
  written here. For `pulseHasValidSamples`, booleans and 8-bit integers are accepted.
- `_FillValue` on the samples. I `share/nisar/examples/alos_to_nisar_l0b.py` writes
  one; the reader ignores it. `l0b_info` shows it.
- S-band products beyond the group name.

Diagnostic mode 2 (a third dimension for the receivers) is refused.

## Needed for real data, but not in the reader

`src/focus.rs` adds exact timing, the dry troposphere, the range delay from an RSLC
product or a calibration file, the beam direction, terrain and the weights of the
pulses. On request, `src/antenna.rs` corrects the antenna pattern, and `src/rfi.rs`
removes the calibration tone and interference. External files are described in
[ancillary.md](ancillary.md). `src/ionosphere.rs` corrects the
ionosphere, if asked to.

| Effect | What the product provides | Remark |
|---|---|---|
| Quality of the orbit | `orbit/orbitType`; also the letter before the last two fields of the file name (P precise, M medium, N near real-time, F forecast, T telemetry) | A name ending in `_F_J_001.h5` means a *forecast* orbit. S 2.2: the L1 processor normally uses better, separate orbit files. `RslcFile::orbit` reads that of an RSLC product, `ancillary::parse_orbit` orbit files. |
| Antenna phase centre | the orbit is said to be that of the phase centre (S 4.5.1); `lowRateTelemetry/attitude/quaternions` rotate from antenna to ECEF axes | No lever arm is given, and isce3's focus.py applies none that I found. Orbits from elsewhere may refer to another point. |
| Motion between transmission and reception | nothing needed | Handled by `Timing::LightTime`. Stop-and-go puts the image 23 m off along track. isce3 solves for the delay per pixel (`cxx/isce3/focus/BistaticDelay.icc`). |
| Troposphere | nothing | Metres of range delay. `geolocation::dry_troposphere` is isce3's simple model, `dry_troposphere_model: tsx`. |
| Ionosphere | nothing | Metres at L band. External: [ionosphere.md](ionosphere.md). |
| Electronic delay | nothing in S. (T has `rangeDelayAdjustment`, zero, which S lacks.) | isce3 takes a range delay per bandwidth and polarisation from an external calibration file (`share/nisar/schemas/rslc_calibration.yaml`). Read by `ancillary::ExternalCalibration`. |
| Antenna pattern, receive beams | attitude; `RD`, `WD`, `WL`, `sampleRateDBF`, `listOfRxTRMs`, `listOfTxTRMs`, `caltone`; under `highRateTelemetry/tx?/rx?/QFSP?`, `CHIRP_CORRELATOR_{I,Q}{1,2,3}_*` and `CP_CAL_TYPE_*0` | Handled by `antenna::AntennaPattern`. The patterns themselves are external. The beam is 0.9° off the normal in azimuth, as the external patterns show, too. |
| Calibration tone, interference | `lowRateTelemetry/DRT/MISC/CP_IFSW_CALTONE_PHASE_STEP_?`: frequency of the tone, as 2⁻³² of 240 MHz above 1200 MHz | Handled by `rfi::Cleaning`, before compression as in isce3. |
| Terrain height | nothing | Pixels need heights above WGS84, not above sea level: `dem::Terrain`. |
| Varying pulse intervals | exact times per pulse | Handled by back-projection; `focus::Balance` evens out the weights. |
| Leap seconds | nothing | Ignored, as in isce3. |
