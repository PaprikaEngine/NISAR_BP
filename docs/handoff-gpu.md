# Handing over to a machine with a GPU

Written on 2026-12-25 in the CPU-only container (lavapipe), at commit 09939d2. Everything
below "has been measured" means: on lavapipe. **No real GPU has run this code before.**

## 1. First, in this order

```sh
cargo run --release -- devices                        # the GPU, not llvmpipe, must be chosen
cargo run --release -- simulate --backend vulkan      # phase differences well below 0.05 rad
cargo test --release --test vulkan -- --nocapture     # GPU against CPU
cargo run --release -- bench --output bench.txt       # nothing else running meanwhile
cargo test --release --features hdf5                  # 217 tests; needs the HDF5 development files
```

Please keep `bench.txt` and the output of the Vulkan tests: they are the first evidence from a
real device. What to look at:

| Question | Where | Known from lavapipe |
|---|---|---|
| Is the f32 path as accurate as claimed? | `bench.txt`, accuracy against the CPU; tests | below 5e-4 rad and 5e-4 relative magnitude above -20 dB |
| Does the f64 shader run (NVIDIA: yes, Apple: no)? | `bench.txt` says `no f64 shader` if not | runs |
| Speed | `bench.txt`, pixel·pulses per second | 4.5e8/s with `2x6` on 12 cores |
| Best work-group size | `bench.txt`; pass it to `focus --workgroup` | no clear winner from 16 to 256 |
| Any dispatch longer than a fraction of a second? | `bench.txt` | Windows resets a GPU busy for 2 s |
| Limits of the device | `bench.txt` | storage buffers up to 128 MiB on lavapipe; a GPU differs, `--memory` and `--block` may need other values |

Known and unexplained:

- `tests/vulkan.rs` segfaults now and then **on lavapipe** (2 of 29 runs; also before the InSAR
  commit). Whether a real driver does is unknown. If it does, that is a bug of ours to find.
- One pixel over the sea exceeds the limit of 1e-3 in relative magnitude between GPU and CPU
  (1.04e-3 to 1.1e-3) in a real-data comparison.
- Two runs of the same command on lavapipe differ by about 1e-7 relative. A GPU may differ more;
  compare with `nisar-bp compare --image A --with B`.

## 2. Data

The products are not in the repository. `./data` of the host is `/data` in the container. Tokens:
`.env` with `EARTHDATA_TOKEN=...` (git-ignored; never print or commit it). Searching needs no token:
<https://api.daac.asf.alaska.edu/services/search/param?dataset=NISAR&processingLevel=RRSD&...>;
collections of the ancillary files are in [ancillary.md](ancillary.md) and [insar.md](insar.md).

What is on the first machine, and what each is for:

| File | Size | For |
|---|---|---|
| `NISAR_L0_PR_RRSD_037_139_A_156S_20261208T195623_...` Tokyo, 40+5 MHz | 24.2 GB | full frame; InSAR |
| `NISAR_L1_PR_RSLC_037_139_A_019_4005_DHDH_A_20261208T195626_...` | 19.0 GB | the official image to compare with; radar grid |
| `NISAR_L0_PR_RRSD_036_139_A_156S_20261126T195622_...` Tokyo, 12 days earlier | 24.2 GB | InSAR pair |
| `NISAR_L0_PR_RRSD_038_024_A_148S_20261212T202843_...` Tanegashima, 20+5 MHz | 1.4 GB | **smallest real test**, with its RSLC |
| `NISAR_L1_PR_RSLC_038_024_A_017_2005_DHDH_M_20261212T202846_...` | 6.9 GB | |
| `NISAR_L0_PR_RRSD_038_024_A_156S_20261212T202851_...` | 21.7 GB | second half of that RSLC (mixed mode) |
| `NISAR_L0_PR_RRSD_039_013_D_238S_20261224T023847_...` Rosamond | 59.4 GB | corner reflectors, 40 MHz |
| `NISAR_L0_PR_RRSD_034_062_A_201S_20261028T114511_...` Oklahoma, quad-pol | 27.8 GB | corner reflectors, 20 MHz |
| `NISAR_L0_PR_RRSD_037_172_A_151S_20261211T040303_...` Shirase Glacier | 4.8 GB | pictures |
| `NISAR_L0_PR_RRSD_037_130_D_151S_20261208T055843_...`, `..._037_095_A_153S_20261205T194938_...` Ross Island | 3.1, 1.6 GB | pictures |
| `data/anc/` orbits, pointing, TEC, calibration, reflector surveys | about 1 GB | everything |
| `data/out/tokyo/dem/`, `data/out/fullframe/dem/`, `data/out/dem/` terrain and geoid | 0.5 GB | focusing on terrain |

Copy what a task needs, or download it again. The smallest end-to-end check on real data is
Tanegashima: the commands are in [real-data.md](real-data.md), and the image should agree with the
RSLC to 0.01 m, 0.01 rad and a coherence of 0.998 to 0.999.

## 3. Work that was waiting for a GPU

1. **Does the GPU image equal the CPU image on real data?** Focus the harbour patch of
   Tanegashima with `--backend vulkan` and with `--backend cpu`, and `compare --image ... --with ...`.
   On lavapipe: millimetres, below 1e-3.
2. **Tokyo, the whole frame of the RSLC** (2.09e9 pixels, 16.7 GB of output). Stopped here at 2 %;
   alone it would take 8 h on lavapipe. Files to copy and the command:
   `data/out/fullframe/OTHER_MACHINE.md` (the command is repeated below). Then compare with the RSLC
   in tiles: `data/out/fullframe/compare_tiles.py` (a whole-frame `compare` needs about 60 GB of
   memory).
3. **Time series of Tokyo Bay for SBAS**: 15 passes of track 139 from 2026-06-23 to 2026-12-20,
   24 GB each. Running here at about an hour a pass (`data/out/insar/bay/`, box
   `35.45,139.60,35.80,140.10`, spacing 0.00004, no TEC for any date). On a GPU the focusing should
   take minutes; the download remains. Script: `scripts/insar_tokyo.sh` with `BOX` and `OUT` set.
   The images already made here (875 MB each) can be copied instead of made again, **if** the same
   options and box are used for the rest.
4. Full-size pictures of Antarctica (1.3e9 and 1.9e9 pixels) were not attempted here.
5. Performance work has only ever been tuned on lavapipe ([performance.md](performance.md)). The
   balance between CPU (reading, range compression, per-tile references in f64) and GPU will be
   different; `focus --profile` shows where the time goes. Expect the CPU side to become the limit.

The full-frame command, from the repository root:

```sh
cargo build --release --features hdf5
D=data; A=$D/anc; T=$D/out/fullframe/dem
./target/release/nisar-bp focus \
  --input $D/NISAR_L0_PR_RRSD_037_139_A_156S_20261208T195623_20261208T195739_P05036_F_J_001.h5 \
  --rslc $D/NISAR_L1_PR_RSLC_037_139_A_019_4005_DHDH_A_20261208T195626_20261208T195651_P05036_N_P_J_001.h5 \
  --radar-grid 0:39520,0:52908 --channel A/HH \
  --orbit $A/NISAR_ANC_J_PR_MOE_20261209T132336_20261207T205942_20261209T025942.xml \
  --attitude $A/NISAR_ANC_L_PR_NRP_20261210T024342_20261208T185942_20261210T002942.xml \
  --ext-cal $A/NISAR_LSAR_EXT_CAL_20250730T000000_05.yaml \
  --antenna-pattern $A/NISAR_ANTPAT_20231129T093104_01.h5 \
  --int-cal $A/NISAR_LSAR_INT_CAL_20250730T000000_04.h5 \
  --rfi on \
  --dem $(ls $T/*.tif | paste -sd,) --geoid $D/out/tokyo/dem/egm2008_kanto.tif \
  --backend vulkan --profile --resume --output $D/out/fullframe/tokyo_AHH
```

`--rfi on` because the RSLC had interference removed: on 512 x 512 patches the coherence with it
is 0.998 to 0.999 with, and as low as 0.82 without. Try a small `--radar-grid` first
(`19504:20016,26198:26710` is the middle of the frame).

## 4. State of the results

- Against the official RSLC: offsets of millimetres, 0.004 rad, coherence 0.997 to 0.999
  (Tanegashima 20 MHz, Tokyo 40 MHz). [real-data.md](real-data.md), [tokyo.md](tokyo.md), [gaps.md](gaps.md).
- Against surveyed corner reflectors: range within some decimetres to a metre, limited by the
  ionosphere; along track 0.1 to 0.3 m. NISAR's requirement is not shown to be met.
  [reflectors.md](reflectors.md), [ionosphere.md](ionosphere.md).
- The 5 MHz band is displaced in range by an error in `slantRange` of the L0B products, a rule
  confirmed on a fifth product; the official RSLCs have it too. [band-b.md](band-b.md).
- InSAR and SBAS: verified by simulation; one real pair of Tokyo is coherent (0.81 in the brighter
  half) without co-registration. Sign and size of displacements are not checked against an official
  product. [insar.md](insar.md).
- Not in the documents yet (2026-12-25): the precise orbit (POE) against the medium one (MOE) on
  2026-11-26 changes the Tokyo image by 0.033 rad, 0.6 mm in range, coherence 1.0000; products
  of the modes 151S and 153S (Antarctica) were focused without changes to the code.
- Open: the official TEC file for 2026-12-24 (Rosamond) and the POE for 2026-12-08 were not
  published yet; 80 MHz, right-looking and VV-transmit dual-pol products were never tried; default
  of `--rfi` (off; needed where interference is strong, harms one bright yard in Tokyo).

## 5. How the work has been organised

- Nothing is tuned to the official product or to the reflectors: inputs are the public ancillary
  files only, and anything empirical is an option that is off by default and labelled.
- Results are reported with what was not verified. A prediction is written down before the
  measurement where a hypothesis is tested ([band-b.md](band-b.md)).
- The CPU back-projector in f64 is the reference for the GPU.
- Checks before a commit: `cargo test` and `cargo clippy --all-targets`, both with and without
  `--features hdf5`, and `cargo fmt --check`.
- Pictures for viewing are made outside the program (decibels between percentiles); they are in
  `data/out/view/`.
