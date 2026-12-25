# NISAR_BP

Back-projection processing for NISAR, written in Rust with Vulkan (ash).

## Status

- Point-target simulators, over a straight line above a plane or a circular orbit
  above a spherical Earth, at rest or rotating: of range-compressed pulses, and of
  raw linear-FM chirp echoes. Echo delays are stop-and-go or exact.
- Range compression by matched filtering, with an optional spectral window and
  optional equalisation of the chirp spectrum (`src/rangecomp.rs`).
- CPU back-projector in `f64`, the reference.
- Vulkan back-projector in `f32`, for any GPU (see below).
- Both correct for the motion of the platform during the round trip, select the
  pulses for each pixel by an azimuth beam (width, squint, window), and normalise,
  if asked to (`src/aperture.rs`).
- Focuses real NISAR L0B products, on a map or radar grid, with the public orbit,
  attitude, antenna and calibration files ([docs/ancillary.md](docs/ancillary.md)).
  Removes interference and the calibration tone, if asked to. On one acquisition the
  complex image agrees with the official RSLC product to 0.01 m, 0.01 rad and 0.05 dB, with
  a coherence of 0.998 over the sea and 0.999 over land: [docs/real-data.md](docs/real-data.md).
  So does a second one, of Tokyo at 40 MHz, with 0.999 over the city: [docs/tokyo.md](docs/tokyo.md).
- Fills the gaps that transmitted pulses cut into the echoes, and makes the varying pulse intervals
  regular, with the estimator of the official processor (`src/regrid.rs`): [docs/gaps.md](docs/gaps.md).
- Predicts which surveyed corner reflectors an L0B product has, focuses a patch around each, and measures
  its position, response and cross-section. On 13 at Rosamond, California, at 40 MHz the images are 0.17 m
  off along the track and 1.67 m in slant range; with the ionosphere (from a forecast map, uncertain by
  some 0.5 m) and the tide of the solid Earth corrected, -0.12 m in range. On 4 in Oklahoma, at 20 MHz in quad-pol,
  they are 1.19 m off in range, and 0.02 m with NISAR's TEC file and the tide. That is partly circular, as NISAR's range delay was fitted on
  the reflectors there; along the track it is 0.1 to 0.3 m. The 5 MHz band is off in range by +3.9 m on one site and -3.2 m on the other
  after correction (next item):
  [docs/reflectors.md](docs/reflectors.md).
- Band B is up to 18 m off in NISAR's products, by an amount that changes from one to the next. The rule found for it
  predicted a further product to 0.2 m. Band A at 20 MHz appears to vary by 3 to 4 m, too, so the 0.02 m in Oklahoma do not hold for every
  product. Why, and an option for band B: [docs/band-b.md](docs/band-b.md).
- Corrects the delay in the ionosphere, on request, with NISAR's own TEC files as isce3 does, or
  with global maps: [docs/ionosphere.md](docs/ionosphere.md).
- Interferograms of repeated passes, unwrapping, and time series of displacement (`interferogram`, `sbas`): verified by
  simulation. The first real pair, over Tokyo, is coherent; no real time series was made yet: [docs/insar.md](docs/insar.md).
- Impulse-response analysis: peak position, -3 dB width, PSLR and ISLR along
  both ground axes. `src/analysis.rs` defines them.

```sh
cargo run -- devices                                    # list Vulkan devices
cargo run -- simulate                                   # table against theory
cargo run -- simulate --trajectory orbit --bandwidth 80 --window hamming
cargo run -- simulate --backend vulkan                  # also compares with the CPU
cargo run -- simulate --trajectory earth-fixed --timing exact --beamwidth 0.8
cargo run -- simulate --timing uncorrected              # what stop-and-go gets wrong
cargo run -- simulate --input raw                       # from raw chirp echoes
cargo run -- simulate --input raw --chirp down --pulse-duration 40 --window hamming
cargo run -- simulate --input raw --window hamming --equalise
cargo run --release -- bench                            # report on a device
cargo run -- bench single --pulses 40000 --grid 160 --beamwidth 1.1
cargo run -- help                                       # all options
cargo test -- --nocapture                               # tests, with measured values
```

Real products need the feature `hdf5` (see [docs/l0b.md](docs/l0b.md)):

```sh
cargo run --release --features hdf5 -- focus --input L0B.h5 --rslc RSLC.h5 \
    --box 30.715,130.975,30.745,131.01 --spacing 0.00005 \
    --dem dem.tif --geoid geoid.tif --output out        # latitude and longitude
cargo run --release --features hdf5 -- focus --input L0B.h5 --rslc RSLC.h5 \
    --radar-grid 7000:7512,24400:24912 --output patch   # grid of the RSLC
cargo run --release --features hdf5 -- focus --input L0B.h5 --orbit MOE.xml \
    --attitude NRP.xml --ext-cal EXT_CAL.yaml --antenna-pattern ANTPAT.h5 \
    --int-cal INT_CAL.h5 --rfi on --box 30.715,130.975,30.745,131.01 \
    --spacing 0.00005 --dem dem.tif --geoid geoid.tif \
    --output calibrated                                 # all corrections, no RSLC
cargo run --release --features hdf5 -- compare --image patch --rslc RSLC.h5
cargo run --release --features hdf5 -- reflectors --image patch --rslc RSLC.h5 \
    --csv CORNER_REFLECTORS.csv                         # position errors
cargo run --release --features hdf5 -- reflectors --input L0B.h5 --channel A/HH \
    --csv CORNER_REFLECTORS.csv --orbit MOE.xml --attitude NRP.xml \
    --ext-cal EXT_CAL.yaml --output table               # the same from the echoes
```

`--radar-box <UTC>,<slant range>,<lines>,<samples>` is a radar grid without an RSLC, and
`--look 1/2` uses half of the beam.
Without the calibration files and `--rfi on`, the antenna pattern and interference stay in the
image. `--rfi on` can also harm very bright targets and what is around them, see
[docs/tokyo.md](docs/tokyo.md#interference). `focus` writes block by block, shows the time left, and goes on with an unfinished
image if repeated with `--resume`. `--profile` shows where the time went.
[docs/performance.md](docs/performance.md) has speeds and what limits them.

Run these inside the container (`docker compose run --rm dev ...`) or natively, see
[Running on a GPU](#running-on-a-gpu).

The chain is: point target, then range-compressed pulses, back-projector (CPU or
Vulkan), impulse-response table. With `--input compressed` (the default) the
pulses are simulated directly. With `--input raw`, raw chirp echoes are simulated
and range compressed first.

- `--window` then weights the spectrum in range compression. The default is
  `none`, the plain matched filter.
- The theory table always holds the textbook values. A chirp of finite
  time-bandwidth product B T deviates from them: at 20 MHz and 25 µs (B T = 500)
  a Hamming window gives a range PSLR of -41.7 dB, not -42.7 dB.
  `tests/range_compression.rs` checks this against a model of the chirp spectrum.
- `--equalise` divides the chirp spectrum out and comes close to the textbook
  values (-42.7 dB). It is no longer the matched filter and costs a little
  signal-to-noise ratio: at B T = 500, 0.19 dB with a rectangular window, against
  0.04 dB without equalisation, and next to nothing extra with Hamming.

The theoretical values assume an aperture no longer than the full one (the
default). At 80 MHz and above, range migration lowers the along-track sidelobes
slightly below the theoretical values.

### Interferometry

From images of `focus --box` on one grid; [docs/insar.md](docs/insar.md) has the signs and limits:

```sh
scripts/insar_tokyo.sh L0B.h5 ORBIT.xml POINTING.xml [TEC.json]    # one image for each date
cargo run --release -- interferogram --first A --second B --output pair --unwrap
cargo run --release -- sbas --list images.txt --output series --reference 35.668,139.812,150
```

### Known simplifications

These concern `simulate` and the library's defaults; `focus` is described in
[docs/real-data.md](docs/real-data.md).

- By default everything is stop-and-go, every pulse contributes to every pixel, and
  the library's output is not normalised. Real data need `--timing exact` and
  `--beamwidth`, or `BackprojectionConfig::for_beam`: stop-and-go displaces the image
  by some 22 m along track.
- The processed beam is defined by the velocity and one squint angle for all ranges.
  The lever arm of the phase centre and the estimation of the Doppler centroid from
  the data are missing.
- The simulated ground is a plane or a sphere, without terrain, and the atmosphere
  delays nothing.
- The simulators neglect the Doppler shift within a pulse. In reality it displaces
  the compressed echo by up to 0.12 m in range at 20 MHz and 25 µs.
- The range band is assumed to be centred on zero frequency.
- Range compression discards the lags at which the pulse only partly overlaps the
  receive window.

## Vulkan back-projector

- `f32` cannot hold a slant range of 900 km to a fraction of a wavelength. The CPU
  therefore computes range and phase at the centre of small tiles of pixels in
  `f64`, and the shader only the differences from there. `src/bp_vulkan.rs` explains
  this and derives the error bound (0.01 rad with the default tiles of about 130 m).
  Measured against the CPU, on lavapipe: below 5e-4 rad and 5e-4 in relative
  magnitude for all pixels brighter than -20 dB.
- `--device <index|name>` selects the device. The default is the first discrete GPU,
  else an integrated one, else the CPU implementation.
- Between range samples `simulate` interpolates with a sinc of 32 taps, the reference.
  `focus` and `bench` by default first double the samples by FFT and then need 6 taps
  (`2x6`), which is faster and more accurate. `--taps` of `simulate` and
  `--interpolation` of `focus` take either form; `src/interp.rs` lists the errors.
- `--precision f64` runs the shader in `f64` as a check, on devices that can.
- Work is submitted in pieces of about 0.1 s, as Windows resets a GPU that is busy
  for 2 s.

The compiled shaders are checked in, so building needs no shader compiler. After
editing `shaders/backproject.comp`, the build runs `glslc` (from `GLSLC`,
`VULKAN_SDK` or the path). Refresh the checked-in files before committing:

```sh
NISAR_BP_UPDATE_SHADERS=1 cargo build
```

## Running on a GPU

Only the container with lavapipe has been tested. **The instructions for macOS,
Fedora and Windows are untested.**

On any system, check in this order:

```sh
cargo run --release -- devices
cargo run --release -- simulate --backend vulkan
cargo test --release --test vulkan -- --nocapture
cargo run --release -- bench --output bench.txt
```

`simulate` should report phase differences well below 0.05 rad.
`NISAR_BP_TEST_DEVICE=<index|name>` selects the device for the tests.

`bench` needs no data. Its report has the limits of the device, the accuracy against
the CPU, the speed for several interpolations, work-group sizes and dispatch
durations, and where the time goes. Lines marked `TOO LARGE` or `FAILED` are errors.
Let nothing else run meanwhile, and send back `bench.txt`. It adapts the image to the
speed of the device and is meant to take a minute or two; `--quick` is shorter. If it
finds another work-group size to be clearly faster, pass that to `focus --workgroup`.

### Container (CPU only)

`docker compose run --rm dev`, then the commands above, with `bench --quick`. This
works on any host, but uses lavapipe, not the GPU.

### macOS (untested)

Docker on macOS has no access to the GPU, so run natively:

```sh
brew install rustup vulkan-loader molten-vk     # or the Vulkan SDK from LunarG
rustup default stable
```

The program looks for the loader in `$VULKAN_SDK/lib`, `/opt/homebrew/lib` and
`/usr/local/lib`. If it finds the loader but no driver, set `VK_DRIVER_FILES` to the
path of `MoltenVK_icd.json`. Apple GPUs have no `f64`; that test is skipped, and
`bench` says `no f64 shader`.

### Fedora with an NVIDIA GPU (untested)

Install Rust (<https://rustup.rs>), the NVIDIA driver (e.g. from RPM Fusion; the RTX
50 series needs the open kernel modules) and the loader:

```sh
sudo dnf install gcc vulkan-loader vulkan-tools
vulkaninfo --summary                            # should list the GPU
```

Alternatively, in the container, with the
[NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html)
set up for Docker:

```sh
docker compose -f compose.yaml -f compose.nvidia.yaml run --rm dev cargo run
```

If only `llvmpipe` is listed, the driver did not get into the container; run natively.
If `bench` names `llvmpipe` as the tested device, add `--device NVIDIA`.

### Windows 11 (untested)

Run natively, not in WSL. Install the NVIDIA driver, which includes the Vulkan
loader, and Rust (<https://rustup.rs>) with the Visual Studio C++ build tools that its
installer offers. No Vulkan SDK is needed. Use the commands above in PowerShell; set
variables with `$env:NISAR_BP_TEST_DEVICE = "NVIDIA"`. In the report of `bench`, no
dispatch should be longer than a fraction of a second; Windows resets the GPU after 2 s.

## Development environment

Requires Docker with Compose.

```sh
docker compose build
docker compose run --rm dev             # shell
docker compose run --rm dev cargo run   # list Vulkan devices
docker compose run --rm dev claude      # Claude Code
```

- The repository is mounted at `/workspace`.
- `./data` (git-ignored) is mounted at `/data`. To use another directory, set
  `NISAR_DATA_DIR` in `.env`.
- Enable the Vulkan validation layers with
  `VK_INSTANCE_LAYERS=VK_LAYER_KHRONOS_validation`.
- The container uses lavapipe, a CPU implementation of Vulkan. It is meant for
  checking correctness, not for measuring performance.
- Claude Code asks you to log in on first use. The login is kept in the
  `claude-config` volume. To update Claude Code, run
  `docker compose build --no-cache`.
