# NISAR_BP

Back-projection processing for NISAR, written in Rust with Vulkan (ash).

## Status

Phase 1, a CPU reference in `f64`. There is no GPU processing yet.

- Point-target simulator for range-compressed pulses, over a straight line above
  a plane or a circular orbit above a spherical Earth.
- CPU back-projector.
- Impulse-response analysis: peak position, -3 dB width, PSLR and ISLR along
  both ground axes. `src/analysis.rs` defines them.

```sh
cargo run -- simulate                                   # table against theory
cargo run -- simulate --trajectory orbit --bandwidth 80 --window hamming
cargo run -- help                                       # all options
cargo test -- --nocapture                               # tests, with measured values
```

Run these inside the container (`docker compose run --rm dev ...`).

The theoretical values assume an aperture no longer than the full one (the
default). At 80 MHz and above, range migration lowers the along-track sidelobes
slightly below the theoretical values.

### Known simplifications

- Stop-and-go: the platform stands still between transmission and reception.
- No Earth rotation.
- No per-pixel aperture selection: every pulse contributes to every pixel.
- The output is not normalised.
- Range-compressed input only.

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
- Compile shaders with `glslc`. Enable the validation layers with
  `VK_INSTANCE_LAYERS=VK_LAYER_KHRONOS_validation`.
- The container uses lavapipe, a CPU implementation of Vulkan. It is meant for
  checking correctness, not for measuring performance.
- Claude Code asks you to log in on first use. The login is kept in the
  `claude-config` volume. To update Claude Code, run
  `docker compose build --no-cache`.
