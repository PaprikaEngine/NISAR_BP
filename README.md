# NISAR_BP

Back-projection processing for NISAR, written in Rust with Vulkan (ash).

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
