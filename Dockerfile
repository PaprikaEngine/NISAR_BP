FROM rust:1.100-trixie

# mesa-vulkan-drivers provides lavapipe, a CPU Vulkan driver, so compute
# shaders run without a GPU. libhdf5-dev is for reading NISAR products.
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        glslc \
        libhdf5-dev \
        libvulkan-dev \
        mesa-vulkan-drivers \
        spirv-tools \
        vulkan-tools \
        vulkan-validationlayers \
    && rm -rf /var/lib/apt/lists/*

RUN rustup component add clippy rustfmt

# Claude Code. Containers are disposable, so update it by rebuilding the image.
RUN curl -fsSL https://claude.ai/install.sh -o /tmp/install.sh \
    && bash /tmp/install.sh \
    && rm /tmp/install.sh
ENV PATH=/root/.local/bin:$PATH \
    CLAUDE_CONFIG_DIR=/claude \
    DISABLE_AUTOUPDATER=1

# Keep Linux build output apart from the host's ./target.
ENV CARGO_TARGET_DIR=/target

WORKDIR /workspace

CMD ["bash"]
