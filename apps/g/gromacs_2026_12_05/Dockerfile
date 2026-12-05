# GROMACS 2025.3 with CUDA from conda-forge (NGC stops at 2023.2)
FROM mambaorg/micromamba:2.3.3

USER root

ENV DEBIAN_FRONTEND=noninteractive \
    PATH=/opt/conda/bin:$PATH

RUN apt-get update && apt-get install -y --no-install-recommends \
    wget \
    zip \
    unzip \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# The build host has no GPU, so the __cuda virtual package must be overridden for the solve.
RUN CONDA_OVERRIDE_CUDA=12.9 micromamba install -y -n base -c conda-forge \
        "gromacs=2025.3=nompi_cuda*" \
    && micromamba clean -afy

WORKDIR /workspace

# micromamba's entrypoint activates under `set -f`, which breaks GMXRC's completion glob
# and exits 1; the gmx wrapper on PATH picks the SIMD build without activation.
ENTRYPOINT []

# Default command, used for verification
CMD ["gmx", "--version"]
