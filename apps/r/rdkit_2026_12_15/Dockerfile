# RDKit 2026.09.1 from conda-forge: CPU-only cheminformatics base for SMILES/descriptor/fingerprint nodes
FROM mambaorg/micromamba:2.3.3

USER root

ENV DEBIAN_FRONTEND=noninteractive \
    PATH=/opt/conda/bin:$PATH \
    MPLCONFIGDIR=/tmp/matplotlib

RUN apt-get update && apt-get install -y --no-install-recommends \
    wget \
    zip \
    unzip \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

RUN micromamba install -y -n base -c conda-forge \
        python=3.12 \
        rdkit=2026.09.1 \
        pandas \
        numpy \
        scipy \
    && micromamba clean -afy

WORKDIR /workspace

# Jobs run as the host UID, so nothing the image needs at run time may live under /root;
# MPLCONFIGDIR keeps matplotlib's cache off an unwritable home.
ENTRYPOINT []

# Default command, used for verification
CMD ["python", "-c", "import rdkit; print(rdkit.__version__)"]
