# Antibody developability triage: ANARCI + ImmuneBuilder + AbLang2 + promb.
#
# This is a conda base image, not python:3.x-slim, and that is forced rather than preferred.
# ImmuneBuilder's refinement step needs OpenMM and pdbfixer, and its sequence checks
# `from anarci import validate_sequence, anarci, scheme_short_to_long` — classic ANARCI, which
# needs the HMMER binaries and the germline HMM library alongside the Python package. All three
# are conda-first (upstream's own install instructions say so), so this follows the
# workflow-016 pattern: conda for those, pip for everything else.
#
# CPU only, deliberately. Every node in this workflow runs on CPU: ABodyBuilder2 is
# ~a second per antibody and AbLang2 scores a panel in seconds, so a 500-clone run needs no
# GPU at all. That is the economic point of this workflow — see README "Requirements".
FROM continuumio/miniconda3

ENV PYTHONDONTWRITEBYTECODE=1 \
    TORCH_HOME=/models/torch \
    PROMB_CACHE=/models/promb \
    HF_HOME=/models/hf \
    OMP_NUM_THREADS=1

# Python 3.11: ANARCII (if ever swapped in, see the pipeline doc) requires >=3.11, promb >=3.8,
# and ImmuneBuilder is unpinned. 3.11 is the newest version all of conda-forge/bioconda carry
# these packages for.
RUN conda install -y -c conda-forge -c bioconda \
      python=3.11 \
      anarci \
      hmmer \
      openmm \
      pdbfixer \
    && conda clean -afy

# Torch CPU wheels only. The default index would pull the full CUDA runtime (~2.5 GiB) for a
# workflow that never touches a GPU.
RUN pip install --no-cache-dir \
      --index-url https://download.pytorch.org/whl/cpu \
      torch

# Pinned exactly, all BSD-3 or MIT:
#   ImmuneBuilder 1.2  — ABodyBuilder2 / NanoBodyBuilder2 / TCRBuilder2 (BSD-3)
#   ablang2      0.2.1 — paired antibody language model for the mutation scan (BSD-3)
#   promb        1.0.2 — human 9-mer peptide prevalence, the OASis-like score (MIT)
# biotite supplies SASA (Shrake-Rupley) for the hydrophobic/charged patch metrics, and
# biopython supplies the isoelectric point estimate. No LGPL/GPL components, and nothing
# academic-licence-only — see the pipeline doc on why NetMHCIIpan is absent.
RUN pip install --no-cache-dir \
      ImmuneBuilder==1.2 \
      ablang2==0.2.1 \
      promb==1.0.2 \
      "biotite>=1.5" \
      "biopython>=1.88" \
      numpy scipy pandas

# Bake every model weight and reference database into the image, so no node needs the network.
# ImmuneBuilder downloads its weights on first use (`are_weights_ready` / `download_file` in
# ImmuneBuilder/util.py), AbLang2 downloads on `pretrained()`, and promb fetches its predefined
# databases on `init_db`. Instantiating each one at build time is what populates the caches.
# Each bake step that needs a chmod does it in its own RUN: a chmod in a later RUN copies
# every file it touches into a new layer, which would store these checkpoints twice.
#
# ImmuneBuilder is the one that needs none. It downloads with requests and writes with a
# plain open(), so its weights land 0644 under root's default umask and a non-root UID can
# read them. That is a claim about an umask, so the non-root check at the end of this file
# is what actually holds it: if it is ever wrong, the build fails there rather than Silva
# failing at run time.
RUN python -c "\
from ImmuneBuilder import ABodyBuilder2, NanoBodyBuilder2; \
ABodyBuilder2(); NanoBodyBuilder2(); \
print('ImmuneBuilder weights ready')"

# Those three paths are declared for tools that honour them, and as of these pins none does:
# grepping the installed ImmuneBuilder, ablang2 and promb for TORCH_HOME, HF_HOME and
# PROMB_CACHE returns nothing at all, and every weight in this image actually lands in
# site-packages. Torch itself does read TORCH_HOME. They are created and left writable by any
# UID so that a non-root run which does reach for one can write, rather than failing to mkdir
# under a read-only "/" -- the same failure 038 hit through $HOME.
RUN mkdir -p /models/hf /models/promb /models/torch && chmod 1777 /models /models/*

# AbLang2 does not use huggingface_hub, whatever HF_HOME above suggests. Its load_model.py
# joins "model-weights-<model>" onto its OWN package directory, downloads a tar.gz and
# extracts it with `tar -zxvf` as root -- and GNU tar as root restores the owner and the mode
# stored in the archive. Measured in the 2026-11-24 image: model.pt (179 MB) and hparams.json
# land -rwx------ 1000:1000, so every UID except 1000 and root is refused and AbLang2's own
# loader fails on open(). Same effect as 038's issue #290, a different cause, and no env var
# can move it: the path is computed from __file__. Nothing writes here at run time, so the
# files need to be readable and not writable. The path is asked of the package rather than
# written out, so a version that renames the folder does not silently stop being chmod-ed.
RUN python -c "\
import ablang2; \
ablang2.pretrained(model_to_use='ablang2-paired', random_init=False, ncpu=1, device='cpu'); \
print('AbLang2 weights ready')" && \
    chmod -R a+rX "$(python -c 'import ablang2, os; print(os.path.dirname(ablang2.__file__))')"

# promb needs no chmod, and this is measured rather than assumed: its three databases ship
# inside the wheel at promb/resources (a 14 MB OASis 9-mer table and two UniProt FASTAs), pip
# installs them 0644 root:root, and init_db('human-oas') creates no file anywhere -- the bake
# below adds nothing to the image that `find -newer` can see. It is kept because a miss here
# is a node-04 failure on first run, and because the non-root check at the end opens it.
RUN python -c "\
from promb import init_db; \
init_db('human-oas'); \
print('promb human-oas database ready')"

# Smoke-test ANARCI's HMM library at build time rather than discovering it is missing in node 01.
RUN python -c "\
from anarci import anarci; \
seq='EVQLVESGGGVVQPGGSLRLSCAASGFTFNSYGMHWVRQAPGKGLEWVAFIRYDGGNKYYADSVKGRFTISRDNSKNTLYLQMKSLRAEDTAVYYCANLKDSRYSGSYYDYWGQGTLVTVS'; \
n,_,_=anarci([('h',seq)], scheme='imgt', output=False); \
assert n[0], 'ANARCI failed to number a known VH'; \
print('ANARCI ok')"

# Everything above is baked as root, but silva runs containers as the invoking host's UID so
# that bind-mounted outputs stay owned by the user. That UID has no /etc/passwd entry, so HOME
# resolves to "/" and every library that caches under $HOME dies on a read-only root -- which
# is how 038 failed every node at import (issue #290). These point the caches at /tmp instead.
ENV HOME=/tmp \
    XDG_CACHE_HOME=/tmp/.cache \
    MPLCONFIGDIR=/tmp/.config/matplotlib \
    TMPDIR=/tmp

# Prove it rather than assert it: open everything a node opens, as a UID that exists in no
# passwd file and owns nothing in this image. This is the build-time check 038 did not have,
# and it is cheap because the weights are already here. The drop to the unprivileged UID is
# os.fork + os.setuid, so the check needs nothing outside Python -- no setpriv, no su -- and
# the statement form is expressions only, no blocks, so it stays a single RUN. `sys.exit` and
# not `raise SystemExit`: in a conditional expression, `raise X if code else print(...)` binds
# as `raise (X if code else print(...))`, so a PASSING check raises None and fails the build
# with a TypeError. That is how this read on its first real run -- the check did its job, said
# so, and then killed the build anyway. `sys.exit` is a call, so only the failing branch
# raises.
RUN python -c "\
import os; \
vh='EVQLVESGGGVVQPGGSLRLSCAASGFTFNSYGMHWVRQAPGKGLEWVAFIRYDGGNKYYADSVKGRFTISRDNSKNTLYLQMKSLRAEDTAVYYCANLKDSRYSGSYYDYWGQGTLVTVS'; \
pid=os.fork(); \
(os.setgroups([]), os.setgid(65534), os.setuid(65534), \
 __import__('ImmuneBuilder').ABodyBuilder2(), __import__('ImmuneBuilder').NanoBodyBuilder2(), \
 __import__('ablang2').pretrained(model_to_use='ablang2-paired', random_init=False, ncpu=1, device='cpu'), \
 __import__('promb').init_db('human-oas'), \
 __import__('biotite.structure'), \
 __import__('anarci').anarci([('h',vh)], scheme='imgt', output=False)[0][0] or os._exit(3), \
 print('every weight and database opened as UID 65534', flush=True), \
 os._exit(0)) if pid==0 else None; \
code=os.waitstatus_to_exitcode(os.waitpid(pid,0)[1]); \
__import__('sys').exit(f'this image is not usable by a non-root UID (exit {code}). Something \
baked above is root-only or writes outside /tmp; chmod it in the RUN that writes it.') if code \
else print('non-root check passed', flush=True)"

WORKDIR /workspace
