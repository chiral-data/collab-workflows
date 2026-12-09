# workflow-037 — RFD4-Proteina De Novo Design (design doc)

Status: **built and run end to end on a GPU node.** `rfd4-proteina:2026_11_04` (10.3 GB) on
amd-c12-1, an RTX 3060 Ti with 8 GB. All six nodes have run in the image against PDB 5O45:
node 02's spec is accepted by RFD4's own parser, generation produced 61- and 101-residue binders
contacting the target, `task=monomer` produced a 70-residue single chain, and nodes 04 and 05 ran
over both multi-chain and single-chain output, and node 06 exported a tagged FASTA. The
`binder_redesign` task has since been run end to end on 4ZQK as well. This document is the
design rationale and the record
of decisions; it also holds the draft `[Workflow]` issue body and PR description for whenever the
work is filed.

## Context

`collab-workflows` has binder design (workflow-013 BoltzGen; workflow-033 RFdiffusion →
ProteinMPNN → Boltz2) and structure prediction (workflow-026 ColabFold), but nothing on the
RFD4 line. RFD4-Proteina (RosettaCommons + NVIDIA GenAIR, 2026-10-23, BSD-3) supersedes
RFdiffusion 1/2/3: one model covering monomers, binders, motif scaffolding, antibodies and
enzymes, with rich conditioning.

## Scope decisions

| Decision | Choice | Consequence |
|---|---|---|
| Scoring | **Generation only** (`~metrics`) | No AF2/OpenFold3 oracle env; small image, one GPU node. Refolding is a follow-up workflow chaining into workflow-026. |
| Task scope | **Multi-task** via `task` param | binder / motif_scaffold / monomer / binder_redesign, each a condition-spec template. |
| Inputs | **Params → generated YAML** | User supplies a structure (upload or PDB ID) + guided params; node 02 renders the condition spec. |
| CUDA | **CUDA 12** | Repo estate tops out at 12.1 (`grep cuda_version apps/applications.json`); no CUDA 13 anywhere. Uses `[all-cuda12]` + `--torch-backend cu126`. Forgoes the BioIR backend, which is cu13-only. |
| Screening | **No screening node** | Decided explicitly. See [Biosafety](#biosafety). |

## Upstream facts this design is built on

- PyPI `rfd4-proteina`; **Linux x86_64 + Python 3.12 only**; CLI `rfd4-generate`.
- Upstream's own Dockerfile uses a **slim Python base, not a CUDA base image**, with
  `RFD4_ACCELERATOR` ∈ `cu13` (default) / `cu12` / `cpu` — so `python:3.12-slim` is the right base
  and matches existing repo Dockerfiles.
- CUDA 12 install: `uv pip install --no-sources --torch-backend cu126 'rfd4-proteina[all-cuda12]'`.
- Weights: `nvidia/RFD4-Proteina` on HF, **~1.74 GB**, flow + autoencoder as a *matched pair*
  (`release-2026-10-19`), pinned revision `a06e2509c7033b010fc43614e9fd840303588502`. `HF_HOME`
  controls the cache.
- Input is a YAML/JSON **condition spec**: `input`, `contig`, `conditions` (`C_CRDGRP`, `C_SEQ`,
  `C_HOT`, `C_CRD`) with `sel('chain/res_name/res_id/atom_name')` selectors.
- Output lands in `<out_dir>/inference_samples/` as `*_generated.cif`.
- Supported GPUs: A100 / L40S / RTX6000Ada / H100 / H200 / Blackwell.
- **The CLI and Python API do not run SecureDNA screening** — only the HF Spaces apps do.

## Why `02-build-spec` is its own node

`sel()` selector and `contig` errors are the most common RFD4 failure mode, and the docs give an
explicit escape hatch: `scripts/write_condition_spec_cifs.py` renders a spec to an annotated CIF
without running the model. Running that as a separate CPU node turns a 20-minute GPU failure into a
10-second CPU failure, and `spec_preview.cif` is itself a useful artifact — the user can open it and
see exactly which atoms are conditioned.

## The numbering footgun `01-acquire-target` exists to defuse

The docs are explicit: `res_id` in `contig` and `conditions` refers to the original mmCIF
`label_seq_id`, **not** author numbering. RCSB PDB files are author-numbered, so a user typing
"hotspot A45" from a paper will usually be wrong. Node 01 emits both numberings in
`target_inventory.json`, node 02 accepts `residue_numbering` (`auth` | `label`) and translates, and
the report shows which was used.

## Conventions followed

Parameters are declared in `.chiral/workflow.toml` and **duplicated verbatim into the `job.toml` of
each node that consumes them** (the repo's established pattern — Silva auto-maps `[params.x]` →
`PARAM_X`; no `env` field, no `depends_on`).

Scripts follow workflow-026, the template-conformant reference. `run.sh` is a 5-line bash entrypoint
with `set -e` that calls `python script.py`; all parameter reading happens in Python. Every
`script.py`: `os.makedirs("./outputs", exist_ok=True)` first; `os.environ.get("PARAM_X", "<default
identical to job.toml>")`; reads literal `./inputs/<name>` or `glob.glob("./inputs/<pattern>")`;
`print(..., flush=True)`; `sys.exit(1)` after an `ERROR:`-prefixed message; no argparse, no absolute
paths, no runtime `pip install`.

Deliberately **not** copied from workflow-013: `cp inputs/* .`, bash-side param parsing, argparse
CLI flags, writing to cwd, and `pip install -r requirements.txt` at runtime (pitfall #4 in
`SILVA_MIGRATION_GUIDE.md` §9).

Node 03 builds the `rfd4-generate` argv as a **Python list passed to `subprocess.Popen` without
`shell=True`**. The `~metrics` override is a shell-expansion hazard (upstream docs quote it
specifically to stop `~` becoming `$HOME`); bypassing the shell removes that class of bug entirely.
It also sets `HF_HUB_OFFLINE=1`, so a baked-in-weights image never silently reaches for the network.

Image name `rfd4-proteina:2026_11_25`. The repo's shared-image CI
(`build-changed-shared-workflow-images.yml`) greps the tag out of `job.toml` with
`grep -A20 '\[container\]' | grep '^image'`, so **`image = "..."` must sit at column 0 within 20
lines of `[container]`** in every `job.toml`.

## What has been verified

In the image, on the GPU node (2026-11-13), against PDB 5O45 fetched from RCSB:

- **Node 01** on all three input paths — uploaded mmCIF, uploaded PDB, and RCSB fetch. Confirms the
  footgun this design is built around: chain A is author 17–145 and label 1–129, so author 45 is
  label 29, and author hotspots `A54,A56,A115` became label `38,40,99` in the spec.
- **Node 02** for all four tasks, with every spec accepted by `resolve_condition_spec_inputs()`,
  RFD4's own parser — including the synthesised monomer scaffold and the epitope derived for
  `binder_redesign`. Every validation failure also exercised: unknown task, bad or reversed length,
  out-of-range residue, missing motif, redesign == target, contig with `task=monomer`, residue
  parameter ignored by the chosen task.
- **Node 03** end to end: 61- and 101-residue binders against the target (`num_replicates=2`,
  99.3s), and a 70-residue monomer (36.9s). The output layout was read off a real run rather than
  assumed.
- **Node 04 and 05** over that real output, both the two-chain binder case and the single-chain
  monomer case.
- **Node 06** over the same output: one record per design, each carrying the `UNSCREENED` tag.
- **`binder_redesign` on 4ZQK** end to end, nodes 01-06, deriving its epitope from the existing
  binder's contacts rather than from named hotspots.

Still only exercised with stand-in data: nothing. The earlier stand-in structures (5O45 with its
chains reordered) have been superseded by real generated designs.

## Open items

Most of the original list was settled by reading the real package and building the image on the
GPU node (2026-11-12/13). What the pre-build guesses got wrong is recorded in
[Corrected after reading the package](#corrected-after-reading-the-package).

1. **VRAM headroom is unmeasured.** A 190-residue system (a 50-120 residue binder against
   129-residue PD-L1) fits comfortably on an RTX 3060 Ti with 8 GB — compute 8.6, far below
   upstream's smallest tested device, and it works. Where the ceiling actually is is still not
   established. `batch_size` is now exposed as a parameter, so there is a lever to pull when a
   larger target hits that ceiling; what remains unknown is where to set it, and the parameter
   has only been exercised at its default of 1. A run at `batch_size=2` would also be the first
   test of whether `collect_designs()` handles a batched `inference_samples/` layout, which is
   assumed rather than verified.
2. **`monomer` works, but its output quality is the open question.** The scaffold is now generated
   (see below), so the task runs; the one test design was the requested length but extended and
   poly-glutamate-tailed. Whether that is the sampler at defaults, the absence of any scoring, or
   simply one sample of one, is unknown. Upstream's own recipe uses `num_replicates=16` with
   refolding metrics, which this workflow deliberately does not have.
3. **Node 04's designed-chain-is-first assumption holds for the shapes the tasks emit** (verified:
   the designed chain comes first in real output), but a user-supplied `contig` with several
   designed segments breaks it — the extra segments are counted as target and the interface numbers
   mix designed-to-designed contacts in. Node 04 warns above two chains; it cannot see the contig,
   so it cannot do better without being given it.
4. **`task=binder_redesign` derives its epitope geometrically**, through the
   `epitope_contact_cutoff_a` parameter (default 4.5 Å, any heavy atom). Upstream publishes no
   redesign recipe, but it does define a hotspot — a target atom within 4.5 Å of a binder atom,
   count averaging about 5 and capped at 10% of eligible atoms — so the criterion and the budget
   are upstream's even though the task is not. What remains open is that the *selection* is this
   workflow's: upstream samples its hotspots randomly, and node 02 picks deterministically
   (nearest contact first, one atom per residue, no two within 5 Å) so that a seeded workflow
   gives the same spec twice. Whether a deterministic spread is as good as a random draw is
   untested. Worth revisiting if partial diffusion is ever exposed.
5. **Open Babel still prints its plugin noise** even with libxrender1 present, and `CCD_MIRROR_PATH`
   / `PDB_MIRROR_PATH` warnings appear on every invocation. Harmless, but they bury real output;
   setting those two variables in the image would quieten it.

## The monomer scaffold is synthesised, not vendored

`examples/monomer.cif` in the model repository is 3 KB of annotation with no real atoms: a single
sentinel `HETATM` at NaN coordinates, and the segment length written three ways — a component named
`100-100`, and `annotation_expsegmin_1_residue` / `annotation_expsegmax_1_residue`. Node 02 writes
the same file at the requested `binder_length`, so monomer works at any length instead of only the
100 upstream ships.

The format is undocumented, so the implementation is inferred and was therefore proven by running
it: the spec validates through RFD4's own parser with `mon_id 60-90`, and generation returns a
70-residue single chain in 36.9s. If an upstream version changes those field names this breaks, and
it breaks loudly at node 02's validation rather than silently.

The scaffold replaces `target.cif` rather than travelling as a file of its own. A file present for
one task in four would need conditional entries in two `job.toml` contracts, and Silva's behaviour
on a declared-but-absent file is unverified; writing it as the target keeps one contract across all
four tasks and the spec's `input:` constant.

## Corrected after reading the package

Before building, the package itself was read: PyPI metadata, the wheel's `entry_points.txt` and
`METADATA`, the Hydra configs, `rfproteina/utils/hub.py`, `rfproteina/utils/mask_spec.py`, and
upstream's README plus the condition-spec guide and cookbook. Six things the plan asserted from
documentation were wrong.

| Assumed | Actual |
|---|---|
| `--config=spec.yaml` | `inputs=spec.yaml` (Hydra, `main_hydra` on `configs/inference.yaml`) |
| `inference.num_replicates`, `inference.seed` | top-level `num_replicates`, `seed` |
| import name is `rfd4_proteina` *or* `rfproteina` | both exist, plus `script_utils`; a false dilemma |
| `write_condition_spec_cifs.py` script | no such script; `resolve_condition_spec_inputs()`, a function |
| spec is a bare `{input, contig, conditions}` mapping | keyed by an example id, conditions keyed by condition *value* with `{select: ...}` entries |
| HF repo is ~1.74 GB | 82.57 GB: AlphaFold2 (51.6) and OpenFold3 (21.2) refolding runtimes, native `.ckpt` copies, and the 1.74 GB bundle. The loader itself asks only for `config.json` + `model.safetensors` |

Two assumptions held: `res_id` does resolve against mmCIF `label_seq_id` ("before contig renumbers
the output"), so the whole node 01 numbering design stands; and designs do land in
`<out_dir>/inference_samples/`.

Worse than any of the above, a `binder` run set **no conditions at all** unless hotspots were
given, so the target was never held in place. Every task now applies `C_CRDGRP` over backbone atoms
plus `C_SEQ`, which is upstream's own binder recipe.

Build-time facts now established: `rfd4-proteina==0.0.3` is the newest release (requires-python
`>=3.12,<3.13`); the `[all-cuda12]` extra resolves, pulling `tmol[cu12]` and the cuEquivariance
kernels; torch lands as 2.14.1+cu126 and reports `cuda.is_available() True` on driver 580.178.04;
the image is 10.1 GB with 1.7 GB of weights at `/models`. And `libxrender1`/`libxext6`/`libsm6` are
mandatory, not cosmetic: without them Open Babel's plugin load fails, `GetSupportedInputFormat()`
returns malformed data, and `rfproteina.inference_utils.condition_spec` cannot be imported at all.

## Verification plan

Per `SILVA_MIGRATION_GUIDE.md` §6 — all must pass before the workflow is considered done.

Build-time checks (these also resolve open items 1–3):

```bash
docker build -t rfd4-proteina:2026_11_25 workflows/workflow-037/
docker run --rm rfd4-proteina:2026_11_25 rfd4-generate --help          # CLI present
docker run --rm rfd4-proteina:2026_11_25 python -c "import rfproteina" # resolve import name
docker run --rm --gpus all rfd4-proteina:2026_11_25 \
  python -c "import torch; print(torch.cuda.is_available(), torch.version.cuda)"
```

Per-node loop (`AI_WORKFLOW_GUIDE.md` §5), node 03 shown:

```bash
mkdir -p /tmp/wf037/inputs /tmp/wf037/outputs
cp workflows/workflow-037/tests/data/5o45_cropped.cif.zst /tmp/wf037/inputs/
docker run --rm --gpus all \
  -v /tmp/wf037/inputs:/workspace/inputs \
  -v /tmp/wf037/outputs:/workspace/outputs \
  -v $(pwd)/workflows/workflow-037/03-generate:/workspace \
  -w /workspace \
  -e PARAM_NUM_REPLICATES=2 -e PARAM_SEED=42 -e PARAM_DISABLE_COMPILE=true \
  rfd4-proteina:2026_11_25 bash run.sh
```

Node 03 first runs with `--dry-run` (prints resolved argv, exits 0, no GPU) — the testability
pattern workflow-026's `02_predict` uses.

Chain + end-to-end: `cp /tmp/wf037-nodeN/outputs/* /tmp/wf037-nodeN+1/inputs/` through all six
nodes, confirm `report.html` renders with a populated Mol* viewer, then run under Silva with
`export SILVA_WORKFLOW_HOME=…` and capture the green-checkmark screenshot the §6 checklist requires.

**Correctness gate:** the ground truth is the documented PD-L1 quickstart —
`contig: "50-120, /0, A17-131"` against `tests/data/5o45_cropped.cif.zst` must produce
`num_replicates` designs whose binder chain length falls in [50, 120] and which contact the target.
Anything else means the spec builder is mis-rendering. `A17-131` is reproducible only from the
committed crop: the full RCSB entry numbers the same chain `A1-129`, so a silva run on the default
`pdb_id=5o45` is the same gate stated against `A1-129`.

## Biosafety

RFD4's HF Spaces screen every input and design with SecureDNA. Neither the GitHub README nor the
model card says anything about the CLI/Python path either way — they are silent, not explicit, and
an earlier version of this document overstated that. The substance holds on stronger evidence: a
search of the whole upstream source for "securedna" returns exactly one hit, in README.md, and no
code implements screening. **The CLI/Python path performs none**, and this workflow uses it, so
designs come out unscreened.

**Decided: no screening node.** Instead the fact is recorded where it travels: a prominent notice in
the README and in `report.html`, `securedna_screened: false` in `generation_manifest.json`, and an
`UNSCREENED` tag on every record of `sequences.fasta`, which is the artifact built to leave this
workflow.

## Process note

`SILVA_MIGRATION_GUIDE.md` §8 says to open a `[Workflow]` issue and wait for approval from Rongjun
before starting implementation. Rongjun left on 2026-10-19 and the repo now has a sole maintainer,
so that gate no longer applies. Nothing in this workflow is pushed; the drafts below are here to
file whenever desired.

### Draft issue body

> **[Workflow] RFD4-Proteina de novo protein design**
>
> Add a multi-task generative design workflow built on RFD4-Proteina (RosettaCommons + NVIDIA
> GenAIR, BSD-3), which supersedes RFdiffusion 1/2/3. Six nodes: acquire target → build and
> validate condition spec (CPU) → generate (GPU) → analyze → report → export FASTA. Supports binder,
> motif_scaffold, monomer and binder_redesign tasks from an uploaded structure or an RCSB
> accession.
>
> Generation only — no refolding oracle; scoring is deferred to a follow-up workflow chaining into
> workflow-026. CUDA 12 (`[all-cuda12]`, `--torch-backend cu126`) to match the existing GPU estate.
> Designs are **not** SecureDNA-screened, since the RFD4 CLI path does no screening; the README and
> report say so prominently.

### Draft PR description

> Adds `workflows/workflow-037/` — RFD4-Proteina de novo design, 6 nodes on one shared image
> (`rfd4-proteina:2026_11_25`, `python:3.12-slim` base, weights baked at a pinned HF revision).
>
> - `01-acquire-target` — upload or RCSB fetch, normalise to mmCIF, inventory both residue numberings
> - `02-build-spec` — render the task condition spec and validate it to an annotated CIF on CPU
> - `03-generate` — `rfd4-generate` with `~metrics`, offline pinned weights, `--dry-run` support
> - `04-analyze` — geometric per-design metrics table
> - `05-report` — `report.html` with embedded data and a Mol* viewer (libraries from CDN)
> - `06-export-fasta` — one FASTA record per design, tagged `UNSCREENED`, for workflow-026
>
> Registry: root `README.md` entry #37, `workflows/CHANGELOG.md`, `apps/applications.json`.
>
> Designs are unscreened — the RFD4 CLI/Python path does not run SecureDNA. Flagged in README and
> report; no screening node by design.
