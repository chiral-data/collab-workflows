# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [2026-11-12]

### Added

- workflow-039: Antibody Developability Triage — **Gate A is met in the image, on all seven
  nodes; Gate B has not been started** (7 nodes: 01-annotate, 02-model-fv, 03-developability,
  04-humanness, 05-mutate-scan, 06-rank, 07-report). Every node runs inside
  `antibody-triage:2026_11_11` through its own `run.sh` with `--network none`, judged from the
  tree it leaves on disk: 22 cases, 105 checks, 0 FAIL, 0 gap, 39 of 39 passing checks
  falsified by one of 44 corruptions with nothing VACUOUS, 7 of 7 declared nodes exercised,
  and nothing blocked. A fifth Gate A item was added to make that claim mean something -- it reads the
  node list off the directory tree and fails on any declared node no case ran, because the
  first time this suite printed a met gate it had run two nodes of seven and satisfied every
  other item. What Gate A does not establish is that any number here is the number TAP
  defines; that is Gate B's job and no control has been run.
  - **Node 03's arithmetic is checked against an independent computation.**
    `tests/make_models.py` builds Fv structures atom by atom and computes PSH, PPC, PNC, the
    salt-bridge set, the CDR vicinity and SFvCSP itself, from Kyte-Doolittle and Tien tables
    transcribed from the papers rather than imported from the node or from biopython. Node 03
    agrees to 1e-6 on every clone. Three facts measured in the image make the construction
    sound: a residue carrying a single heavy atom gets a real ProtOr radius and is not NaN; a
    lone atom measures 1.048 of its Tien reference so everything placed more than ~3 A apart
    is comfortably exposed; and a residue caged by twelve others can be driven to any chosen
    exposure, including exactly 0.00. Six pre-registered cases that had been unimplementable
    now run, and nine checks that had no implementation have one -- PSH as four written-out
    pair terms (0.5991935); the salt-bridge substitution moving PSH 0.7649 -> 0.3669 while
    PPC and PNC go 0.0 -> 0.04 across a 0.3 A edit; a residue node 03 reports at exactly the
    0.075 exposure threshold being counted as exposed, with the adjacent measurable value one
    sphere point below it excluded; SFvCSP's sign following the chains and surviving a
    relabelling, over four clones all built to |6| so magnitude cannot mask a sign error; a
    nanobody reporting null rather than the green 0.0 an absent chain multiplies to; and node
    05's dry run resolving all nine real settings while writing nothing. What none of it
    establishes is that these are TAP's numbers: two readings of one formula can agree and
    both differ from the paper. That is D1 and D4, and both are unrun.
  - Inclusivity at exact equality is not constructible and is not claimed. SASA is quantised
    at 0.13519 A^2 for a lone carbon, so no geometry puts a relative exposure on 0.075
    exactly and the suite cannot see whether the source says `>=` or `>`. Recorded in
    tests/README.md under Known gaps rather than asserted.
  - **Two defects came out of the first seven-node run, neither reachable by reading.** Node
    05 handed AbLang2 a joined `"VH|VL"` string where its paired model takes a
    `[heavy, light]` pair, so it raised ValueError on 100% of the clones it was ever given --
    while exiting 0, writing every declared output and recording `n_proposals: 0` in a
    manifest nothing read. Fixing the input shape exposed a second defect underneath it:
    AbLang2 scores the string it formats internally, `"<VH>|<VL>"`, four characters longer
    than `"VH|VL"`, so the node's hand-computed row offsets were wrong by one in VH and by
    three in VL -- a defect that could only ever have produced plausible proposals for the
    wrong residues, since the rows exist and the probabilities are real. The guard meant to
    catch exactly that compared `len(probabilities) < len(query)`, which 234 rows against a
    230-character query passes. Offsets are now read off AbLang2's own `add_extra_tokens` and
    verified against each chain's annotated sequence before scoring, the guard compares
    exactly, and two checks pin both -- one requiring the scan to account for every clone and
    actually scan one, one joining every proposal back to node 01's annotation on the IMGT
    number.
  - **The first external number the workflow has produced is a warning.** Node 03 put the
    bundled panel's mean CDR-vicinity PSH at 67.4 against the published CST mean of
    123.30 +/- 16.60 -- -3.4 SD -- and emitted its calibration warning. Both clones flagged
    red on PSH, and both are ordinary human antibodies. The direction matches the documented
    exposure-reference deviation, but n=2 cannot estimate a mean, so control D1 keeps its
    pre-registered verdict of NOT INTERPRETABLE. No PSH flag this workflow emits should be
    read as a developability judgement until D1 runs on a real clinical-stage set.
  - `tests/audit_ports.py` grew the mirror question -- every declared port against the code --
    and found node 02 declaring `panel_manifest.json` and node 04 declaring `clones.fasta`
    with neither node's code touching either path. Both declarations removed; both nodes
    already declare `annotations.json`, so the dependency edge on node 01 is unchanged.
  - The image was built on 2026-11-24 --
  `antibody-triage:2026_11_11`, 4.59 GB -- which settles the open question of whether
  bioconda's anarci co-solves with openmm and pdbfixer at python 3.11: it does, with no
  conflicts. Every weight bake printed its ready message and ANARCI numbered a known VH at
  build time. Resolved versions are recorded in the workflow README; the three pins held and
  the solver chose python 3.11.18, anarci 2024.05.21, hmmer 3.4, openmm 8.6.1, pdbfixer 1.12,
    torch 2.15.0+cpu, biotite 1.6.0, biopython 1.88.
  - Two findings from the build itself, both recorded rather than fixed: the
    `continuumio/miniconda3` base is deprecated upstream and prints a deprecation warning on
    every container start, so it will appear in all seven nodes' logs on Silva; and `FROM` is
    unpinned, so the next build is not the image that was measured. biotite supplies the SASA
    behind every developability metric, so a different biotite is a different PSH, and node
    03's `implementation` block does not record which one it ran.
  - First workflow on `main` that treats antibodies *as antibodies*: the existing docking
    (-016, -017), structure (-012, -018, -026) and design (-013, -033, -037) workflows have no
    concept of a CDR. Answers "which of these clones do we express?" for a panel. The unmerged
    `workflow-abodybuilder3` branch (June 2026) does predict antibody Fv structures with
    ABodyBuilder3 and overlaps with node 02; recorded as open item 8 rather than ignored.
  - CPU only, deliberately — no GPU node at all. ABodyBuilder2 is ~seconds per antibody and
    AbLang2 scores a panel in one forward pass per clone, which is what makes triaging a few
    hundred clones affordable rather than triaging a hand-picked ten.
  - Antigen deliberately out of scope: no epitope mapping, no paratope-from-complex analysis,
    no affinity prediction. Including them would force a complex predictor and a GPU, costing
    the workflow its only real advantage. Users are pointed at -012/-016/-018 instead.
  - Node 03 reimplements the five TAP developability metrics from the Methods of Raybould et
    al. (PNAS 2019, CC BY), because TAP ships as a web service with no redistributable source:
    PSH/PPC/PNC pair sums over the CDR vicinity, SFvCSP, and total CDR length, with the
    paper's own exposure (>=7.5% relative ASA, Shrake-Rupley), CDR-vicinity (exposed CDR and
    anchor residues plus exposed residues within 4 A) and salt-bridge (<=3.2 A N+-O-)
    definitions. Thresholds are Table 2's, cited, with the amber bands implemented inclusively.
    Labelled "TAP-style" everywhere.
  - Two deviations from TAP are recorded in `developability.json` rather than hidden: whole-
    residue relative ASA against Tien et al. (2013) instead of side-chain exposure against a
    Yang Zhu & Blundell reference we do not have, and ABodyBuilder2 models where TAP calibrated
    on ABodyBuilder v1. Node 03 reports the panel's PSH mean against the published
    clinical-stage mean (123.30 +/- 16.60) and warns past 3 SD, so a calibration offset is
    visible rather than silent.
  - Humanness via promb's `human-oas` 9-mer set (MIT, pip-installable) rather than BioPhi's
    OASis, which needs a 22 GB database download. MHC-II prediction omitted entirely: the field
    standard is academic-use-only and mhcflurry is class I, so humanness is reported as a proxy
    and labelled as one rather than shipping a licence violation or a misread class-I score.
  - Node 05 re-screens every AbLang2 proposal: no new liability motif, no newly unpaired
    cysteine, and no substitution that pushes a flagged clone further in its flagged direction.
    Dropped proposals are written out with the rule that rejected them.
  - Classic ANARCI rather than the better-maintained ANARCII, because ImmuneBuilder imports
    `anarci` by name in the code path before every prediction; two numbering engines that can
    disagree on CDR boundaries would be worse than one stale engine.
  - Whole image is BSD-3/MIT/Apache-2.0 — no academic-only component, no large download.
  - Shared image `antibody-triage:2026_11_11` (`continuumio/miniconda3`, Python 3.11, Torch CPU
    wheels; OpenMM, pdbfixer and ANARCI from conda-forge/bioconda because they are conda-first
    upstream). ImmuneBuilder 1.2, ablang2 0.2.1 and promb 1.0.2 pinned exactly, with all model
    weights and the humanness database baked in at build time so every node runs offline.
  - Nothing is filtered at any stage: liabilities and developability flags are columns, ranking
    is a sort, and per-clone failures are recorded rather than fatal — a node fails hard only
    when every clone fails or an input is missing.
  - `tests/unit_checks.py`: 112 dependency-free checks over CDR/anchor derivation, motif
    scanning, the hydrophobicity normalization, the pair sums on synthetic geometry,
    salt-bridge detection, every Table 2 boundary, the re-screen rules and the ranking order.
    Writing them found a real bug: the cysteine rule rejected any parity change, which would
    have blocked repairing an already-unpaired cysteine; it now rejects only newly odd counts.
  - A fixture suite with a written merge gate, following the 037 -> 038 -> 040 lineage:
    `tests/README.md` holds Gate A and Gate B, `tests/fixtures.json` holds 60 cases naming 67
    checks, and an expectation keeps `"status": "open"` only until a fix closes it (31 of 69
    are now enforced). `run_fixtures.py` stages and runs and judges nothing;
    `check_fixtures.py` judges a tree on disk and runs nothing, so the same tree can be
    re-judged after an expectation changes. 22 cases run in the image over all seven nodes:
    105 checks, zero failures, zero gaps, and every passing check broken on purpose by one of
    44 corruptions (39 of 39 falsified, nothing vacuous). Staging emulates Silva by resolving
    each DECLARED input by basename, so a declaration that matches nothing is reported rather
    than becoming an empty directory and a green run.
  - Running it found four defects that reading had not. Nodes 03 and 07 declared
    `models/*.pdb`, which Silva matches by basename and therefore stages as nothing; node 07's
    empty-viewer warning was guarded so it could only fire in the harmless case and stayed
    silent when the models directory never arrived; node 06 preferred its own recount of
    `n_liabilities` over node 01's figure without saying so; and `flags.csv` can contradict
    itself between its colour columns and its `n_red`/`n_amber` pair, with the pair silently
    winning — which puts a clone whose flag column reads `red` at the top of the shortlist.
    Node 06 now reports both disagreements in a `WARNING` naming the clone and both figures.
  - A design recheck before implementation corrected five things from the first draft: TAP uses
    IMGT CDR definitions (not North, which is only its canonical-form clustering), Table 2's
    absolute thresholds are published (so `tap_threshold_set` defaults to `clinical`), the
    metric formulas are fully specified in Methods, ImmuneBuilder's `save()` always refines (so
    the unrefined path adds error B-factors itself), and the exposure reference is a genuine
    deviation rather than a detail.

## [2026-07-24]

### Added

- workflow-034/035/036: real-pipeline counterparts of workflow-030/031/032, split into their own
  workflow numbers so mock and real runs are separate catalog entries instead of one workflow
  number serving both behaviors via `run.sh`.
  - Each node's `run.sh` delegates to `run_real.sh` by default; carries the real computation
    scripts (`build_cell.py`, `analyze.py`, etc.), `.mdp` files, and `apps/*/Dockerfile` from
    its workflow-030/031/032 counterpart. No `run_mock.sh` or `output_files/`/`sample_outputs/`
    — those stay solely on the mock side to avoid duplicating pre-computed data.
  - `.chiral/workflow.toml` titles drop the `(Mock Run)` prefix.
  - Closes #208.

### Changed

- workflow-030/031/032: reverted `run.sh` back to delegating to `run_mock.sh` by default
  (undoing #206/#207's switch to `run_real.sh`), now that the real pipeline lives in
  workflow-034/035/036. `.chiral/workflow.toml` titles keep the `(Mock Run)` prefix, which is
  accurate again.
  - Removed `run_real.sh`, the real computation scripts, `.mdp` files, and `apps/*/Dockerfile`
    from each node — that code now lives solely in workflow-034/035/036 to avoid duplication.
    README.md points to the real-pipeline counterpart for anyone who needs it.
  - Part of #208.

## [2026-07-12]

### Added

- workflow-032: Heat-Resistant Plastics — Tg / Thermal Stability MD (4 nodes: build-cell, cooling-series, measure-tg, report)
  - AMECC Theme 3: estimates glass-transition temperature, thermal expansion, and high-temperature dimensional stability for battery-case/separator resins (PPS, PA66, PBT, PEEK, PP) via a melt-quench cooling series.
  - Reuses the GAFF2/antechamber/acpype pipeline and `polymer_md`/`gromacs` images from workflow-030/031 — no new Dockerfile needed.
  - Node 01 writes both PDB and SDF from RDKit and feeds the SDF (exact bond orders) to antechamber, avoiding the aromatic-backbone tleap valence failure workflow-031 hit for PET.
  - Node 03's bilinear Tg kink fit flags itself unreliable (`tg_reliable: false`) when the glassy/rubbery segment slopes are nearly parallel and the fitted intersection falls far outside the sampled temperature range, instead of silently reporting a nonsensical extrapolated Tg.
  - Crystallinity (low/medium/high) approximated via initial packing density fraction — documented as trend-only, not a true semi-crystalline lattice.
  - Fixed a degenerate Tg fit (barostat compressibility was water's 4.5e-5 bar⁻¹ instead of a polymer-appropriate 2.0e-6 bar⁻¹, letting the cell drift instead of condense) — tracked for workflow-030/031 in #198.
  - Added mock mode (same pattern as workflow-033): `run.sh` downloads pre-computed `output_files/<node>/` outputs by default; real computation moved to `run_real.sh`. `sample_outputs/` holds a verified reference run's final report.
  - Closes #196.

## [2026-04-08]

### Added

- workflow-016: DiffDock-PP Antibody-Antigen Docking Pipeline (6 nodes: complex-splitting, structure-prep, feature-extraction, inference, analysis, comparison)
  - Comprehensive pipeline for rigid-body docking of antibody-antigen complexes.
  - Aligned with Silva v0.5.1 standards:
    - Implemented `PARAM_` prefix for all runtime environment variables.
    - Leveraged automatic GPU detection (removed manual `use_gpu` flags).
    - Added `params.json` for headless execution support.
  - Performance Optimizations:
    - Pre-downloaded ESM-2 model weights (`esm2_t33_650M_UR50D`) in Docker image to eliminate 2.5-minute runtime download bottleneck.
    - Forced GPU acceleration for inference node.
  - Improved Stability:
    - Fixed fragile `grep` patterns for input resolution in comparison node.
    - Synchronized parameter defaults (10 samples, 20 steps) across all scripts.

## [2026-02-13]

### Added

- workflow-012: Boltz-2 Structure Prediction (4 nodes: sequence-upload, structure-prediction, report, molstar-visualization)
  - Migrated from pre-migration structure_prediction/ directory
  - Reuses boltz_dashboard.py from container-images-for-potter for HTML report generation
  - Includes official prot.yaml example (141 residue protein)
  - GPU-accelerated prediction with Boltz-2
  - Mol* 3D visualization of top-ranked models
- workflow-013: BoltzGen Binder Design (4 nodes: target-upload, binder-design, report, molstar-visualization)
  - New workflow for AI-based protein/peptide binder design
  - Two examples: antibody Fab vs PD-L1 (7uxq), peptide vs BeetleTERT (5cqg)
  - New boltzgen_dashboard.py for design quality assessment
  - GPU-accelerated design with BoltzGen
  - Mol* 3D visualization of top-ranked designs

## [2026-01-06]

### Changed

- workflow-007/03_visualize/generate_output.py: Improved HTML output with full-page responsive layout
  - Wrapped 3Dmol viewer in a complete HTML document structure
  - Full-page viewer container (max-width: 1400px)
  - Added zoom-out script to show protein at 70% for better overview
  - Clean header with title, card-style viewer with shadow
  - Added UI controls for protein representation styles (Cartoon, Stick, Sphere, Line, Surface)
  - Fixed: Surface now properly removed when switching to other representations

## [2025-12-08]

### Added

- workflow-007/example.py: Merged 3 visualization scripts with configurable options (pocket_style, render_method, representation)
- workflow-007/example.py: Tested with pocketeer docker image - successfully generated pocket_visualization.html and rotating GIF
- workflow-007/example.py: Added output_format option ("html", "gif", or "both")
- workflow-007: Split example.py into 3 modular scripts (tested):
  - 01_download/download_pdb.py: Download PDB file
  - 02_pocket/calculate_pockets.py: Calculate pockets and save to JSON
  - 03_visualize/generate_output.py: Generate HTML/GIF visualization
- workflow-007/03_visualize: HTML visualization now uses pocket_style and representation options
  - receptor_cartoon/receptor_surface based on representation setting
  - sphere_scale adjusted based on pocket_style (2.0 for single_sphere, 1.0 for filled_surfaces)
- workflow-007: Added Chiral workflow configuration:
- workflow-003: Migrated from old silva config format to new format:
  - Converted workflow.json to workflow.toml
  - Merged node.json into job.toml for all 6 jobs
  - Updated container.docker_image to container.image
  - Added name, description to job.toml files
  - Removed deprecated node.json and workflow.json files
  - Tested successfully with silva
