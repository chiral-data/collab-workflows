# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [2026-12-11]

### Changed

- workflow-029 (node 04): `msa_mode` is now an enum of ColabFold's four `--msa-mode` values, and
  `[[external_services]]` declares the ColabFold MSA server for all three `mmseqs2_*` values,
  not only the default. The README says the same.

## [2026-12-10]

### Changed

- workflow-900 (Sleep): marked `test_only = true` in `.chiral/workflow.toml` (#295), so the
  Blueprints list shows it only where test Blueprints are enabled.
## [2026-11-25]

### Added

- workflow-040: Binder Design Validation — **Gate A is met in `colabfold:2026_10_08` on all
  57 cases; Gate B Phase 1 and Phase 2 are met on the GPU** (6 nodes: 01-ingest-designs,
  01b-align-target, 02-build-prediction-inputs, 03-predict, 04-score,
  05-filter-and-report). Depends on workflow-037: it reads 037's `*_generated.cif` and
  `design_metrics.json`, and extends `workflow-037/tests/make_designs.py` in place. Four
  sample designs ship in `input_files/`, with the `design_metrics.json` workflow-037 node
  04 wrote for them, so 040 runs end to end without running 037 first.
  - The self-consistency filter 037 deliberately omits. Every metric 037 reports is
    geometric, and all of them look ordinary on a design that folds into nothing, so each
    sequence is refolded with a predictor that never saw it and compared against the
    backbone it was designed as.
  - Reads 037's structures rather than its exported FASTA: a sequence alone cannot be
    compared against a backbone that stayed behind.
  - Two tiers gate the merge. Tier 1 scores hand-built predictions whose correct answer is
    known, and every passing check is broken on purpose and required to fail, because 037
    shipped four checks that passed for the wrong reason. Tier 2 runs real predictions on
    the GPU under `--network none` against designed positive and negative controls.
  - `plddt_binder` is measured and does not gate alone: a 115-residue poly-alanine scores
    95.81, above the real design. `sc_rmsd_A` is the metric doing the discriminating.
  - Interface scoring (`score_interface`) is built, off by default and **uncalibrated**.
    `iptm` and `pae_interaction` are reported and do not gate, pending Phase 3 controls.
    Measured since, on a real 24-design batch: the two metrics that *do* gate cannot be
    calibrated to separate the classes at all — a design whose chains pass through the
    target beats a deposited binder on both of them at once — so Phase 3's target moves to
    the interface pair and its blocker is labels rather than GPU time.
    `workflow-040/tests/reference/real-batch-24design-5o45.md`.
  - What the gating pair is blind to, 037 already measures. Node 04 now reads both
    `steric_clash` and the `min_interchain_ca_distance_A` behind it, **sinks** a flagged
    design to the bottom of the order, warns naming it and its distance, and renders the
    distance as its own report column. It sinks rather than gates: `design_metrics.json`
    is an optional input, so a threshold built on it would admit everything whenever the
    file is absent (§8.13), and `passes` stays whatever the thresholds decided — which
    for a clashing design can be true, because the monomer prediction never sees the
    target. Carrying the distance is also what separates "measured and clean" from "could
    not be measured": 037 reports no clash in both cases. Enforced by `clash-sunk-at-12`.
  - `01b-align-target` is the only node permitted egress, declared as
    `[[external_services]]` per AI_WORKFLOW_GUIDE.md §1.6. The designed sequences ARE
    inputs to it, carried in `design_inventory.json`; what keeps them out of the outgoing
    payload is `assert_no_designed_sequence()` immediately before the POST, checked by the
    suite. The declaration is disclosure, not enforcement.
  - Designs remain un-screened upstream, and passing validation makes synthesis more
    likely: the SecureDNA notice travels into every artifact here.
  - Design doc and decisions in `workflows/workflow-040/validation_pipeline.md`; suite and
    merge gate in `workflows/workflow-040/tests/README.md`.

## [2026-11-20]

### Added

- workflow-038: BioEmu2 Equilibrium Ensemble Emulation — run end to end on a GPU
  (6 nodes: 01-prepare-system, 02-fetch-msa, 03-sample, 04-propagate, 05-analyze, 06-report).
  - Conformational ensemble emulation on BioEmu2 (Microsoft Research AI for Science, MIT,
    public preview 2026-10-20). First workflow in the repo that samples how an existing
    protein *moves* rather than predicting one structure or designing a new one.
  - Covers all three BioEmu2 modes by parameter: `predict-structure`, `sample-equilibrium`,
    and time-lagged `propagate`.
  - `02-fetch-msa` is its own CPU node: the alignment is the only step needing the public
    internet, so fetching it to disk turns a server outage or rate limit into a seconds-long
    CPU failure instead of a failed GPU job, and lets `03-sample` run with `HF_HUB_OFFLINE=1`.
    User-supplied `<chain>.a3m` files skip the server entirely — today only when the node is
    run directly with Docker, since Silva's one file-typed parameter routes to node 01 (open
    item 7); `msa_depth` does not apply to an uploaded alignment and the node says so rather
    than appearing to subsample it. The alignment moves between
    nodes as the directory `msa`, declared by name rather than as `msa/*.a3m`: Silva matches an
    `inputs` entry by basename, so the pattern staged nothing and nodes 03/04 sampled with no
    alignment at all. Both now refuse to run when node 02 reported protein chains and no A3M
    arrived, since `EmuSession` otherwise fetches its own over the network and the manifest
    would still name node 02's. A heteromer's **positionally paired** alignment is written and
    reattached as well (`msa/<chain>.paired.a3m`): `load_a3m_msa` always returns an unpaired
    MSA, and BioEmu2's pairmixer substitutes zeros for a missing paired feature, so carrying
    only the unpaired half degraded every multi-sequence complex without failing.
  - Nodes 03/04 drive the BioEmu2 Python API rather than its CLI, because the CLI exposes no
    flag for a pre-computed MSA. `num_steps` *is* exposed: `EmuSession.sample()` takes
    `sampler: SamplerPreset | Sampler`, so `sampler_from_preset(preset, mode=…, num_steps=…)`
    reaches the step count. A default run still passes the string preset.
  - Node 01's `system_inventory.json` travels the length of the pipeline, so the report states
    the chains and token count node 01 measured rather than re-reading them from the topology.
    Node 03 prints BioEmu2's own largest-fitting-batch estimate from that token count and warns
    when the batch exceeds it, without applying it — `batch_size` changes which samples are
    drawn, so deriving it from the card would break reproducibility across GPUs.
  - `04-propagate` always writes its declared outputs, passing the ensemble through as an
    identity propagation when disabled, because Silva has no conditionally-skipped node and a
    declared-but-unwritten output is a silent failure.
  - Nodes 04-05 bind the XTC to the System's own topology rather than parsing `topology.cif`,
    sidestepping mdtraj's mmCIF support entirely.
  - Shared image `bioemu2:2026_11_20` (`python:3.12-slim`, 9.58 GB; CUDA 12.6 via the
    `[cuda12]` extra because the `[cuda]` extra needs a CUDA 13 driver the estate lacks and
    pins no torch version at all). Compute-capability floor **measured** rather than inherited:
    `torch.cuda.get_arch_list()` in the built image returns `sm_50 … sm_90`, so `sm_70` is
    present (V100 works) and `sm_100` is absent (not B200). HF checkpoint pinned to
    `dd4b0c1b69984b68edcb6200a544213be4d75242` (1.91 GiB); measured in the image: openmm 8.6.1,
    mdtraj 1.11.2, torch 2.13.0+cu126, numpy 2.4.6, biotite 2.0.0. Registered in
    `apps/applications.json`.
  - The image also pre-warms **126 chemical component definitions** into `BIOEMU2_CCD_CACHE`
    and `BIOEMU2_TEMPLATE_CACHE`. Anything that is not a standard residue — an ion, a cofactor,
    a terminal cap, a modified residue — is built from its CCD entry, which bioemu2 downloads
    from `files.rcsb.org` the first time it meets the code, from inside `system.topology`: a
    call nodes 01, 03, 04 and 05 all make. Five of the seven test entries needed one (1CLL `CA`
    and `EOH`, 1A3N `HEM`, 1AKE `AP5`, 5PTI `PO4`/`UNX`/`DOD`, 2ZTA `ACE`), and node 01 used to
    swallow the failure into a warning and write `n_tokens: null`, which also made the
    batch-size advice and the >10k GPU-fit guard unreachable on every holo system. Node 01 now
    fails there — nodes 03-05 build the same structure — and every node that builds a topology
    names the component and the cache in the error.
  - Node 01 exposes upstream's `include_ligands` and `exclude_ligands`, lists every non-polymer
    component it kept by CCD code in `system_inventory.json`, and warns about two classes worth
    a second look: placeholders (`UNX`, `UNK`, `UNL`, `DUM` — density the depositor could not
    identify) and solvent that upstream does not treat as solvent (`DOD`, the deuterated water
    of a neutron structure; `System.from_cif` omits `HOH` and keeps `DOD`). `n_polymer_residues`
    is labelled for what upstream documents it to be — the entity sequence, including residues
    the input structure does not resolve, so 1CLL is 148 where its crystal resolves 144.
  - Node 03's `--dry-run` is a gate rather than a parameter echo: it verifies the alignment was
    staged, resolves the topology, and compares each staged A3M's query row against the sequence
    the system states for that chain. bioemu2 compares neither — not `get_msa`, not
    `load_a3m_msa` — so an alignment for a different protein was accepted and produced an
    ensemble whose frame count, physicality rate and geometry were all unremarkable.
  - Node 05's collapse warning fired below `1e-3` nm, which an XTC's 0.001 nm coordinate
    quantisation makes unreachable: one conformation written twice and read back measures about
    0.002 nm apart. Now 0.01 nm, with the measurement recorded next to the constant.
  - A single frame is no longer reported as a collapsed ensemble. `mode = structure` with
    `num_samples = 1` is the configuration the README recommends for predicting one folded
    structure; node 05 reported `max_nm: 0.0` over zero pairs for it — the collapse signature —
    and then warned that the ensemble had collapsed and to check the mode. `pairwise_rmsd` now
    carries `n_pairs: 0` with null statistics, node 05 states that a spread needs two frames,
    and node 06's tile reads *n/a, needs 2+ frames*. Measured on a GPU: 1UBQ returns one frame
    at Rg 1.1616 nm and the bundled Trp-cage 1L2Y one at 0.7146 nm against 0.6868 expected,
    both physical under `high_quality` checking. One frame from an *equilibrium* run is still
    a wasted run, and the spurious warning was the only thing that had said so, so node 03
    warns before the GPU time is spent and node 05's message is keyed off the mode node 03
    recorded. Two fixtures hold both halves, because a node that said nothing in either case
    would pass a single-mode fixture.
  - Node 05 could not finish clustering below the RMSD measurement's own noise floor.
    `mdtraj.rmsd` is a float32 QCP, so a frame against itself reads 0.0013-0.0018 nm, not 0;
    the membership test `matrix[centre, i] <= threshold` therefore excluded a cluster centre
    from its own cluster once `rmsd_cluster_threshold_nm` dropped under that, the unassigned
    set never shrank, and the node spun on the GPU until something killed it. The parameter
    was validated only as positive, so `0.001` reached it. The centre is now absorbed
    unconditionally — a frame is in its own cluster by definition — and the node warns that
    nothing can cluster below the floor rather than returning one cluster per frame in
    silence. The hint and the README now give the usable band (0.1-0.3 nm) and, for 1UBQ's
    12-frame ensemble, the measured distribution behind it.
  - The GPU campaign reported a green run for a system whose first node died.
    `check_campaign.py` turns FAIL into SKIP for a check that needed a node at or after the
    one that aborted, because an output nobody wrote is not evidence.
    `check_failure_was_reported` is the check that distinguishes a reported resource limit
    from a silent death, and it reads node 01 — so an abort *at* node 01 converted the judge
    together with the fifteen checks it was meant to judge: 0 pass, 0 fail, 16 skipped, exit
    0. It is now excluded by identity rather than by node index, and a unit check holds it.
    The two propagation checks that read node 05 while declaring node 04 were failing rather
    than skipping when node 05 was what died.
  - The GPU campaign judged whichever directories were in its results tree rather than the
    cases the driver ran. A scratch directory left behind reported as a system that failed
    every check after node 01, and a system the driver was asked for but never reached left no
    directory and so appeared nowhere in the report. `run_gpu_campaign.sh` now records its
    case list in `results/campaign_cases.txt` and the checker reads it: an undeclared
    directory is named and ignored, and a declared case with no directory fails.
  - Node 04 could publish a physicality verdict that contradicted its own manifest: the
    `check_physicality` call and the `.save()` were in one `try`, so a check that succeeded
    and then failed to write left `physicality_checked: true` with a pass count in the
    manifest beside a JSON file declaring the verdict unavailable.
  - Documentation corrections, all against re-measured values: the globular-scaling
    expectation for a 20-residue chain is 0.6868 nm, not 0.697; 1BNA is 24 tokens (a B-DNA
    dodecamer duplex), not 69; 2ZTA's Rg is 1.41x the scaling, not 1.39x. The campaign table
    had been quoting token counts as residue counts, which is what put the wrong expectations
    in it — tokens are one per polymer residue and one per *ligand atom*, so 5PTI is 65 tokens
    over 58 residues. Measured one code at a time on 5PTI: `PO4` costs five tokens, `UNX` and
    `DOD` one each, and the file's 63 D2O molecules over 189 atom rows arrive as a single
    `DOD` component worth a single token — so node 01's "1 solvent component" warning now says
    it counts components rather than waters, since what is kept is a stray component and not a
    solvent shell.
    1.5244 nm over 4 clusters (a parallel coiled coil, so 1.41× the globular scaling is the fold
  - `tests/`: a fixture suite over seven real RCSB entries (`tests/README.md`), split into an
    offline driver (`run_fixtures.sh`: unit checks, nodes 01-02 plus node 03 `--dry-run`,
    refusals and their counter-cases, and nodes 04-06 over deterministic ensembles) and a GPU
    campaign (`run_gpu_campaign.sh`) that runs the whole pipeline for real against the MSA
    server. Every check compares what a node *reported* against an independent measurement of
    the input: `probe_entry.py` parses `_atom_site` by hand, so it shares no parser with the
    code under test. 1CLL is there because a calcium ion is an atom named `CA` and mdtraj's
    `name CA` matches atom names, which silently puts 148 atoms in a 144-C-α selection. The
    campaign driver records each node's exit status next to its log, and the checker uses it to
    separate a node that ran and produced nothing from one that was never reached: a system too
    large for the card reports its downstream checks as skipped-with-the-reason, and a separate
    check requires that the node which stopped said why before it did. A `FAIL` therefore always
    means a node that ran and got something wrong. Against `bioemu2:2026_11_20` the offline
    suite reports 70 pass / 0 fail / 0 gap / 2 skipped and the campaign 86 pass / 0 fail /
    42 skipped; two successive campaigns returned every measured number identical, so seed 42
    reproduces a run rather than merely labelling one. Two findings were in the suite itself:
    `make_ensembles.py` seeded from `hash()`, which Python salts per process, so its fixtures
    were redrawn on every run while claiming to be byte-identical; and the medoid check
    required `rmsd_to_medoid_nm` to be zero at the medoid, which mdtraj's float32 RMSD never
    returns (0.0013-0.0018 nm for a frame against itself). Together they made a check that
    passed or failed on the dice. Both are fixed, and the check now asserts the medoid is the
    argmin with its own distance below that floor.
  - Coverage gaps closed in the same pass, each of them a parameter the workflow advertises
    and no test had ever set: `exclude_ligands` and `include_ligands` (two 5PTI fixtures,
    measured — 65 tokens with `PO4`/`UNX`/`DOD`, 63 with the placeholder and the heavy water
    dropped, 58 with every component dropped, which is the polymer residue count exactly),
    the combination of the two that upstream forbids (a refusal naming which parameter does
    what), the raw `sequence` input, `mode = structure`, and `rmsd_cluster_threshold_nm` —
    the parameter behind the report's most quotable number, checked by re-deriving the
    cluster count from the published matrix under node 05's own greedy rule, tie-break
    included. `pdb_id` needs the network and
    was measured by hand: 1UBQ resolves to `RCSB:1UBQ` at 76 residues and 76 tokens.
    `msa_depth` and `use_env` remain unexercised and `tests/README.md` says so.
  - The image also installs `gcc` and `libc6-dev`, which are a **runtime** requirement: triton
    compiles its kernel launchers on first use and shells out to a C compiler, and
    `python:3.12-slim` carries neither. 1UBQ (76 tokens), 5PTI (65) and 2ZTA (72) never reached
    that path; 1CLL (155) failed inside `EmuSession.sample()` with "Failed to find C compiler",
    after the model had loaded, which reads as a size limit or a bad input rather than a missing
    package.
  - Measured on an RTX 3060 Ti (8 GB, sm_86, driver 580.178.04, 7.66 GiB usable), 8 samples per
    system in one batch: 1UBQ in 31-34 s with 8/8 frames physical, Rg 1.1597 ± 0.0056 nm against an
    experimental 1.17 nm and max pairwise C-α RMSD 0.2204 nm; 5PTI Rg 1.1214 nm; 2ZTA Rg
    1.5244 nm over 4 clusters (a parallel coiled coil, so 1.41× the globular scaling is the fold
    rather than a failure); 1BNA, which has no protein chain, through all six nodes on the
    all-atom fallback; and 1CLL Rg 1.5677 nm with max pairwise RMSD 1.3682 nm over 8 clusters on
    a 148-C-α selection that excludes its four calcium ions — calmodulin's lobes pivot about a
    flexible central helix, so a broad multi-state ensemble is the literature answer, and the
    contrast with ubiquitin's single 0.22 nm cluster is the nearest thing here to a scientific
    control. 1AKE (542 tokens) and 1A3N (746) run out of memory, with node 03's own OOM message
    — and re-run at batch 1 they fail on the same allocation as at batch 8, 1.06 and 1.46 GiB,
    so on this card the peak is set by the token count and lowering the batch moves nothing.
    Upstream's batch estimate, which node 03 prints, had said 33 and 19 would fit; it is now
    labelled an upper bound rather than a ceiling, and the node's OOM advice says to try a
    lower batch but not to expect much and names the token count instead. The README states
    the ceiling as a size range — 8 GB holds somewhere above 155 and below 542 tokens — because
    that is the variable that binds. Node 02's paired-alignment path is confirmed against the
    live server: 1A3N recorded `paired: true` for its two unique sequences, with unpaired depths
    of 4522 and 5023 rows per chain and a paired alignment of 8794 rows identical in depth across
    all four chains, which is what a positionally paired alignment has to be, and node 03's log
    shows it attached to all four chains before the allocation failed — so no heteromer ensemble
    exists on this hardware, which `tests/README.md` records as the one open gap.
  - Time-lagged propagation run for real for the first time, on 1UBQ at the default 1 ns lag:
    8 endpoints from 8 start points, all 8 physical, mean Rg 1.1628 nm against 1.1597 nm before
    propagation and spread 0.1943 nm against 0.2204 nm. A rigid fold moving slightly and staying
    folded over a nanosecond is the expected answer, so this is strong evidence about the
    plumbing and weak evidence about the dynamics; node 04's **Scientific notes** say so.
  - Sampling frequency is **not** a calibrated Boltzmann probability and sampled frames are
    independent draws, not a trajectory; the README and `report.html` both lead with this.
  - Design doc, decisions and open build-time questions in
    `workflows/workflow-038/bioemu2_pipeline.md`.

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
## [2026-11-11]

### Added

- workflow-037: RFD4-Proteina De Novo Design (6 nodes: 01-acquire-target, 02-build-spec,
  03-generate, 04-analyze, 05-report, 06-export-fasta). Built and run end to end on a GPU node
  against PDB 5O45.
  - Generative protein design on RFD4-Proteina (RosettaCommons + NVIDIA GenAIR, BSD-3), which
    supersedes RFdiffusion 1/2/3. Multi-task via a `task` param: binder, motif_scaffold,
    monomer, binder_redesign.
  - Generation only (`~metrics`): no refolding oracle, so one GPU node and a small image.
    Self-consistency scoring is deferred to a follow-up workflow chaining into workflow-026.
  - `02-build-spec` validates the condition spec to an annotated CIF on CPU before any GPU
    time is spent, turning the most common RFD4 failure mode (`sel()`/`contig` errors) from a
    20-minute GPU failure into a 10-second CPU one.
  - `01-acquire-target` emits both `label_seq_id` and `auth_seq_id` per chain, because RFD4
    contigs use mmCIF `label_seq_id` while RCSB files are author-numbered.
  - Shared image `rfd4-proteina:2026_11_25` (`python:3.12-slim`, CUDA 12 profile via
    `[all-cuda12]` + `--torch-backend cu126`, HF checkpoint pinned to
    `a06e2509c7033b010fc43614e9fd840303588502`). Registered in `apps/applications.json`.
  - Designs are **not** SecureDNA-screened: the RFD4 CLI/Python path does no screening. No
    screening node by design; the README and report carry the notice.
  - No local input files: `input_files/` ships empty and `pdb_id` defaults to `5o45`, so the
    workflow runs out of the box. A sample shipped in `input_files/` would be copied into the
    first node's `inputs/` on every run, which makes `pdb_id` unreachable; the cropped 5O45 used
    by the manual correctness gate lives in `tests/data/` instead.
  - Design doc and open build-time questions in `workflows/workflow-037/rfd4_pipeline.md`.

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
