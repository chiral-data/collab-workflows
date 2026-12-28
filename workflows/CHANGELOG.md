# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [2026-12-28]

### Added

- workflow-041: **a second annotation mode that needs no germline database.**
  `annotation_mode = cdr3` cuts the CDR3 out of each read by its flanking motifs — the conserved
  second cysteine of FR3 at the 5' end, the J-region FR4 motif (`W-G-x-G` heavy, `F-G-x-G`
  light) at the 3' — over six frames, and consults no germline at all.
  - **Why.** The three public antibody display campaigns surveyed for this workflow were all
    rejected by `vdj` mode, and for reasons that recur rather than reasons peculiar to those
    studies: two were species abstar bundles no database for (chicken, camelid) and one
    sequenced a 76 nt CDR H3 amplicon with no FR1-FR3 to assign a V gene from. A pipeline that
    cannot run on most of the data its field produces is narrower than its statistics deserve.
  - **The honesty boundary.** A CDR3 bounded at its 5' end by the conserved cysteine is an IMGT
    CDR3. One whose read simply began inside the CDR3 is bounded by the amplification primer and
    is comparable within its own campaign and nowhere else. The two are counted and labelled
    separately and `cdr3_anchor` (`cys_trp` / `frame_start` / `mixed`) rides on every
    annotation, clonotype and ranked row. Two equally well anchored segments is ambiguity and is
    refused, not resolved by picking one.
  - **What the mode costs, stated rather than papered over.** No V or J gene, no productivity
    call, no variable domain — every germline-derived column is written empty, not plausible.
    Node 07 therefore exports **no panel rows**: a CDR3 segment has no framework and nobody can
    express one. `panel.csv` carries its header and `panel_withheld_reason` explains it, in the
    summary and in the report. The deliverable in that mode is a shortlist of CDR3s to find in
    the library, not constructs to order.
  - Node 01 settles the three consequences once and writes them down rather than letting each
    node rediscover them: the clonotype definition narrows to `cdr3_aa` (nothing to group V and
    J on), `pairing_recoverable` becomes `no`, `germline_consulted` becomes false. Node 05 fails
    if `campaign.json` ever disagrees with it.
  - Node 02's length floor is now mode-dependent. The 150 nt `vdj` floor would discard every
    read of a 76 nt amplicon and fastp would still exit 0, so the run would reach node 04 with
    empty FASTQs and no explanation; `cdr3_min_read_length` replaces it, and `qc.json` records
    which floor was applied and why.

### Changed

- workflow-041: `memory_gb` raised from 8 to 16 in `apps/applications.json`. Dereplication holds
  every unique sequence in memory at a measured 0.66-0.72 KB per unique, so 8 GB was already
  below what a 20 M-unique campaign needs; 16 GB covers roughly 20-25 M. The figure is an
  extrapolation from the per-unique cost, not an observed peak — the largest run measured is
  1.6 M reads producing 929,482 uniques — and the long_description and both READMEs now say so,
  including that a deep 40 M-read campaign can still exceed it.

### Fixed

- workflow-041: `chain_for_locus` returned `light` for **anything** that was not IGH, so an
  empty or unrecognised locus became a light-chain claim on every ranked row. It now returns
  `unknown`, which is what a CDR3 cut out by its FR4 motif actually tells you when the campaign
  declared more than one locus.
- workflow-041: the report's shortlist column was headed `Round-0 freq` while the value it
  showed is `baseline_freq`, which node 06 falls back to the first selected round for when a
  campaign has no naive library — the exact case the column was renamed for. Now `Baseline
  freq`, with `enrichment_basis` saying which round it came from.

### Verified

- workflow-041: **the first real campaign this pipeline has analysed end to end.** The E1 arm of
  SRP158510 — eight runs, three rounds, a `_mock` control arm, replicates at R2 and R3,
  reconstructed from the SRA `experiment_title` field — run through all eight nodes in `cdr3`
  mode, subsampled to 200,000 reads per sample (1.6 M total against 31 M at full depth), in 2 min
  27 s.
  - 929,482 uniques after dereplication; 488,214 CDR3s extracted (52.5%), 404,813
    cysteine-anchored; 378,526 clonotypes; 13,333 above the count floor; **546 significant
    against the mock arm** at FDR 0.05.
  - The biology came out right, which is the part a synthetic fixture cannot check: evenness
    falls 0.967 -> 0.922 -> 0.455 across the target arm while the mock stays at 0.989 -> 0.979
    -> 0.971, and the top clone goes from 1.3% to 20.6% of the target arm against 2.1% of the
    mock. That is the signature of a selection that bit.
  - Independent corroboration of the anchoring, from outside the code: every one of the top ten
    ranked CDR3s begins `AR`, the canonical CDR H3 start immediately after IGHV's `...YYC-AR`.
    Nothing in `cdr3` mode knows that — there is no germline, no V gene and no framework in
    play — so the cysteine anchor finding the right boundary is what puts those residues first.
  - What it does not establish: the study's own hit list is not available to us, so this is not
    a recall measurement; `vdj` mode has still never seen real data; and 47.5% of uniques
    carried no FR4 motif and are unexplained.
- workflow-041: 162 logic checks, 29 mutations caught (0 escaped), 80 end-to-end checks — all
  passing inside the image under `--network none`. The new end-to-end scenario D runs a whole
  campaign cut to the real SRP158510 amplicon geometry and pins that `cdr3` mode claims nothing
  it did not measure.

## [2026-12-24]

### Added

- workflow-041: Display Campaign Repertoire Analysis — **built and run end to end inside the
  image, with the network off** (8 nodes: 01-ingest-campaign,
  02-qc-reads, 03-dereplicate, 04-annotate, 05-clonotype, 06-enrichment, 07-rank-and-export,
  08-report). Produces the panel workflow-039 triages: 039's input is a `clone_id,vh,vl` CSV
  the user brings from somewhere, and this is the somewhere.
  - Enrichment is treated as a ranking signal and never as evidence of binding. A control arm
    gives a one-sided Fisher exact target-versus-control contrast with BH correction; without
    one, enrichment is still computed and `specificity_evidence` (`control_arm` / `round0_only`
    / `none`) is written into the report, the metrics files and **every exported panel row**, so
    the absence survives the hand-off to 039.
  - The fixture campaign plants a clone that enriches in *both* arms. Its enrichment (18.3) is
    high enough that ranking on enrichment alone would promote it, and the control contrast
    demotes it (q = 1). The suite asserts that pair, because it is the whole argument for the
    control arm.
  - Germline licensing drove the design. abstar's IG V/D/J alleles are OGRDB (CC0, cleared for
    commercial use); its IG constant-region and TR alleles are IMGT GENE-DB and are not.
    Verified by counting `alleles.tsv` by source: all 396 IG V/D/J alleles are OGRDB-sourced.
    Node 01 refuses TR loci, node 04 drops every constant-region column, and node 04 fails if
    reads match constant alleles — three enforced boundaries, not one documented claim. pRESTO,
    Change-O and immvoke are AGPL-3.0 and unused; MiXCR is academic-only and excluded.
  - **No egress in any node.** abstar's wheels bundle the germline databases, so nothing
    reaches the network at run time — stronger than workflow-040, which needed one egress node.
  - Dereplication is its own node: annotation runs on uniques, and the count matrix becomes an
    artifact every later node reads instead of recomputing.
  - Replicate concordance requires at least a doubling, not any increase, and feeds the ranking
    at tier 3. Without UMIs a PCR-duplicate burst in one replicate is indistinguishable from
    enrichment on pooled counts, and this is the only defence available. The UMI gap is stated
    in the report rather than absorbed.
  - scFv and Fab export single-chain rows. Node 02 measures whether merged reads span the
    VH-linker-VL construct, but v1 does not use that to recover a partner chain and says so.
  - Image `display-repertoire:2026_12_24` (574 MB, `python:3.12-slim` + abstar 1.1.0 + the
    upstream fastp 1.4.0 static binary). The build asserts its own licensing position: a
    build-time check counts the bundled germline alleles by source and fails if any IG V/D/J
    allele is IMGT-sourced. It reports **396 IG V/D/J alleles, all OGRDB-sourced**. If a future
    abstar release moves one, the image stops building.
  - 130 logic checks, 23 mutations caught (0 escaped), 52 end-to-end checks — all passing
    **inside the image under `--network none`**, which tests the no-egress claim rather than
    asserting it. The pipeline produced identical numbers in the image (polars 2.2.0) and in the
    local development install. Five defects that shipped in drafts were caught by running it,
    and a review pass after the build found four more — chiefly that a final-round replicate
    with no assigned reads scored a smoothed frequency of 1.0 and so counted as enriched for
    every clonotype, which made `replicate_concordance` promote the PCR-duplicate bursts it
    exists to catch. All nine are listed in `workflows/workflow-041/tests/README.md`, each fix
    pinned by a test verified to fail against the pre-fix code. The exported panel column
    `round0_freq` was renamed `baseline_freq`, since node 06 falls back to the first selected
    round where a campaign has no naive library. Single-end campaigns now run end to end.
  - A slice of real panning data (SRR7726452, from SRP158510) was put through node 04 — the
    first real sequencer reads the pipeline has seen. abstar annotated 0 of 2000: the reads are
    76 nt covering CDR H3 and FR4 only, with no FR1-FR3 for a V-gene call, and node 04 correctly
    refused them naming that cause. The probe nonetheless found a tenth defect: `summarise`
    counted the rows abstar *returned* as annotated, so a partial failure (100 real annotations
    in 1000 reads) was reported as `annotated: 1000, annotation_failed: 0`. Fixed and pinned.
    No public dataset yet fits: abstar bundles only human, BALB/c, C57BL/6 and macaque
    germlines, which rules out the chicken and camelid campaigns, and the one dataset with a
    real control arm amplifies CDR H3 alone. See `workflows/workflow-041/tests/README.md`.
  - Registered in `apps/applications.json` as
    `ghcr.io/chiral-data/display-repertoire:2026_12_24` (CPU, 8 GB, no CUDA). The image is
    published by `build-changed-shared-workflow-images.yml` on merge to `main`, which reads the
    tag from the nodes' `job.toml`; the detect predicate and tag resolution were simulated
    against this tree and match the registered reference for all eight nodes.
  - Design doc and decisions in `workflows/workflow-041/display_repertoire_pipeline.md`; suite
    and known gaps in `workflows/workflow-041/tests/README.md`.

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
