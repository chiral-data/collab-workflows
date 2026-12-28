# workflow-041 tests

Three suites, in increasing cost. All three pass **inside the built image, with the network
off**, as of **2026-12-28**.

| Suite | Needs | Result |
|---|---|---|
| `test_logic.py` | stdlib + scipy | **162 checks, 0 failed** |
| `test_mutations.py` | stdlib + scipy + polars | **29 mutations caught, 0 escaped** |
| `test_end_to_end.py` | abstar 1.1.0, fastp 1.4.0 | **80 checks, 0 failed** |

```bash
python3 tests/test_logic.py        # the reasoning, no external tools
python3 tests/test_mutations.py    # break each guard, require the suite to notice
python3 tests/test_end_to_end.py   # the whole pipeline against the real tools
```

## What has actually been run

**Every node has been executed end to end inside the built image**, on synthetic campaigns and
on the committed example in `input_files/`. The numbers in this file were produced by running
it, not by reading the code.

### The image (built 2026-12-27)

`display-repertoire:2026_12_24`, 574 MB, built on the x86_64 test server under rootless Docker
27.5.1. All three of the Dockerfile's build-time assertions executed and passed:

```
germline ok: 396 IG V/D/J alleles, all OGRDB-sourced
abstar ok: 3 sequences annotated
fastp 1.4.0
```

The germline assertion is the one that matters: the licensing position of this image is now
checked **by the build**, not by a claim in a document. If a future abstar release moves an IG
V/D/J allele to an IMGT source, the image stops building.

Resolved versions in the image: abstar 1.1.0, **polars 2.2.0**, scipy 1.18.1, fastp 1.4.0. The
local development install had different polars and scipy builds, and the pipeline produced
**identical** numbers on the committed example under both — same clonotype ids, same enrichment
values, same five shortlisted of 64.

### Run under `--network none`

The whole pipeline, plus all three suites, run with the container's network disabled. That is
the egress claim tested rather than asserted: abstar's wheels carry the germline databases and
nothing in the workflow reaches out at run time. Same approach workflow-040 used for its Tier 2
GPU runs.

### Entrypoints

`run.sh` calls `python script.py`, so it requires the node directory as its working directory,
with `inputs/` and `outputs/` inside it — the same contract as workflow-039. Nodes 01 and 02
were driven through `run.sh` that way inside the image and both completed. The rest of the
nodes were driven by `run_pipeline.py`, which invokes `script.py` directly with a separate
working directory; the two models are equivalent because every script addresses only `./inputs`
and `./outputs`.

### Still not done

The image is **registered** in `apps/applications.json` as
`ghcr.io/chiral-data/display-repertoire:2026_12_24`, and it is published by CI, not by hand.
`.github/workflows/build-changed-shared-workflow-images.yml` fires on push to `main`, detects
any node that has a `.chiral/job.toml`, has no Dockerfile of its own, and sits under a workflow
that does — which is every node here — then reads `image` out of `job.toml`, prefixes
`ghcr.io/chiral-data` and pushes. That predicate and the tag resolution were simulated against
this tree: all eight nodes are detected, and the tag resolves to exactly the reference
registered in `applications.json`.

So the local build verifies the Dockerfile; the published image comes from CI building the same
Dockerfile from `main`, which is the provenance that matters. A manual `docker push` would
bypass it, and is not how anything else in this repo is published.

## run_pipeline.py — the harness

Runs the eight nodes in order, staging **only** the files each node's `job.toml` declares as
`inputs`. That restriction is the point: a node that reads something it did not declare fails
here rather than working locally and breaking under the real orchestrator.

It earned its keep immediately. The first run failed at node 02 because node 01 had written
absolute paths into `campaign.json` that pointed into its own working directory, and node 02
ran somewhere else. The fix was a design correction, not a patch: `campaign.json` now carries
the manifest's own file **names** as the durable identity of a read file, and each node
resolves them against its own staged reads root and logs which root it used. Node 01 still
decides *which file is which sample* — that fact travels forward and is never re-derived. Only
the mount point is resolved again, because a path is not a scientific fact.

## Scenarios the end-to-end suite runs

**A — a full campaign.** Rounds 0–3, target and control arms, two replicates. Asserts the four
planted clones land where `input_files/truth.json` says they must.

**B — no control arm.** The same campaign with the control dropped. Asserts that
`specificity_evidence = round0_only` reaches *every* artifact, including every exported panel
row, and that enrichment is still computed rather than withheld. The failure this guards
against is the quiet one: a panel that looks identical to a controlled campaign's.

**C — the constant-region guard.** Needs polars, so it lives in this suite rather than
`test_logic.py`. Asserts the licensing guard cannot silently no-op, and that a partial
annotation failure is counted honestly.

**D — `cdr3` mode on a short CDR3 amplicon.** The fixture is cut to the real SRP158510
geometry: conserved cysteine, CDR3, FR4 motif, single-end, nothing else — the shape `vdj` mode
annotated 0 of 2000 real reads from. What the 27 checks pin is not that the mode runs but that
it claims nothing it did not measure: no V or J gene populated anywhere, no panel row for a
construct nobody can express, the 5' anchoring on every annotation, clonotype and ranked row,
`chain` reported as `unknown` rather than guessed where the locus is not known, and the planted
clones still recovered by motif extraction alone.

## Defects this suite found while it was being written

These are recorded because each one shipped in a draft and was caught by running the thing,
which is the argument for having run it.

1. **Node 04 reported all 1198 good annotations as failures.** The draft filtered on
   `annotation_status != "success"`; abstar 1.1.0 writes `"annotated"`. Fixed, and
   `split_failures` now refuses to believe that *every* row failed while rows still carry a
   CDR3 — on an abstar upgrade that changes the vocabulary it fails loudly instead of silently
   discarding good data. Guarded by `04 the annotation success status reverts to the wrong value`.

2. **Node 04 could not write its output at all.** `v_call_ties` and `j_call_ties` are
   `List(String)` and CSV cannot hold nested data. They are now flattened to semicolon-joined
   strings — flattened rather than dropped, because a synthetic library's scaffolds often sit
   equidistant from several alleles and the ties are real information.

3. **Replicate concordance counted any increase as enrichment.** A clone going from one read to
   two scored as "enriched", so a clone that moved only in noise could reach full concordance —
   hiding the single-replicate duplicate burst the measure exists to catch. It passed the live
   run by luck, and `test_logic.py` caught it. Concordance now requires at least a doubling of
   the smoothed frequency (`CONCORDANCE_MIN_FOLD`). Guarded by `06 replicate concordance counts
   any increase as enrichment`.

4. **Reproducibility was reported but did not affect rank.** The design doc promised a
   single-replicate clone would be "flagged, not ranked as if reproducible", but concordance
   only entered the sort at tier 5. The end-to-end run exposed it: `DUPBURST` was significant on
   pooled counts and sat at rank 2. Reproducibility is now tier 3, directly after control-arm
   significance. Guarded by `07 a single-replicate burst is treated as reproducible`.

5. **Three mutation tests were themselves inverted.** `_tr_is_refused`, `_round0_must_be_naive`
   and `_single_round_refused` returned `True` when the guard was *gone*, so all three mutations
   "escaped" on the first run. The mutation suite found bugs in the mutation suite, which is
   roughly the point of it.

## Mutation testing

workflow-037 shipped four checks that passed for the wrong reason, and workflow-040 answered
that by breaking every passing check deliberately. `test_mutations.py` does that here: 22
mutations, each disabling one piece of reasoning, each required to make its invariant fail.

The ones worth naming, because they guard a claim this workflow makes about itself rather than
an implementation detail:

| Mutation | What it would break |
|---|---|
| specificity_evidence claims a control arm that does not exist | the central honesty claim |
| the TR-locus refusal is removed | the germline licensing boundary |
| constant-region columns are carried into the output | the same boundary, at the other end |
| the panel stops carrying specificity_evidence | the hand-off to workflow-039 |
| the panel fabricates a light chain | "it does not invent a partner" |
| the specificity contrast becomes two-sided | depletion would read as enrichment |
| multiple-testing correction is removed | every campaign would have "significant" hits |
| enrichment against a stand-in round is labelled as against round 0 | an assumed baseline looking resolved |
| the missing-control banner is downgraded | the report's warning becoming decorative |

## The review pass (2026-12-27)

A read-through of all 4,444 lines after the image was built turned up four defects that the
suites had not been asked to catch. Three were confirmed by running the code, not by reading it.
Each fix has a test that **fails against the pre-fix code** — verified by reverting the fix in a
scratch copy and watching the new checks go red.

| Defect | Caught by | Now pinned by |
|---|---|---|
| A final-round replicate with no assigned reads scored smoothed frequency `(0+1)/(0+1) = 1.0` and so counted as *enriched for every clonotype*, inflating concordance and flipping a one-replicate burst to `reproducible` | running `replicate_concordance` directly | 3 checks in `test_logic.py` |
| `count_constant_matches` decided *whether* constant columns exist from `CONSTANT_COLUMNS` but detected matches only via `c_call`/`c_gene`, so an abstar column rename would silently turn the germline licensing guard into a no-op reporting a clean zero | running it in the image against a renamed frame | scenario C in `test_end_to_end.py`, plus a mutation emptying `CONSTANT_COLUMNS` |
| The exported panel column `round0_freq` was filled from `baseline_freq`, which is the first *selected* round when a campaign has no naive library — mislabelling a round-2 frequency as round 0, and carrying that into workflow-039 | reading node 06 and node 07 together | renamed to `baseline_freq`; `enrichment_basis` sits beside it |
| The single-round refusal message offered "a target and control arm at the same round" as an acceptable design, which the guard refuses unconditionally | reading the guard against its own message | message now states the real requirement; the design is open item 2 |

The first defect is the one worth dwelling on: the measure that exists to catch PCR-duplicate
bursts was, in the presence of a dead replicate, *promoting* them.

## The real-data probe (2026-12-27)

A slice of a real panning run was pulled from the SRA and put through node 04. Nothing in the
pipeline had ever seen a read from a sequencer before this.

**The data.** `SRR7726452`, the R1 target sample of [SRP158510](https://academic.oup.com/bioinformatics/article/36/7/2126/5645171),
fetched over NCBI's `sra-reads-be` endpoint (ENA's `vol1/fastq` paths return 403). That study is
structurally the closest public match to this pipeline that exists: rounds R1/R2/R3 in a target
arm, the same three rounds in a `_mock` arm, and A/B replicates — a real control arm and real
replicates, which are two of the three evidence axes node 06 computes.

**The result: abstar annotated 0 of 2000 reads.** Every row came back `unassigned`, with no
`v_call`, no `j_call` and no `cdr3_aa`. The reads are 76 nt and end in `GACTACTGGGGTCAAGGC` —
the FR4 `WGQG` motif — so they cover CDR H3 and FR4 and stop. There is no FR1-FR3 for a V-gene
assignment. The study amplified the CDR H3 region alone; this pipeline needs the V region.

> This probe is what led to `cdr3` mode. The same dataset now runs end to end — see "CDR3-only
> mode, and the first real campaign" below.

**Node 04 behaved correctly**, which was worth confirming rather than assuming: it exits 1 with
`no sequence produced a CDR3. ... Check that the reads are full variable domains and that loci
match the library` — the right node, and a message naming the actual cause. It does not reach
node 05.

**But the probe found a real defect anyway.** `summarise` counted `frame.height` as `annotated`.
abstar returns a row per input sequence whether or not it annotated it, so a *partial* failure
was reported as a total success: 100 real annotations out of 1000 reads summarised as
`annotated: 1000, annotation_failed: 0`, with the 900 failures tallied under a null locus. Only
the separate no-CDR3 guard caught the *complete* failure, and a marginal amplicon fails
partially, not completely. Fixed; three checks in scenario C pin it, verified to fail against the
pre-fix code.

### Why no public dataset fitted `vdj` mode

**This section is what `cdr3` mode was built in answer to.** All three blockers below are
blockers for `vdj` mode; the second one no longer stops the pipeline, because SRP158510 now runs
end to end in `cdr3` mode. The other two would also run in that mode, and neither has been
tried.

abstar bundles germlines for `human`, `balbc`, `c57bl6`, `human+c57bl6` and `macaque` — and
nothing else. Most public display data is none of those.

| Dataset | Structure | Why it does not work |
|---|---|---|
| [PRJNA1507317](https://pmc.ncbi.nlm.nih.gov/articles/PMC13702184) | R0-R4, five rounds, paired 2x200 nt, ssDNA/dsDNA duplicate of each round | *Gallus gallus* — no chicken germline database |
| [SRP158510](https://academic.oup.com/bioinformatics/article/36/7/2126/5645171) | R1/R2/R3 target, R1/R2/R3 `_mock` control, A/B replicates | 76 nt reads covering CDR H3 and FR4 only — **runs in `cdr3` mode** |
| [PRJEB90877](https://pmc.ncbi.nlm.nih.gov/articles/PMC12885427) | Nanobody panning rounds 1 and 2, paired | Camelid VHH — no camelid germline database; no R0, no control |

What Tier 2 **for `vdj` mode** needs is a human, mouse or macaque library amplified across the
**full** V region — 2x250 or 2x300 paired reads that merge to span FR1-FR4 — with an input/R0
sample and ideally a mock arm. The structure of SRP158510 with the amplicon of PRJNA1507317
would be ideal. That combination was not found in public data, which is the finding that
motivated `cdr3` mode rather than a longer search.

## CDR3-only mode, and the first real campaign (2026-12-28)

The dataset survey below rejected all three public campaigns for two reasons: abstar has no
germline database for the species, or the reads carry no FR1-FR3 to assign a V gene from.
Neither reason is incidental — between them they describe most public display data — so node 04
gained a second mode that needs neither. `annotation_mode = cdr3` cuts the CDR3 out by its
flanking FR3 cysteine and FR4 motif and consults no germline at all.

**It was then run on a real campaign, end to end.** This is the first time any part of this
pipeline past node 04 has seen a read from a sequencer.

**The campaign.** The E1 arm of [SRP158510](https://academic.oup.com/bioinformatics/article/36/7/2126/5645171),
eight runs, reconstructed from the SRA `experiment_title` field, which is where that study's
design actually lives (`sample_title` is `Viral sample from Inovirus` for all twenty runs):

| Sample | Accession | Round | Arm | Replicate |
|---|---|---|---|---|
| E1_R1 | SRR7726452 | 1 | target | 1 |
| E1_R2 | SRR7726449 | 2 | target | 1 |
| E1_R2_rep | SRR7726447 | 2 | target | 2 |
| E1_R3 | SRR7726461 | 3 | target | 1 |
| E1_R3_rep | SRR7726448 | 3 | target | 2 |
| E1_R1_mock | SRR7726464 | 1 | control | 1 |
| E1_R2_mock | SRR7726463 | 2 | control | 1 |
| E1_R3_mock | SRR7726465 | 3 | control | 1 |

Each run was truncated to its **first 200,000 reads** — 1.6 M reads in total, against 31 M at
full depth. That is a subsample and not a random one, so it is a structural check, not a
reproduction of the study's numbers. Scale remains gap 5.

**What the pipeline did.** 929,482 unique sequences after dereplication; **488,214 CDR3s
extracted (52.5%)**, of which 404,813 were cysteine-anchored and 83,401 bounded by the read
start. The 441,268 failures were 439,836 with no FR4 motif, 1,030 refused as ambiguous between
two cysteine-anchored segments and 402 ambiguous between unanchored ones. 378,526 clonotypes;
13,333 above the count floor; **546 significant against the mock arm** at FDR 0.05. 2 min 27 s
wall clock for the whole eight-sample run.

**The biology came out right, which is the part that could not have been faked.** Diversity
collapses in the target arm and stays flat in the mock, which is the signature of a selection
that bit:

| Sample | Clonotypes | Evenness | Top clone |
|---|---|---|---|
| r1_target_1 | 67,018 | 0.967 | 1.3% |
| r2_target_1 | 48,196 | 0.922 | 1.2% |
| r3_target_1 | 18,577 | 0.746 | 9.2% |
| r3_target_2 | 11,335 | 0.455 | **20.6%** |
| r1_control_1 | 91,208 | 0.989 | 1.5% |
| r2_control_1 | 73,851 | 0.979 | 2.0% |
| r3_control_1 | 61,662 | 0.971 | 2.1% |

**And an independent check on the anchoring fell out of it.** Every one of the top ten ranked
CDR3s begins `AR` — `ARGKSLYGQE…`, `ARHKPQAKSY…`, `ARGKRWSRRY…` — which is the canonical start
of a CDR H3 immediately after IGHV's `…YYC-AR`. Nothing in `cdr3` mode knows that: there is no
germline, no V gene and no framework in play. The cysteine anchor finding the right boundary is
what puts those two residues at position 1, and it is corroboration from outside the code.

The top ten are all cysteine-anchored, all significant against the mock, and all reproducible
across both R3 replicates, with enrichment from 1,891x to 14,497x. 11 of the top 50 are
`frame_start` rather than `cys_trp`, so the anchor distinction is not academic — it is visible
on the rows a user would act on. `panel.csv` came out with its header and no rows, and
`panel_withheld_reason` explains it, as designed.

**What this does not establish.** The study's own answers are not known to us, so this is not a
recall measurement against a published hit list — the pipeline reproducing a panning signature
is evidence it is wired correctly, not evidence its ranking is right. `vdj` mode still has never
analysed a real campaign. And the 47.5% of uniques with no FR4 motif are unexplained: they may
be off-target amplification, primer dimer, or reads whose motif was mutated, and nothing here
distinguishes those.

## Known gaps

1. **Partly closed: a real campaign has been analysed end to end in `cdr3` mode only.** The E1
   arm of SRP158510 ran all eight nodes and reproduced a panning signature (see "CDR3-only mode,
   and the first real campaign" above). What remains open: **`vdj` mode has still never seen a
   real campaign** — every number for it came from synthetic reads whose answer was planted — and
   even in `cdr3` mode this was a structural check against a study whose own hit list we do not
   have, not a recall measurement. Tier 2 proper, re-analysing a published dataset with a known
   outcome, is still not done.
2. **No IgBLAST cross-check.** The abstar backend is justified by reasoning and by the planted
   fixtures, not by agreement with the field-standard annotator on real data.
3. **scFv and Fab paths are untested.** Both are implemented and both export single-chain rows,
   but every fixture is VHH. Node 02's linker-span measurement has been unit-tested and never
   run on scFv reads. A fixture would need VH-linker-VL constructs, and what abstar should
   return for a read spanning two V genes is a question to settle before asserting an answer —
   so this stays open rather than being closed with a guessed expectation. `cdr3` mode's
   light-chain `F-G-x-G` motif is unit-tested on a hand-built read and has never been run on
   light-chain data either.
4. ~~Single-end campaigns are untested.~~ **Closed.** `make_campaign.py --single-end` writes R1
   only with an empty `r2` column, and the whole pipeline has been run on it in the image: node
   02 reports `paired: False` and `merge_rate: None`, and the planted answers come out in the
   same order as paired-end — TARGET rank 1 (significant, reproducible), DUPBURST rank 2
   (significant, not reproducible), STICKY rank 3 (enriched 18.3x, correctly not significant).
5. **Scale is still untested at campaign depth.** The largest run is now **1.6 M real reads**
   (SRP158510 E1, subsampled), which completed in 2 min 27 s and produced 929,482 uniques.
   Dereplication holds every unique sequence in memory at a measured 0.66-0.72 KB per unique —
   ~3.3 GB at 5 M uniques and ~13 GB at 20 M. `apps/applications.json` now declares **16 GB**,
   raised from 8 on that measurement, which covers roughly 20-25 M uniques. Full-depth E1 is
   31 M reads and has not been run, and no run above 1.6 M reads has been measured, so the
   declaration is an extrapolation from the per-unique cost rather than an observed peak.
6. **The published image does not exist yet.** It is registered and CI is wired to build it, but
   nothing is at `ghcr.io/chiral-data/display-repertoire:2026_12_24` until this branch merges to
   `main`, or someone dispatches the build workflow for `workflow-041`. The image verified here
   was built locally from the same Dockerfile.
7. **Only nodes 01 and 02 were driven through `run.sh`.** The other six were driven through
   `script.py` by the harness.
