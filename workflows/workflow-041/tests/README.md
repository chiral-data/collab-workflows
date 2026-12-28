# workflow-041 tests

Three suites, in increasing cost. All three pass **inside the built image, with the network
off**, as of **2026-12-27**.

| Suite | Needs | Result |
|---|---|---|
| `test_logic.py` | stdlib + scipy | **130 checks, 0 failed** |
| `test_mutations.py` | stdlib + scipy + polars | **23 mutations caught, 0 escaped** |
| `test_end_to_end.py` | abstar 1.1.0, fastp 1.4.0 | **52 checks, 0 failed** |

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

### Why no public dataset fits yet

abstar bundles germlines for `human`, `balbc`, `c57bl6`, `human+c57bl6` and `macaque` — and
nothing else. Most public display data is none of those.

| Dataset | Structure | Why it does not work |
|---|---|---|
| [PRJNA1507317](https://pmc.ncbi.nlm.nih.gov/articles/PMC13702184) | R0-R4, five rounds, paired 2x200 nt, ssDNA/dsDNA duplicate of each round | *Gallus gallus* — no chicken germline database |
| [SRP158510](https://academic.oup.com/bioinformatics/article/36/7/2126/5645171) | R1/R2/R3 target, R1/R2/R3 `_mock` control, A/B replicates | 76 nt reads covering CDR H3 and FR4 only |
| [PRJEB90877](https://pmc.ncbi.nlm.nih.gov/articles/PMC12885427) | Nanobody panning rounds 1 and 2, paired | Camelid VHH — no camelid germline database; no R0, no control |

What Tier 2 needs is a human, mouse or macaque library amplified across the **full** V region —
2x250 or 2x300 paired reads that merge to span FR1-FR4 — with an input/R0 sample and ideally a
mock arm. The structure of SRP158510 with the amplicon of PRJNA1507317 would be ideal. That
combination was not found in public data.

## Known gaps

1. **No real campaign has been analysed end to end.** Every number in the suites came from
   synthetic reads whose answer was planted. Real reads have now been put through node 04 (see
   "The real-data probe" above), which refused them for a good reason, but no real campaign has
   reached node 08. Tier 2 of the verification plan — re-analysing a published display dataset with
   a known outcome — is not done, and no dataset has been chosen.
2. **No IgBLAST cross-check.** The abstar backend is justified by reasoning and by the planted
   fixtures, not by agreement with the field-standard annotator on real data.
3. **scFv and Fab paths are untested.** Both are implemented and both export single-chain rows,
   but every fixture is VHH. Node 02's linker-span measurement has been unit-tested and never
   run on scFv reads. A fixture would need VH-linker-VL constructs, and what abstar should
   return for a read spanning two V genes is a question to settle before asserting an answer —
   so this stays open rather than being closed with a guessed expectation.
4. ~~Single-end campaigns are untested.~~ **Closed.** `make_campaign.py --single-end` writes R1
   only with an empty `r2` column, and the whole pipeline has been run on it in the image: node
   02 reports `paired: False` and `merge_rate: None`, and the planted answers come out in the
   same order as paired-end — TARGET rank 1 (significant, reproducible), DUPBURST rank 2
   (significant, not reproducible), STICKY rank 3 (enriched 18.3x, correctly not significant).
5. **Scale is untested.** The largest run was ~32,000 read pairs. Dereplication holds every
   unique sequence in memory, which is the design's accepted cost, but the memory profile of a
   40 M-read campaign has not been measured.
6. **The published image does not exist yet.** It is registered and CI is wired to build it, but
   nothing is at `ghcr.io/chiral-data/display-repertoire:2026_12_24` until this branch merges to
   `main`, or someone dispatches the build workflow for `workflow-041`. The image verified here
   was built locally from the same Dockerfile.
7. **Only nodes 01 and 02 were driven through `run.sh`.** The other six were driven through
   `script.py` by the harness.
