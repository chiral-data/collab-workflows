# workflow-041 — Display Campaign Repertoire Analysis (design doc)

Status: **built and run end to end inside the image, with the network off.** The image
(`display-repertoire:2026_12_24`, 574 MB) builds clean, and its germline-provenance assertion
confirms inside the image what this document claims about licensing: 396 IG V/D/J alleles, all
OGRDB-sourced. All eight nodes and all three suites run under `--network none` (162 logic
checks, 29 mutations caught, 80 end-to-end checks, 0 failures, 2026-12-28), on the committed
example, a single-end campaign, a campaign with no control arm and a CDR3-amplicon campaign.
The image is registered in `apps/applications.json` and CI publishes it on merge. **A real
campaign has now been analysed end to end — the E1 arm of SRP158510, eight samples, in `cdr3`
mode — and reproduced a panning signature**; `vdj` mode has still never seen real data. The upstream facts in
[Upstream facts](#upstream-facts-this-design-is-built-on) were read from PyPI, the GitHub API,
the projects' own licensing pages and the shipped germline database on **2026-12-24**; items
still marked *unverified* were not, and are listed again in [Open items](#open-items).

See [tests/README.md](tests/README.md) for what was run, and for the five defects that shipped
in drafts of this design and were caught by running it.

## Purpose, in plain terms

A discovery team panned an antibody library against a target. They have FASTQ files from each
round of selection and no idea which of the millions of sequences in them matter.

This pipeline reads those FASTQ files and returns a short, ranked list of clones worth
expressing, with the evidence for each one's position. It answers **"which clones did the
selection actually enrich, and which of those enriched because of the target rather than because
of the plastic?"**

It is the pipeline that produces the panel that workflow-039 triages. Today 039's input is a CSV
the user brings from somewhere; this is the somewhere.

## Context

The repo has no antibody-genomics workflow at all. Workflow-020 does bulk RNA-seq differential
expression, a different question on different data. Workflow-039
(`workflow/antibody-triage`, unmerged) triages a panel that already exists. Workflows 013, 033,
037 and 040 design binders de novo, which is the alternative to selecting them from a library,
not a step in it.

Display-library readout by NGS is the most routine computational pipeline in antibody discovery,
and every group running it has written their own. It is also entirely CPU work: the GPU test box
is an 8 GB RTX 3060 Ti and nothing here needs it.

**Relationship to workflow-039:** this workflow's terminal output is 039's input format. It does
not read 039's files and can ship before it. If 039's panel schema changes, node 08 changes with
it.

## Scope decisions

| Decision | Choice | Consequence |
|---|---|---|
| Headline question | **Which clones to express** | Not repertoire immunology. Output is a ranked shortlist, not a diversity study. |
| Annotation backend | **`abstar` (MIT)**, not IgBLAST + Change-O | See [the annotation decision](#the-annotation-decision). Removes the AGPL question, bundles germlines, needs no network at run time, emits AIRR. |
| Germline reference | **OGRDB sets, as bundled by abstar** | CC0 and explicitly cleared for commercial use. IMGT is avoided for V/D/J — see [germline licensing](#germline-licensing-was-the-real-blocker). |
| Constant-region calling | **Off** | A VHH or scFv display construct has no C region to call, and abstar's C-region FASTAs are IMGT-derived. Turning it off is both correct and the thing that keeps IMGT out of the image. |
| Library format | **VHH / single-domain by default**; scFv supported only on a *measured* linker-spanning merge; separately amplified chains yield single-chain panels | See [the VH/VL pairing problem](#the-vhvl-pairing-problem). The decision most likely to be got wrong by a naive design. |
| Dereplication | **Its own node, before annotation** | Annotating every read of a 40 M-read campaign is waste. Collapse to unique sequences with counts, annotate the uniques. See [why dereplication is a node](#why-dereplication-is-its-own-node). |
| UMI consensus | **Out of scope for v1, declared in every artifact** | pRESTO is the tool for it and pRESTO is AGPL. Without UMIs, PCR duplicates inflate frequencies; this is stated as a limitation rather than silently absorbed. |
| Replicates | **In scope and actually used** | Replicate concordance is one of the few real specificity signals available. A clone enriched in one replicate only is flagged, not ranked as if reproducible. |
| Target specificity | **A control arm is required, or its absence is declared in every artifact** | See [enrichment is not binding](#enrichment-is-not-binding). The central scientific claim of the pipeline. |
| Clonotype definition | **Declared once in node 01, read by every node after it** | The CDR3 identity threshold and whether V/J must match are campaign parameters, not per-node defaults. The recurring defect class in this repo is a node re-deciding this. |
| Somatic hypermutation and lineage trees | **Out of scope** | Synthetic libraries do not somatically hypermutate during panning. Lineage reconstruction is a natural-repertoire tool and would be theatre here. |
| MiXCR | **Excluded** | Licence is not open; recorded so it is not re-proposed. |
| Compute | **CPU only** | No GPU node. A full campaign for the cost of a CPU job. |
| Egress | **None, in any node** | abstar's wheels bundle the germline databases. Nothing in this pipeline touches the network. Stronger than workflow-040, which needed one egress node. |
| Filtering | **Nothing is dropped silently** | Reads lost at QC, sequences lost at annotation, non-productive rearrangements and clonotypes below the count floor are each counted and reported. A clone absent from the shortlist can be traced to the step that removed it. |

## Enrichment is not binding

The failure mode of every naive version of this pipeline: a clone's frequency rises across
rounds, so it is called a binder. Frequency rises for reasons that have nothing to do with the
target — binding to the plastic, the blocking agent, the capture reagent or the streptavidin;
faster phage propagation; amplification bias; and founder effects in a bottlenecked population.
A 2025 *Amino Acids* paper makes this argument directly for peptide display and proposes a
control-arm workflow in response.

Enrichment is therefore a **ranking signal, never evidence of target binding**, and the pipeline:

1. Accepts a **control arm** — panning against no target, an irrelevant target, or the capture
   reagent alone — and reports a target-versus-control contrast per clonotype.
2. Where no control arm is supplied, computes enrichment anyway and **writes the absence into
   the report, the metrics file and every exported panel row**, so a downstream reader cannot
   mistake a ranked list built on round-over-round frequency alone for one with a specificity
   contrast behind it.
3. Reports the **round-0 frequency** of every shortlisted clonotype. A clone already abundant in
   the naive library is a different object from one that rose from nothing, and rank alone hides
   that.
4. Reports **per-replicate enrichment and a concordance measure** where replicates exist. Single-
   replicate enrichment is flagged as such.

None of these is a substitute for a binding assay, and the report says so.

### The statistics, decided

Open item 5 of the first draft. Enrichment on low counts is unstable and the obvious fixes each
have a tuning knob; the choice here is the one with no knobs:

- **Ranking signal:** frequency ratio between consecutive rounds, and round-N versus round-0,
  computed on frequencies with a `+1` pseudocount on both sides. Used for ordering only.
- **Specificity contrast:** Fisher's exact test on the 2×2 of (this clonotype, everything else)
  × (target arm, control arm) at the final round, with Benjamini–Hochberg FDR across clonotypes.
  Standard, assumption-light, and nothing to tune.
- **Count floor:** a clonotype below the floor in every round is reported in the counts table but
  never ranked, because a ratio built on single-digit counts is noise. The floor is a parameter
  with a stated default, and the number of clonotypes it excludes is reported.
- **Replicate concordance:** where replicates exist, the sign agreement of enrichment across
  them, reported per clonotype.

A beta-binomial or shrinkage estimator would be defensible and is deliberately not used in v1:
both introduce a fitted prior that would need its own validation, and the suite has no way to
check it yet.

## The VH/VL pairing problem

Workflow-039 wants `clone_id,vh,vl`. Short-read NGS of an scFv or Fab library usually **cannot
supply that pairing**: heavy and light chains are amplified and read separately, or the read pair
does not span the linker, and any VH–VL assignment made afterwards is a guess presented as data.
The honest options:

- **VHH / single-domain** — no pairing problem; one chain is the clone. The default, and what
  039 supports natively via its nanobody path.
- **scFv with merged reads spanning the linker** — pairing is real and recoverable. Node 02
  *measures* whether merging spanned the linker rather than assuming it, and node 03 refuses the
  scFv path if it did not.
- **Separately amplified chains** — pairing is **not available**. The pipeline emits single-chain
  panels and does not invent a partner.

The library format is declared in node 01 and travels in the manifest. No later node re-derives
it from read structure.

## Why dereplication is its own node

A display campaign is 10–50 M reads across rounds and arms. Annotating every read is wasteful,
and it also hides where the counts came from. Collapsing to unique nucleotide sequences with a
per-(round, arm, replicate) count vector *first* means:

- annotation runs on uniques, typically one to two orders of magnitude fewer records;
- the count matrix is an explicit artifact that later nodes read instead of recomputing, which is
  this repo's standing rule about upstream facts;
- read-level loss and sequence-level loss are reported separately, so "we lost 60% of reads at
  QC" and "we lost 60% of unique sequences at annotation" never get confused.

## Upstream facts this design is built on

Read from PyPI, the GitHub API and the projects' own licensing pages on **2026-12-24**, not
recalled.

| Tool | Version | Licence | Evidence | Role |
|---|---|---|---|---|
| `abstar` | 1.1.0 (2026-11-23) | **MIT** | `brineylab/abstar` (resolved; PyPI gives no repo URL), LICENSE reads MIT, 45 stars, pushed 2026-11-23 | **Chosen** for annotation |
| `fastp` | — | MIT | `OpenGene/fastp`, pushed 2026-12-23 | **Chosen** for trim/filter/merge |
| `vsearch` | — | NOASSERTION (dual GPL-3/BSD-2 upstream) | `torognes/vsearch`, pushed 2026-12-23 | Candidate for clustering; see open item 2 |
| `airr` | 2.0.0 (2026-06-08) | CC BY 4.0 | PyPI | Schema validation of node 04 output |
| `presto` | 0.7.9 (2026-04-14) | AGPL-3.0 | PyPI | **Not used** — see below |
| `changeo` | 1.3.5 (2026-09-02) | AGPL-3.0 | PyPI | **Not used** |
| `immvoke` | — | AGPL-3.0 | `immcantation/immvoke` | **Not used** |
| IgBLAST | — | no licence file on the GitHub mirror | `ncbi/igblast`, pushed 2026-07-08 | **Not used**; see open item 3 |
| MiXCR | — | NOASSERTION, academic-use-only | `milaboratory/mixcr`, pushed 2026-12-13 | **Excluded** |

### The annotation decision

`abstar` 1.1.0 over IgBLAST + Change-O, for five reasons read from the source rather than
assumed:

1. **MIT**, so the AGPL question that blocked the first draft does not arise anywhere in the
   pipeline.
2. **The wheels bundle the germline databases** — the README states there is "nothing else to
   install and no network access at run time". That makes the whole pipeline egress-free,
   which is stronger than workflow-040 managed.
3. **It emits AIRR Rearrangement TSV or Parquet**, so the interoperability standard is preserved
   and the backend stays swappable. If abstar disappoints, node 04 is the only node to replace.
4. **The annotator is Rust** and the project describes itself as scaling "from a single sequence
   to billions of sequences" — the right shape for campaign-scale input.
5. It calls V, D, J and constant-region alleles **with ties**, which matters: a display library's
   synthetic scaffolds frequently sit equidistant from several germline alleles, and a backend
   that silently picks one is inventing a fact.

Against it: abstar is younger and less canonical than IgBLAST, and a customer may expect IgBLAST
specifically. Mitigated by the AIRR output boundary, and by open item 2 — a fixture that
cross-checks a sample of annotations against IgBLAST, run once, outside the image.

Two things about the real API, measured rather than assumed, that the first draft had wrong:

* `abstar.run(...)` returns a **Polars DataFrame** when `output_dir` is None, and its success
  marker in `annotation_status` is `"annotated"`, not `"success"`. A draft of node 04 assumed
  the latter and reported all 1198 good annotations as failures.
* `v_call_ties` and `j_call_ties` are `List(String)`, which CSV cannot hold. They are flattened
  to semicolon-joined strings rather than dropped, because the ties are the information that
  stops a single call being a fabricated certainty.

### Germline licensing was the real blocker

This is the finding that changed the design.

- **IMGT**: `igblastr`'s documentation states IMGT data is provided to academic users and
  not-for-profits under **CC BY-NC-ND 4.0**, and that private-sector use "needs a financial
  arrangement with CNRS". The NC and ND terms would both bite on a germline database baked into
  a commercially distributed image. *Not confirmed at imgt.org itself* — the terms page was not
  located — so this is recorded as reported, not verified. It does not need to be resolved,
  because of the next point.
- **OGRDB**: the AIRR Community's germline database states on its licensing page that
  "Information provided on this site is published under a CC0 (Creative Commons 0) license", and
  the AIRR-C Germline Database WG resources page (1 June 2026) states "All sets are freely
  available for commercial and non-commercial use." Copyright is retained by contributors and a
  citation is requested; individual sets may carry further citation requirements.
- **What abstar actually bundles**: `germline-sources/human/` holds
  `Homo_sapiens_IGH_VDJ_rev_9_ex.json`, `Homo_sapiens_IGKappa_VJ_rev_4_ex.json` and
  `Homo_sapiens_IGLambda_VJ_rev_3_ex.json` — OGRDB set exports — **alongside** `imgt_ig_c.fasta`
  and four `imgt_tr_*.fasta` files, which are IMGT-derived.

* **What the shipped database says.** `germline_dbs/human/manifest.toml` states the IG V/D/J
  provenance as "OGRDB Homo sapiens germline sets IGH_VDJ_extended rev 9, IGKappa_VJ_extended
  rev 4 and IGLambda_VJ_extended rev 3 (released 2024-10-12)" and the IG constant regions and
  all TR loci as IMGT GENE-DB. Counting `alleles.tsv` by `source`: **all 396 IG V/D/J alleles
  are OGRDB-sourced**; IMGT appears only in 103 IG constant-region alleles and the TR loci.

So the Ig V/D/J germlines come from OGRDB and are clear for commercial use; the constant-region
and TCR files are IMGT-derived, and they ship inside the wheel whatever this workflow does.
What this workflow controls is whether any of its *output* derives from them, and that is
enforced in three places rather than asserted once:

1. Node 01 refuses TR loci, so the IMGT-sourced TR alleles are never searched.
2. Node 04 drops every constant-region column before writing anything.
3. Node 04 fails if more than `max_constant_fraction` of sequences match a constant allele.

Point 3 rests on a measurement, not a hope: against real abstar 1.1.0, a V(D)J-only read
returns `c_call` null, and only a read containing constant-region nucleotides populates it. A
display construct has none, so a match means the input is not what the manifest claims. The
mutation suite breaks each of the three and requires the suite to notice. The image must still
carry OGRDB's citation request. Whether to strip the IMGT-derived files from the wheel entirely
is open item 1.

## Nodes

Eight nodes. One sentence each.

| Node | What it does |
|---|---|
| `01-ingest-campaign` | Reads the campaign manifest — which FASTQ belongs to which round, arm and replicate — validates that the files exist and pair up, and writes the one manifest every downstream node reads for round order, arm roles, library format and clonotype definition. |
| `02-qc-reads` | Trims adapters and low-quality tails and merges read pairs with `fastp`, reporting per-round yield, merge rate and length distribution, and measuring whether merged reads actually span the scFv linker instead of assuming it. |
| `03-dereplicate` | Collapses QC-passed reads to unique nucleotide sequences with a per-(round, arm, replicate) count vector, so annotation runs on uniques and the count matrix becomes an explicit artifact rather than something each later node recomputes. |
| `04-annotate` | Runs `abstar` over the unique sequences against the bundled OGRDB germlines and emits AIRR Rearrangement records with V/D/J calls and ties, junction, IMGT region boundaries, productivity and frame — constant-region calling off. |
| `05-clonotype` | Groups annotated uniques into clonotypes using the definition fixed in node 01, producing a clonotype × (round, arm, replicate) count matrix and one representative sequence per clonotype. |
| `06-enrichment` | Computes round-over-round and round-N-versus-round-0 frequency ratios, the Fisher-exact target-versus-control contrast with BH correction, and replicate concordance — and records which of those signals this campaign actually supports. |
| `07-rank-and-export` | Ranks clonotypes on the evidence available and writes the shortlist in workflow-039's exact panel schema, carrying the evidence columns through as extra columns that 039 preserves. |
| `08-report` | Renders one HTML report: per-round QC, diversity collapse across rounds, enrichment trajectories for the top clonotypes, the control contrast or its declared absence, replicate concordance, and the ranked shortlist. |

### How they connect

```
01-ingest-campaign
   └─► 02-qc-reads
          └─► 03-dereplicate
                 └─► 04-annotate
                        └─► 05-clonotype
                               └─► 06-enrichment ──┐
                                                   ├─► 07-rank-and-export ──┐
                               └───────────────────┘                        ├─► 08-report
                                                                            │
   (01's manifest is an input to every node; 02, 05 and 06 also feed 08 directly)
```

A straight chain with one fan-in. `07` depends on 05 and 06 because it needs both the
representative sequences and the evidence. `08` depends on 02, 05, 06 and 07 because it reports
QC, diversity, enrichment and the shortlist. The manifest from 01 is an input everywhere, which
is the point: round order, arm roles, library format and the clonotype definition are decided
once and read, never re-derived.

```toml
02-qc-reads         = ["01-ingest-campaign"]
03-dereplicate      = ["01-ingest-campaign", "02-qc-reads"]
04-annotate         = ["01-ingest-campaign", "03-dereplicate"]
05-clonotype        = ["01-ingest-campaign", "04-annotate"]
06-enrichment       = ["01-ingest-campaign", "05-clonotype"]
07-rank-and-export  = ["01-ingest-campaign", "05-clonotype", "06-enrichment"]
08-report           = ["02-qc-reads", "05-clonotype", "06-enrichment", "07-rank-and-export"]
```

### The manifest's three axes

Round, arm and replicate are independent and the first draft conflated the first two:

- **round** `0..N` — round 0 is the naive, unselected library and **belongs to no arm**. It is
  the denominator for round-N-versus-round-0 enrichment.
- **arm** `target | control` — parallel selections from round 1 on. The control arm is what makes
  a specificity claim possible.
- **replicate** — independent selections within an arm. Used by node 06 for concordance, not
  merged into a pooled count.

## Export schema, verified

Read from `workflow-039/input_files/README.md` on the `workflow/antibody-triage` branch: the
panel is `clone_id,vh,vl`; for nanobodies `vh` is given and `vl` left empty; and **"unknown extra
columns are carried through to the ranked output untouched"**. Node 07 therefore emits

```csv
clone_id,vh,vl,baseline_freq,final_freq,enrichment,enrichment_basis,control_contrast_q,replicate_concordance,specificity_evidence
```

and 039 carries every evidence column into its own report without either workflow needing to know
about the other's internals. `specificity_evidence` is the explicit declaration — one of
`control_arm`, `round0_only` or `none` — so the absence of a control arm survives the hand-off.

## Decisions taken during implementation

Four things were settled by building the thing, and each changed the design:

1. **Node 05 needs no clustering backend.** `vsearch` was a candidate; it is not used. v1's
   clonotype definition is identity-based (exact CDR3 amino acid sequence, optionally with V and
   J), so grouping is a dictionary key. A similarity threshold would need its own validation and
   buys nothing until the definition stops being identity-based. One fewer dependency, and one
   fewer licence (vsearch is NOASSERTION on GitHub) to reason about.

2. **Replicate concordance needs a fold-change, not a comparison.** The first implementation
   counted any frequency increase as enrichment, so a clone going from one read to two scored as
   concordant — which would hide the single-replicate duplicate burst the measure exists to
   catch. It now requires at least a doubling (`CONCORDANCE_MIN_FOLD = 2.0`). Caught by
   `test_logic.py`, not by the live run, which it had passed by luck.

3. **Reproducibility had to enter the ranking, not just the table.** This document promised a
   single-replicate clone would be "flagged, not ranked as if reproducible", but the first
   ranking policy only used concordance as a tie-break at tier 5. The end-to-end run showed
   `DUPBURST` significant on pooled counts and sitting at rank 2. Reproducibility is now tier 3,
   directly after control-arm significance.

4. **scFv pairing is measured but not used, in v1.** Node 02 resolves whether merged reads span
   the VH-linker-VL construct and records it. Recovering the partner chain needs a second,
   locus-restricted annotation pass over the remainder of each read, and that is deferred. v1
   exports single-chain rows for scFv and Fab, and the report says the pairing was recoverable
   and that this workflow did not recover it. This narrows what
   [the VH/VL pairing problem](#the-vhvl-pairing-problem) claims above: the *honest options* are
   as stated, but v1 implements only the single-chain one.

## Open items

1. **The published image does not exist yet.** It is registered in `apps/applications.json` and
   CI is wired to build it, but `ghcr.io/chiral-data/display-repertoire:2026_12_24` is empty
   until this branch merges to `main`. Publishing here is CI's job, not a manual `docker push`.
2. **A single round with target and control arms is refused.** That design can support the
   specificity contrast — the only real binding evidence here — but not an enrichment
   trajectory, and node 06's baseline logic would return an enrichment of 1.0 for every clone.
   Supporting it means deciding what the pipeline reports when there is nothing to enrich
   against, which is a design question, not a patch.
3. **IgBLAST cross-check fixture** — a one-off, outside the image, comparing a sample of abstar
   annotations against IgBLAST, to justify the backend choice with numbers rather than reasoning.
4. **Whether to strip abstar's IMGT-derived files** (`imgt_ig_c.fasta`, `imgt_tr_*.fasta`) from
   the image, given that no code path this pipeline uses touches them.
5. **Workflow-039's panel schema** is read from an unmerged branch and may still change.
6. **scFv partner-chain recovery** (see decision 4 above) — the design's own stated capability
   that v1 does not implement.
7. **Tier 2 verification is half done.** The E1 arm of SRP158510 has been run end to end in
   `cdr3` mode, on a 200,000-read-per-sample subsample, and reproduced the diversity collapse and
   control-arm contrast a working selection should show. It is not a recall measurement: that
   study's own hit list is not available to us. `vdj` mode has still never analysed real data,
   and full-depth scale (31 M reads for E1) is untested.
8. **47.5% of real unique sequences carried no FR4 motif** and are unexplained. They may be
   off-target amplification, primer dimer or reads whose motif was mutated, and `cdr3` mode does
   not distinguish those — it counts them as `no_fr4_motif` and moves on. Worth characterising
   before the mode is trusted for a yield claim.
9. **`cdr3` mode's light-chain path has never been run on light-chain data.** The `F-G-x-G`
   motif is unit-tested against a hand-built read only.

## Verification

**Tier 1 is done.** `tests/make_campaign.py` builds campaigns from abstar's own V(D)J simulator
with four planted clones, and `tests/test_end_to_end.py` asserts where each must land:

| Planted | Must | Result |
|---|---|---|
| `TARGET` — rises in the target arm only | rank first, be significant | rank 1, q = 5e-92 |
| `STICKY` — rises in **both** arms | enrich, but **not** be significant | enrichment 18.3, q = 1 |
| `ABUNDANT0` — dominates round 0, flat after | not be treated as a binder | enrichment 0.16, rank 19 |
| `DUPBURST` — a burst in one replicate | be marked not reproducible | concordance 0.5, `reproducible = False` |

`STICKY` is the assertion that matters, and it is checked as a pair: its enrichment must be high
enough that a pipeline ranking on enrichment alone would promote it, **and** it must still fail
the control contrast. If that pair ever stops holding, the pipeline has quietly become one that
cannot tell a binder from a plastic-sticker.

A second scenario drops the control arm entirely and asserts that
`specificity_evidence = round0_only` reaches every artifact including every panel row, and that
enrichment is still computed rather than withheld. A third asserts that the germline licensing
guard raises rather than reporting a zero it did not measure.

**Mutation testing is done.** 29 mutations, each disabling one piece of reasoning and each
required to make its invariant fail; 0 escaped. Per the workflow-040 standard, this is what
stops a check passing for the wrong reason. Three of the mutation tests were themselves
inverted on the first run and reported escapes — the suite found bugs in the suite.

**Still outstanding:**

- **Tier 2, a published campaign.** Re-analyse a public display dataset with a known outcome.
  Dataset not yet chosen.
- **Schema conformance against `airr` 2.0.0.** Node 04 asserts the columns it needs are present;
  it does not validate the record against the AIRR schema. The `airr` package is not currently
  an image dependency.
- **A real campaign.** Everything verified so far used synthetic reads with a planted answer.
  Real reads have been through node 04 once, and it refused them correctly: the closest public
  match (SRP158510) amplifies CDR H3 only, so abstar annotated 0 of 2000 at 76 nt. abstar
  bundles human, BALB/c, C57BL/6 and macaque germlines and nothing else, which rules out the
  chicken (PRJNA1507317) and camelid (PRJEB90877) datasets too. Tier 2 needs a human, mouse or
  macaque library amplified across the full V region with an input sample; see
  `tests/README.md` for the survey. That probe found a real defect in node 04's summary, which
  is the argument for doing this sooner rather than later.

**Done since the first draft of this section:** the image builds and every node runs inside it
with the network disabled, which is what turns the egress claim and the germline licensing
boundary from documented intentions into tested properties.
