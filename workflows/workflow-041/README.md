---
doc_id: workflow-041
domain: antibody-discovery
doc_type: workflow
version: "0.1.0"
deprecated: false
description: >
  Display campaign repertoire analysis. Takes FASTQ from each round of an antibody
  display selection, runs QC and dereplication, annotates with abstar against OGRDB
  germlines, groups reads into clonotypes, measures round-over-round enrichment with a
  target-versus-control specificity contrast, and exports a ranked panel in
  workflow-039's format. CPU only, no network.
tags: [antibody-discovery, display-library, repertoire, ngs, airr, clonotype, enrichment, cpu]
---

# Workflow 041: Display Campaign Repertoire Analysis

> **Status: built and run end to end inside the image, with the network off.** The image
> (`display-repertoire:2026_12_24`, 574 MB) builds clean and its three build-time assertions
> pass — including the germline-provenance check, which reports *396 IG V/D/J alleles, all
> OGRDB-sourced*. All eight nodes, and all three test suites, run inside it under
> `--network none`: 130 logic checks, 23 mutations caught, 52 end-to-end checks, 0 failures.
> A review pass after the build found four defects — including one where a dead replicate made
> `replicate_concordance` promote the duplicate bursts it exists to catch — all fixed, each
> pinned by a test verified to fail against the pre-fix code. Single-end campaigns now run end
> to end too.
> Registered in `apps/applications.json` as
> `ghcr.io/chiral-data/display-repertoire:2026_12_24`; CI publishes that image when this branch
> merges to `main`. What has *not* happened: no real campaign has been analysed — every number so far came
> from synthetic reads whose answer was planted. See [tests/README.md](tests/README.md) for
> exactly what was run and what the gaps are.

A discovery team panned an antibody library against a target. They have FASTQ files from each
round of selection and no idea which of the millions of sequences in them matter.

This workflow reads those files and returns a short, ranked list of clones worth expressing,
with the evidence for each one's position on the list. It answers the question the team
actually has: **which clones did the selection enrich, and which of those enriched because of
the target rather than because of the plastic?**

It is the pipeline that produces the panel [workflow-039](../workflow-039/README.md) triages.
039's input is a `clone_id,vh,vl` CSV that the user brings from somewhere; this is the
somewhere. Nothing else in the repo reads sequencing data from a selection experiment:
workflow-020 does bulk RNA-seq, and 013/033/037/040 design binders de novo, which is the
alternative to selecting them from a library rather than a step in it.

## Enrichment is not binding

The failure mode of every naive version of this pipeline: a clone's frequency rises across
rounds, so it gets called a binder. Frequency rises for plenty of reasons that have nothing to
do with the target — binding to the plastic, the blocking agent, the capture reagent or the
streptavidin; faster phage propagation; amplification bias; founder effects in a bottlenecked
population.

So enrichment here is a **ranking signal, never evidence of target binding**, and the workflow
is built around making that impossible to forget:

- A **control arm** — panning against no target, an irrelevant target, or the capture reagent
  alone — gives a real target-versus-control contrast, by Fisher's exact test with
  Benjamini-Hochberg correction.
- Where there is no control arm, enrichment is still computed, and the absence is written into
  the report, the metrics files and **every exported panel row** as
  `specificity_evidence = round0_only` (or `none`). That declaration travels into workflow-039,
  so a panel with no specificity contrast behind it cannot be mistaken downstream for one that
  has one.
- **Round-0 frequency** is reported for every shortlisted clone. A clone already abundant in
  the naive library is a different object from one that rose from nothing.
- **Replicate concordance** is reported and affects rank. Without UMIs a PCR-duplicate burst in
  one replicate is indistinguishable from enrichment on pooled counts; requiring a clone to
  have enriched in a *majority* of replicates is the only defence the pipeline has.

None of this is a binding assay, and the report says so in its own section.

## Nodes

| Node | What it does |
|---|---|
| [`01-ingest-campaign`](01-ingest-campaign/) | Reads the campaign manifest, validates that it describes a campaign that can be analysed, and writes the one file every downstream node reads for round order, arm roles, library format, loci and the clonotype definition. |
| [`02-qc-reads`](02-qc-reads/) | Trims and merges reads with `fastp`, failing the run when a sample's merge rate collapses, and measuring whether an scFv library's merged reads actually span the VH-linker-VL construct. |
| [`03-dereplicate`](03-dereplicate/) | Collapses reads to unique nucleotide sequences with a per-sample count vector, so annotation runs on uniques and the count matrix becomes an artifact every later node reads instead of recomputing. |
| [`04-annotate`](04-annotate/) | Runs `abstar` against the bundled OGRDB germlines and emits AIRR Rearrangement records with V/D/J calls and ties, junction, IMGT regions, productivity and frame. |
| [`05-clonotype`](05-clonotype/) | Groups annotated uniques into clonotypes by the definition node 01 fixed, picks a deterministic representative, and measures per-sample diversity. |
| [`06-enrichment`](06-enrichment/) | Computes smoothed frequency ratios, the one-sided Fisher target-versus-control contrast with BH correction, and replicate concordance — and records which of those this campaign supports. |
| [`07-rank-and-export`](07-rank-and-export/) | Ranks on the evidence available and writes the shortlist in workflow-039's panel schema, carrying the evidence columns through. |
| [`08-report`](08-report/) | One self-contained HTML report: the specificity declaration first, then the shortlist, the contrast, enrichment trajectories, diversity collapse and read QC. |

```
01-ingest-campaign
   └─► 02-qc-reads ─► 03-dereplicate ─► 04-annotate ─► 05-clonotype
                                                           ├──► 06-enrichment ──┐
                                                           │                    ├─► 07-rank-and-export ─┐
                                                           └────────────────────┘                       ├─► 08-report
   (01's manifest is an input to every node; 02, 05 and 06 also feed 08 directly)
```

The manifest from node 01 is an input everywhere, which is the point: round order, arm roles,
library format and the clonotype definition are decided once and read, never re-derived. The
one thing each node *does* resolve for itself is where the read files are mounted — a path is
not a scientific fact, and the node logs which root it used.

## Requirements

**CPU only. No GPU node, and no network access in any node.** abstar's wheels bundle the
germline databases, so there is nothing to download at run time — a stronger position than
workflow-040, which needed one egress node. A full campaign costs a CPU job.

## Germline licensing

This is the decision that shaped the workflow, so it is worth stating plainly.

abstar's bundled human database draws its **IG V, D and J alleles from OGRDB** — CC0, with the
AIRR-C Germline Database WG stating the sets are "freely available for commercial and
non-commercial use". Its **IG constant-region and all TCR alleles come from IMGT GENE-DB**,
whose terms (reported as CC BY-NC-ND 4.0, with private-sector use needing an arrangement with
CNRS) are not cleared for commercial redistribution. Verified in the shipped
`germline_dbs/human/alleles.tsv`: all 396 IG V/D/J alleles are OGRDB-sourced; IMGT appears only
in the 103 constant-region alleles and the TCR loci.

Three things keep this workflow's output on the OGRDB side, and all three are enforced rather
than documented:

1. Node 01 **refuses TR loci** outright.
2. Node 04 **drops every constant-region column** before writing anything.
3. Node 04 **fails if reads match constant-region alleles** beyond a small fraction — a display
   construct has none, so exceeding it means the library format is misdeclared or the reads
   carry vector sequence.

The image must still carry OGRDB's citation request. pRESTO, Change-O and `immvoke` are all
AGPL-3.0 and are not used; MiXCR is academic-use-only and is excluded.

## Outputs

| File | From | What it is |
|---|---|---|
| `campaign.json` | 01 | The campaign's facts: rounds, arms, replicates, library format, loci, clonotype definition, and `specificity_evidence`. |
| `qc.json`, `qc_summary.csv`, `qc/` | 02 | Per-sample read counts, merge rates, lengths, and the QC-passed reads. |
| `counts.tsv`, `unique_sequences.fasta`, `derep.json` | 03 | The count matrix and the uniques that get annotated. |
| `annotations.tsv`, `annotation_summary.json`, `annotation_failures.csv` | 04 | AIRR records, minus constant-region fields; and what failed to annotate. |
| `clonotypes.tsv`, `clonotype_counts.tsv`, `diversity.csv` | 05 | Clonotypes with representatives, their per-sample counts, and per-sample diversity. |
| `enrichment.tsv`, `enrichment_summary.json` | 06 | Per-clonotype enrichment, contrast p/q, concordance, and the count-floor verdict with its reason. |
| `ranked_clonotypes.tsv` | 07 | Every clonotype, ranked, with the evidence behind its position. |
| `panel.csv` | 07 | The shortlist in workflow-039's schema: `clone_id,vh,vl` plus carried-through evidence columns. |
| `report.html` | 08 | The self-contained report. |

Nothing is dropped silently anywhere. Reads lost at QC, sequences that failed annotation,
annotations without a CDR3, and clonotypes below the count floor are each counted and reported,
so a clone missing from the shortlist can be traced to the step that lost it.

## Parameters

Defaults are in [`global_params.json`](global_params.json); every one is documented in
[`.chiral/workflow.toml`](.chiral/workflow.toml). The ones that change what the result means:

| Parameter | Default | Why it matters |
|---|---|---|
| `library_format` | `vhh` | `vhh`, `scfv` or `fab`. Decides whether pairing is even possible. |
| `loci` | `IGH` | `IGH` for VHH, `IGH,IGK,IGL` for scFv/Fab. TR loci are refused. |
| `clonotype_definition` | `cdr3_aa_vj` | Identical CDR3 plus same V and J, or CDR3 alone. |
| `min_count` | `5` | The count floor. Below it a clonotype keeps its row but is never ranked. |
| `min_merge_rate` | `0.5` | A paired sample below this **fails the run**, because its frequencies are not comparable with the other rounds'. |
| `fdr_alpha` | `0.05` | BH level for the target-versus-control contrast. |

## Known limitations

- **No UMI handling.** pRESTO is the tool for UMI consensus and pRESTO is AGPL-3.0, so v1 does
  without. PCR duplicates therefore inflate counts; replicate concordance is the mitigation,
  and the report names the limitation.
- **scFv and Fab export single-chain rows.** Node 02 measures whether merged reads span the
  linker and records the answer, but **v1 does not use it to recover a partner chain** —
  that needs a second, locus-restricted annotation pass that is deferred. The pipeline does not
  invent a partner and does not claim to have found one.
- **No lineage or SHM analysis.** Synthetic libraries do not somatically hypermutate during
  panning; it would be theatre here.
- **Dereplication holds every unique sequence in memory.** Accepted by design; not measured
  above ~32,000 read pairs.

## Design doc

[`display_repertoire_pipeline.md`](display_repertoire_pipeline.md) holds the reasoning, the
upstream facts with the dates they were read, the statistics decisions and the open items.
