# workflow-040 input files

This workflow's input is another workflow's output: the `*_generated.cif` files from
workflow-037 node 03, plus `design_metrics.json` from its node 04. The four designs here
are a bundled sample, so 040 can be run end to end without running 037 first.

Four, because that is workflow-037's `num_replicates` default: a sample that matches what
a default 037 run hands over, rather than an arbitrary handful.

## What is here

| File | Shape | Designed chain | Rg (Å) | Interface contacts | Overextended |
| --- | --- | --- | --- | --- | --- |
| `design_0_compact30_generated.cif` | compact | B, 30 res | 6.21 | 32 | no |
| `design_1_helix40_generated.cif` | helix | B, 40 res | 17.47 | 9 | yes |
| `design_2_extended50_generated.cif` | extended | B, 50 res | 54.84 | 0 | yes |
| `design_3_compact60_generated.cif` | compact | B, 60 res | 7.21 | 68 | no |

Each has the target in chain A, twice the designed length. The spread is deliberate: two
designs docked against the target, one elongated but still touching it, and one that does
not contact the target at all. A run over this sample exercises the filter rather than
passing everything — one of the four passes, and not the one you would guess. See
"Measured end to end" below.

`design_metrics.json` is the metrics table for all four, and it records
`designed_chain_source = manifest-target-chains` — the field node 01 reads to decide which
chain is the binder, produced by the node that really produces it rather than written here
by hand.

## How they were made

Four runs of 037's generator, because it applies the requested shape only to the first
design it writes, and the lengths differ so the four do not share one sequence:

```
python3 -I workflow-037/tests/make_designs.py <dir> 1 compact  30 --manifest
python3 -I workflow-037/tests/make_designs.py <dir> 1 helix    40 --manifest
python3 -I workflow-037/tests/make_designs.py <dir> 1 extended 50 --manifest
python3 -I workflow-037/tests/make_designs.py <dir> 1 compact  60 --manifest
```

All four runs reported `target_chains = ["A"]`, which was read from the manifests rather
than assumed. The four CIFs were then staged in one directory with a single
`generation_manifest.json`, and `design_metrics.json` was produced by running
workflow-037 node 04 over them **in its own image**, `rfd4-proteina:2026_11_25`.

## Measured end to end

Run on the GPU host, 2026-12-11, Phase 1 defaults (`single_sequence`, 5 models, 3
recycles, `score_interface = false`), every node under `docker run --network none`:

| Design | 037 compactness | sc-RMSD (Å) | pLDDT binder | Passes |
| --- | --- | --- | --- | --- |
| `design_0_compact30` | 0.77, compact | 12.68 | 94.86 | no |
| `design_1_helix40` | 1.95, overextended | **0.60** | 95.29 | **yes** |
| `design_2_extended50` | 5.64, overextended | 33.17 | 95.29 | no |
| `design_3_compact60` | 0.69, compact | 22.97 | 95.04 | no |

Node 03 took 62–71 s per design on an RTX 3060 Ti; the whole chain, nodes 01 to 05, took
4 m 34 s and wrote `report.html`, `validation_metrics.csv` and a one-record
`passing_sequences.fasta`.

**Read this result carefully, because it is a property of the generator, not a result
about designs.** The sequence is the `ALEKIAELKA` amphipathic repeat, which really does
fold to an ideal helix, so ColabFold returns a helix at ~95 pLDDT every time. The only
design whose *backbone* is an ideal helix is therefore the only one that matches its own
refold — and that is `helix`, the shape 037 node 04 flags as overextended. The `compact`
backbones are an artificial packing of the same sequence that nothing would refold to, so
they fail by 12 to 23 Å.

Two things worth taking from it, both real:

- **The pipeline discriminates.** sc-RMSD separates 0.60 from 33.17 on inputs that differ
  only in backbone, and the filter passes one of four.
- **pLDDT does not, here.** All four score 94.9 to 95.3. Fold confidence says the
  *sequence* folds; it says nothing about whether it folds to the backbone that was
  designed. That is exactly the gap sc-RMSD exists to cover, and this sample happens to
  demonstrate it.

Nothing here says the sample designs are good or bad. See below.

## What this sample is not

These are **synthetic** structures from a test generator, not RFD4-Proteina output. They
are idealised backbones carrying one repeated design cycle (`ALEKIAELKA`), so all four
sequences are the same motif at four lengths. Two consequences, both worth stating
plainly:

- **The ColabFold numbers a run produces over this sample say nothing about design
  quality.** They say the pipeline runs. A repeated amphipathic cycle is not a design
  anything proposed, and sc-RMSD or pLDDT measured against it is a property of the
  generator, not of a design method. The measured run above is the proof: the design that
  passes is the one whose backbone happens to be the helix its sequence folds to, which is
  a fact about `make_designs.py` and `ALEKIAELKA`, not about binder design.
- **This does not unblock `C5`.** That control needs real archived 037 GPU designs —
  designs that were not built to be easy — and it stays listed as blocked in
  [../tests/README.md](../tests/README.md). Replacing these files with real ones is still
  worth doing; it is a different task from making the workflow runnable.

The captured real prediction an earlier draft of this file expected here landed in
[../tests/reference/](../tests/reference/) instead, beside the controls that read it: the
monomer and complex `rank_001` scores files and PDB, measured on the GPU host with
`--network none`.

A file earns its place in this directory by measurement. Probe it, and record what the
probe reported in `tests/fixtures.json` beside the entry that uses it.
