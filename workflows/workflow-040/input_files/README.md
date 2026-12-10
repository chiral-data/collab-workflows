# workflow-040 input files

This workflow's input is another workflow's output: the `*_generated.cif` files from
workflow-037 node 03, plus `design_metrics.json` from its node 04. The three designs
here are a bundled sample, so 040 can be run end to end without running 037 first.

## What is here

| File | Shape | Designed chain | Rg (Å) | Interface contacts |
| --- | --- | --- | --- | --- |
| `design_0_compact_generated.cif` | compact | B, 30 res | 6.21 | 32 |
| `design_1_helix_generated.cif` | helix | B, 40 res | 17.47 | 9 |
| `design_2_extended_generated.cif` | extended | B, 50 res | 54.84 | 0 |

Each has the target in chain A, twice the designed length. The spread is deliberate:
one design docked against the target, one elongated but still touching it, and one that
does not contact the target at all. A run over this sample therefore exercises the
filter rather than passing everything.

`design_metrics.json` is the metrics table for all three, and it records
`designed_chain_source = manifest-target-chains` — the field node 01 reads to decide
which chain is the binder, produced by the node that really produces it rather than
written here by hand.

## How they were made

Three runs of 037's generator, because it applies the requested shape only to the first
design it writes, and the lengths differ so the three do not share one sequence:

```
python3 -I workflow-037/tests/make_designs.py <dir> 1 compact  30 --manifest
python3 -I workflow-037/tests/make_designs.py <dir> 1 helix    40 --manifest
python3 -I workflow-037/tests/make_designs.py <dir> 1 extended 50 --manifest
```

All three runs reported `target_chains = ["A"]`, which was read from the manifests
rather than assumed. The three CIFs were then staged in one directory with a single
`generation_manifest.json`, and `design_metrics.json` was produced by running
workflow-037 node 04 over them **in its own image**, `rfd4-proteina:2026_11_25`.

The sample was then run through 040 nodes 01, 01b and 02 in `colabfold:2026_10_08`:
node 01 resolved chain B as the binder for all three from the manifest source, 01b
recorded the Phase 1 no-op without touching the network, and node 02 wrote three
monomer FASTAs of 30, 40 and 50 residues. Node 03 onward needs a GPU and was not run
here.

## What this sample is not

These are **synthetic** structures from a test generator, not RFD4-Proteina output.
They are idealised backbones carrying one repeated design cycle (`ALEKIAELKA`), so all
three sequences are the same motif at three lengths. Two consequences, both worth
stating plainly:

- **The ColabFold numbers a run produces over this sample say nothing about design
  quality.** They say the pipeline runs. A repeated amphipathic cycle is not a design
  anything proposed, and sc-RMSD or pLDDT measured against it is a property of the
  generator, not of a design method.
- **This does not unblock `C5`.** That control needs real archived 037 GPU designs —
  designs that were not built to be easy — and it stays listed as blocked in
  [../tests/README.md](../tests/README.md). Replacing these files with real ones is
  still worth doing; it is a different task from making the workflow runnable.

The captured real prediction the earlier draft of this file expected here landed in
[../tests/reference/](../tests/reference/) instead, beside the controls that read it:
the monomer and complex `rank_001` scores files and PDB, measured on the GPU host with
`--network none`.

A file earns its place in this directory by measurement. Probe it, and record what the
probe reported in `tests/fixtures.json` beside the entry that uses it.
