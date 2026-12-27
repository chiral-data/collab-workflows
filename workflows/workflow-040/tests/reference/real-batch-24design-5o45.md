# A real 037 batch through 040: 24 designs against PD-L1

This is the first time 040 has been run on output it did not generate for itself. Every
number in the control suite before this one came from a fixture, a literature case or a
hand-built negative. This page records what happened when a real RFdiffusion-4 batch went
through the pipeline end to end, and the one result that changes what Phase 3 can be.

Measured 2026-12-13/14 on the GPU host. Nothing here is a projection.

## What was run

Generation, workflow-037, node 03:

```
rfd4-generate inputs=design_spec.yaml out_dir=out num_replicates=24 seed=1040
              batch_size=1 ~metrics compile_lengths=null
              hf_ckpt_revision=a06e2509c7033b010fc43614e9fd840303588502
```

- Target: chain A of `5o45_cropped.cif.zst`, 115 residues, the PD-L1 construct 037
  vendors. RFD4-Proteina 0.0.3, RTX 3060 Ti.
- 24 designs in **1193.3 s**, 49.7 s each. No CUDA OOM.
- Designs are **unscreened**: the RFD4 path runs no SecureDNA check, and the generation
  manifest says so. Nothing downstream of here treats them as safe to synthesise.

Validation, workflow-040, two passes over the same 24 designs:

| Pass | Config | Predictions | Wall clock |
|---|---|---|---|
| Phase 1 | `score_interface=false`, offline, `single_sequence` | 24 monomer | 1944.6 s (81.0 s each, range 63.2–90.5) |
| Phase 2 | `score_interface=true`, target MSA from the server | 48 (24 mono + 24 cplx) | ~2.5 h |

Phase 2's alignment: 4097 sequences, 4096 homologs, for the 115-residue target, sha256
`82884c1de08b062e…`, recorded as `binder_sent_anywhere: false`. That is a check, not a
structural guarantee: `design_inventory.json` carries `binder_sequence` for every design,
so the designed sequences **are** inputs to node 01b. What keeps them out of the payload
is `assert_no_designed_sequence()` immediately before the POST, shown refusing by the
`egress-refuses-a-designed-sequence` fixture. One sequence went out — the fused target
chain, public native protein from the PDB.

Evidence, with `MD5SUMS` beside each. **It lives on the GPU host, not in this repo and not
under the home directory of whoever is reading this** — the paths below are on
`john@100.112.149.103` (hostname `amd-c12-1`), which is also the only machine here with a GPU:

- `john@100.112.149.103:~/wf040-evidence/filter-rate-24design-5o45/` — Phase 1, plus
  `norm.py` and `length-normalisation-analysis.txt`
- `john@100.112.149.103:~/wf040-evidence/phase2-24design-5o45/` — Phase 2, plus
  `phase2.py` and `phase2-table.txt`

## Phase 1: the filter rate

**24 in, 20 pass, 4 rejected — a 16.7% rejection rate.**

| Design | len | `sc_rmsd_A` | `plddt_binder` | 037 clash | passes |
|---|---|---|---|---|---|
| design_17 | 59 | 12.0914 | 85.15 | no | **no** |
| design_22 | 59 | 8.0568 | 74.35 | no | **no** |
| design_12 | 120 | 6.8438 | 45.35 | no | **no** |
| design_6 | 100 | 3.2719 | 75.71 | **yes** | **no** |
| design_4 | 110 | 0.2832 | 96.97 | **yes** | yes |
| (19 others) | 59–120 | 0.2099–1.6907 | 88.31–97.15 | no | yes |

That is the honest headline number, and it should be quoted with its qualifications
attached. It is one batch, one target, one seed, one design method. It is a rate at which
040 rejects 037's output, not a false-positive rate, because none of these 24 designs has
a binding measurement. No design here is known good or known bad.

### The distribution is bimodal, so the cutoff is not doing the work

Twenty designs sit between 0.2099 and 1.6907 Å. Four sit at 3.2719, 6.8438, 8.0568 and
12.0914. The gap between 1.69 and 3.27 is empty. **Any `sc_rmsd_A` cutoff from ~1.7 to
~3.2 returns the identical verdict on this batch.** The shipped 2.0 is not a tuned number
and this batch cannot tune it; it simply lands in the gap.

### `plddt_binder` contributes nothing as a gate

Taken alone, `sc_rmsd_A ≤ 2.0` admits 20 of 24. `plddt_binder ≥ 80` alone admits 21.
Together they admit 20 — the same 20.

`design_17` is rejected by RMSD and not by pLDDT (85.15, comfortably passing, while its
refold is 12.09 Å from the designed backbone). **The converse set is empty**: no design in
this batch is caught by pLDDT that RMSD does not already catch.

This is the §8.6 point arriving from a second direction. `C4`, 115 alanines, scores 95.81.
Here, 24 real designs give the metric nothing to add. `plddt_binder` is a model's report on
its own confidence; `sc_rmsd_A` is a comparison against an external reference. Only the
second is doing work.

### Cost

Phase 1 validation costs **1.63× generation** per design on this hardware (81.0 s against
49.7 s). Phase 2 costs far more than that, and the figure is worth stating as a multiple of
generation rather than of Phase 1, because that is the comparison a user makes:

| Against 1193.3 s of generation | Wall clock | Multiple |
|---|---|---|
| Phase 1 alone | 1944.6 s | **1.63×** |
| Phase 2 alone | ~9000 s (~2.5 h) | **~7.5×** |
| Both passes, as actually run here | ~10900 s | **~9×** |

Phase 2 is a second pass over the same designs rather than an extra step on the first, so
it re-runs the 24 monomer predictions alongside the 24 complex ones — 48 predictions in
all, which is where its cost comes from. Running both, which is what this batch did, costs
about **nine times** the generation it filters.

An earlier version of this section said Phase 2 "roughly triples that again", which reads
as about 5× generation and understates the measured cost by roughly half. The ~2.5 h is
itself a rounded wall-clock figure, so the derived multiples are approximate — but not
approximate enough to excuse that sentence. A validation step that costs nine times the
generation it filters is the thing a user notices first, and the README says so plainly.

## Phase 2: the interface metrics, measured on real designs for the first time

All 24 designs scored on the complex path. `plddt_target` ran **86.66 to 96.57 across all
24** — the first Phase 2 batch in this repo where the target was modelled well enough for
the interface numbers to mean anything. §4's whole argument is that interface metrics
measured against a badly modelled target describe the prediction mode rather than the
design; that failure condition does not apply here.

### `design_4` is the result worth reading twice

```
design_4   sc_rmsd 0.2832   plddt_binder 96.97   -> PASSES the shipped gate
           iptm 0.43        pae_interaction 11.31   -> fails BOTH interface thresholds
           037 clash: yes (inter-chain CA-CA < 3.8 A)
```

A design whose chains pass through the target scores 0.28 Å and 96.97 pLDDT. It is the
fifth-best design in the batch by the gate's own ranking. The gate ships it.

The interface metrics catch it, and they catch it on both numbers independently. So does
`design_6`, the other clashing design, at 0.30 / 14.98. **Neither clashing design is
admitted by either interface threshold.**

This is not subtle and it is not a near miss. `sc_rmsd_A` asks whether a sequence recovers
its own backbone. A binder can recover its backbone perfectly while occupying the same
space as the target, because the monomer prediction never sees the target. The metric is
blind to the failure by construction, and this batch is the first time that blindness has
been demonstrated on a real design rather than argued.

### If the interface metrics gated

| Gate | Admits | Clashing designs admitted |
|---|---|---|
| `sc_rmsd_A ≤ 2.0` + `plddt_binder ≥ 80` (shipped) | 20 of 24 | **design_4** |
| `iptm ≥ 0.5` alone | 16 of 24 | none |
| `pae_interaction ≤ 10.0` alone | 16 of 24 | none |
| shipped + both | 13 of 24 | none |

The filter rate would move from 16.7% to **45.8%**.

The two interface thresholds admit 16 each but **not the same 16**. `iptm` admits
`design_1` at 0.63 where PAE rejects it at 10.55; PAE admits `design_2` at 9.25 where
`iptm` rejects it at 0.49. Both disagreements are on designs sitting within 0.01 and 0.55
of their cutoffs. Two metrics that disagree at the boundary are two metrics neither of
which is calibrated, which is the state §7 already declares.

### Three designs fold alone and collapse in complex

`plddt_binder_in_complex` floors on `design_1` (61.93), `design_12` (62.79) and
`design_22` (64.29). `design_1` is the striking one: 92.68 as a monomer, 61.93 with the
target present, and it passes the shipped gate. The monomer arm cannot see this, because
the monomer arm is where the shipped gate lives.

### The monomer arm reproduced

Worst-case disagreement between Phase 1's `sc_rmsd_A` and the monomer arm of Phase 2 was
**0.343 Å** across 24 designs, and all 24 pass/fail verdicts were identical. Two runs
three hours apart on the same inputs agree. That is also what rules out the node 03
shared-directory defect (fixed in `8d01c747`) having disturbed these numbers.

## The result that closes a question: dominance

The obvious response to `C13` — a crystallised, deposited, published binder that 040
rejects at 5.1410 Å and 74.40 pLDDT — is that the thresholds need calibrating, and §7
already names length as the suspect: *"scale-dependent; a 30-mer and a 150-mer should not
share a cutoff."* `C13` is 124 residues, the batch spans 59–120, `C12` is 60. The data to
fit a length-normalised threshold is on disk.

It was fitted. It does not work, and the reason is not the choice of normalisation.

**Step 1 — every normalisation has a feasible window on the labelled controls.** Admitting
`C12` and `C13` while rejecting `C3`, `C4` and `C14` is satisfiable under all six forms
tried: unnormalised, `rmsd/√N`, `rmsd/√(N/100)`, `rmsd/(N/100)`, Maiorov–Crippen
`RMSD_100`, and `rmsd/(N/100)²`. So far, so promising.

**Step 2 — the constraint that actually bites.** Admitting `C13` (5.1410 Å at 124 res)
while still rejecting `design_6` (3.2719 Å at 100 res, chains through the target) requires

```
f(124) / f(100) > 1.5713
```

| Normalisation | ratio | clears 1.5713? |
|---|---|---|
| none | 1.0000 | no |
| `rmsd/√N` | 1.1136 | no |
| `rmsd/√(N/100)` | 1.1136 | no |
| `rmsd/(N/100)` | 1.2400 | no |
| Maiorov–Crippen `RMSD_100` | 1.1076 | no |
| `rmsd/(N/100)²` | 1.5376 | no |

The closest is `N²` at 1.5376, and it still falls short. Reaching 1.5713 needs `f` growing
faster than `N^2.07` — not a length correction, a different metric. Every feasible
threshold found in step 1 admits **both** clashing designs and drops the filter rate to
8.3%.

**Step 3 — dominance, which closes it regardless of functional form.**

```
C13        sc_rmsd_A  5.1410   plddt_binder  74.40     deposited, crystallised, published
design_6   sc_rmsd_A  3.2719   plddt_binder  75.71     037: inter-chain CA-CA < 3.8 A
```

`design_6` is better than the real binder on **both gating metrics at once**. Any gate
monotone in `sc_rmsd_A` and `plddt_binder` — which is every threshold pair, every length
normalisation of either, and every weighted combination of the two — admits `design_6`
whenever it admits `C13`.

The question is settled by the data and not by the cutoff. **These two metrics cannot
separate a deposited binder from a design whose chains pass through the target.** No amount
of calibration changes that, because calibration only moves a boundary and the ordering is
wrong.

### What dominance does not establish

`design_6`'s label is 037's geometry heuristic — inter-chain CA-CA below 3.8 Å — not an
experiment. `C13`'s label is a crystal structure. The two labels are not of equal quality,
and the argument should not be stated as though they were.

It does not rescue the gate. If `design_6` is not genuinely bad, then the gate has no
demonstrated true positive either, and the pair of metrics is unvalidated in the other
direction instead. Either reading leaves the same conclusion: on the only two labelled
points available, these metrics do not order the classes correctly.

## What this means for Phase 3

§12 defines Phase 3 as *"run §9's controls, set thresholds from measurement."* On
`sc_rmsd_A` and `plddt_binder` that is not achievable, and the dominance result is why.
Fitting those two further is fitting a boundary through a set that is not separable by
them.

What separated, on every labelled point available, is the interface pair. `iptm` and
`pae_interaction` classify `C13` and `C14` correctly where the gating metrics classify
`C13` wrongly, and on this batch they catch both clashing designs that the gate admits or
nearly admits. The calibration target should move to them.

That cannot be done yet either, and for a reason more tractable than the one above:
**n = 1 positive.** `C13` is the only labelled good binder in the suite. `C14` is an easy
negative — the judge prints that itself, binder floored at 32.35. Fitting `iptm ≥ 0.5` on
one positive and one easy negative is §8.17 exactly: a control built on an unmeasured
assumption tests the assumption.

Phase 3 is blocked on **labels, not on compute**. The prerequisite is a hard negative and
more than one positive. Until those exist, the correct state for all four thresholds is the
one node 04 already reports: `thresholds_are_calibrated = false`.

## What this batch does establish

- 040 runs end to end on real 037 output, offline on the Phase 1 path, with the egress
  boundary held on the Phase 2 path.
- The two halves of the shipped gate are not independent; one of them does no work.
- `sc_rmsd_A` is blind to a binder occupying the target, and this is now measured on a
  real design rather than argued from the metric's definition.
- The interface metrics see that failure, and would roughly triple the rejection rate.
- The shipped gate's two metrics cannot be calibrated to separate the only two labelled
  points the suite has.

## What it does not

- Any claim about binding. Nothing in this batch has been measured against an experiment.
- Any false-positive or false-negative rate. Those words require ground truth.
- Any claim that 16.7% or 45.8% generalises past one target, one seed and one design
  method.
- Reproducibility from the repository. The 24 designs are not committed, which is why
  `C5` is recorded below as measured-but-not-reproducible rather than met.
