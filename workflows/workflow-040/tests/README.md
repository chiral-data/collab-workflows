# workflow-040 test suite — plan and merge gate

Status: **running.** 57 cases, Gate A met both on the host and in the image, Gate B
Phases 1 and 2 met on the GPU; Phase 3 is not started and §12 of `validation_pipeline.md` records why its original
definition no longer holds. This file opened as a plan and kept its shape as the suite was
built, so trust each case's own status column over any summary sentence.

This document and `fixtures.json` beside it are the **acceptance criteria** for
workflow-040. Passing them is what makes it mergeable; `validation_pipeline.md` §8 is
what they are derived from.

## Why this suite is different from 037's

037's suite says, in writing, that it tests the plumbing and not the science:

> Passing means the pipeline does not silently corrupt, drop, mislabel or misnumber its
> input, and that its geometry flags fire where they should. It does not mean a design is
> good. (`5a2d9b3f`)

That was the honest claim for a generator. **It cannot be the standard here, because 040
is the scorer.** A 040 that passes every plumbing check and scores barnase–barstar badly
is worse than no 040 at all: it would reject good designs while looking like it worked.
029 shipped exactly that failure twice — once when a chain-order bug meant every design
scored iPTM ~0.2 (`d5ba7487`), once when a receptor trim moved the PAE floor out of reach
and two runs scored 2/16 then 0/16 (`8e4772a7`). Neither moved an exit code. Both looked
like "the designs are bad."

So the suite has two tiers, and **both** gate the merge.

## The two tiers

### Tier 1 — CI. No GPU, deterministic, runs on every change.

Plumbing, rejections, and scoring against synthetic predictions whose correct answer is
known by construction. This is the tier that catches the §8 defect classes.

It reaches nodes 04 and 05 without a GPU the same way 037 reached its nodes 04–06: those
nodes read structured output, not the predictor, so a hand-built prediction exercises them
exactly as a real one does, and deterministically, which a sampled prediction never could.

### Tier 2 — GPU. Run by hand on the GPU host, numbers recorded here.

The controls that can falsify the scoring itself. This mirrors how every 037 fix was
verified — each commit message carries its measured numbers, e.g. "Verified on the GPU
node: the clash is flagged at 0.49 Å and sorts last despite its 570 contacts"
(`304006fa`). The suite cannot run these in CI and does not pretend to.

**Phase 1 of this tier has run, twice, and it found more than Tier 1 did.** Five controls
through all five nodes on a real GPU with `--network none`: the scorer is right on a
designed binder (0.93 Å at 95 pLDDT, exported with its `UNSCREENED` tag), the native
positive controls were the wrong controls, and `plddt_binder` cannot gate alone because
115 alanines score 95.8. Numbers, provenance and reasoning in
[`reference/tier2-phase1-controls.md`](reference/tier2-phase1-controls.md).

## Merge gate

### Gate A — Tier 1, required for every phase

1. **Zero `FAIL`.** As in 037, known gaps carry `"status": "open"`, report as `GAP`, and
   do not fail the run.
2. **Every `GAP` is listed in "Known gaps" below**, with what it is and why it is not
   fixed. An unlisted gap is a fail.
3. **Every check demonstrated non-vacuous — mechanically, every run.** `check_fixtures.py`
   reads a tree on disk and nothing else, so corrupting that tree is a suppression of the
   behaviour. After judging, it copies each case's tree once per corruption, applies one
   edit a plausibly-wrong node would have produced, and re-runs every check that passed.
   A check that no corruption can break is reported `VACUOUS` and fails the gate. The
   handful of claims that do not live in an artifact at all — a process that no longer
   exists, three exit codes, the container's `--network none` — are named in
   `NOT_IN_THE_TREE` with what does falsify each, so "nothing broke it" cannot quietly
   mean two different things. This is not ceremony: 037 shipped four checks that passed
   for the wrong reason, and a check that passes vacuously is worse than no check because
   it is also evidence (§8.4).
4. **Docs updated in the same commit** as the behaviour they describe (§8.15).

Items 1–3 are enforced by the suite itself and printed at the end of every run. Item 1 and
3 also decide its exit code.

### Gate B — Tier 2, required per phase

**Phase 1 (self-consistency): MET, 2026-11-21.** Measured twice on the GPU host, offline.
Full numbers, provenance and findings in
[`reference/tier2-phase1-controls.md`](reference/tier2-phase1-controls.md).

| | role | len | `sc_rmsd_A` | `plddt_binder` | passes |
|---|---|---|---|---|---|
| `C12` designed helix | positive | 60 | **0.9272** | **95.05** | **yes** |
| `C3` scrambled | negative | 115 | 18.8308 | 44.94 | no |
| `C4` poly-alanine | negative | 115 | 49.0800 | **95.81** | no |
| `C1` 4ZQK PD-1 native | diagnostic | 115 | 16.5096 | 49.33 | no |
| `C2` 1BRS barnase native | diagnostic | 108 | 11.5737 | 43.09 | no |

- `C12` — a designed sequence on an idealised backbone **must pass**, and does: it
  recovers its own backbone to under 1 Å at 95 pLDDT, and is the one design exported,
  carrying the `UNSCREENED` tag.
- `C3`, `C4` — scrambled and poly-alanine sequences **must fail**, and do.
- The **separation margin** on `sc_rmsd_A` is **+17.90 Å**. If the positives and negatives
  do not separate, 040 is wrong and does not merge. This is the one check that can falsify
  the scoring rather than the plumbing.
- `plddt_binder` is **measured but does not gate**: `C4`, 115 alanines, scores 95.81 —
  above the real design, and past the 80.0 threshold. It may reject a design, never admit
  one. See finding 3.
- `C1`, `C2` — **downgraded from positives to diagnostics after being run.** They failed,
  and the control was wrong rather than the scorer: §4 predicts at `single_sequence`, which
  is the mode a native protein cannot be folded in. They are now the `single_sequence`
  baseline that Phase 2's MSA arms are measured against. See finding 2.
- The judge is shown refusing: `bash tests/falsify_controls.sh <run>` mutates one number
  at a time and requires a `NOT MET` each time. Six of six refused, and that pass found
  two defects in the judge itself.
- `C6` — a real prediction killed at a short timeout. **MET.** A 35 s budget against a
  `colabfold_batch` holding 2357 MiB: 85 predictor process lines sampled mid-prediction,
  nothing of it alive afterwards **inside a container that outlived the node**, the device
  back to 1 MiB, and all five designs recorded failed with the budget in the reason. It
  found a real defect in node 03 — the predictor's stdout is block-buffered, so a killed
  run lost it and the reason was empty; it now falls back to colabfold's own log file and
  names the source.
- Every number recorded here and in the reference file, including both chains' pLDDT.

**Phase 2 (interface scoring):** adds `C7`–`C11`, and `C13`/`C14`. **Gate B Phase 2 is
MET, on `C13`/`C14`, measured 2026-11-25.** `C8`/`C9` were run twice before it and are
`NOT INTERPRETABLE`, which is a distinct verdict from NOT MET and is the correct one for
them: their binder is native barnase, which §4 gives no alignment, so the interface was
capped on the positive's side in both runs. `C13` is `7XYQ`'s `DBL1_03`, a **deposited de
novo** binder, which is why both of its chains can model under the same flags.

| run | target MSA | `plddt_target` | `plddt_binder_in_complex` | `iptm` C8 / C9 |
|---|---|---|---|---|
| 1, offline | 9 synthetic rows | 38.28 / 39.19 | 34.99 / 30.05 | 0.0900 / 0.1700 |
| 2, `--allow-egress` | **3600 from the server** | **85.42 / 85.98** | 38.55 / 43.26 | 0.1900 / 0.2500 |

**Run 2 confirmed the primary pre-registered claim and still could not tell.**
`plddt_target` went 38.28 → 85.42, which is §4's predicted 38.4 → 83.7 almost exactly. But
`iptm` still does not separate, because the **binder** is now the floored chain at 38.55 —
and that is Phase 1's measured figure for native barnase given no alignment (43.09; this
run's own monomer arm says 43.47).

**`C8`/`C9` are mis-specified in the mirror image of `C1`/`C2`.** §4 gives the binder no
alignment by design, which is correct for a de novo design and wrong for native barnase.
Phase 1 retired its native *binder* for this; Phase 2 fixed its native *target* and left
the native binder in place. Third time, same error, different chain.

**So 040's interface scoring remains unvalidated — not disproven.** No Phase 2 control has
yet had **both** chains modelled, and the judge now refuses to report separation at all
when either is below 70 pLDDT. What Phase 2 needs is a **designed** binder known to bind,
with a solved complex: `C12`'s move one phase up. Full numbers, the pre-registration, the
way its refutation condition triggered and why that condition was itself too weak are in
`tests/reference/tier2-phase2-controls.md`.

- **Phase 2 has no positive control capable of returning a meaningful interface number.**
  That is the real gap: until one exists, Phase 2 cannot tell a broken scorer from a broken
  control, the way Phase 1's `C12` could. The interface path is plumbed and guarded, and
  **unvalidated as a score**.
- `C8` and `C9` need a real target MSA, which needs the same `api.colabfold.com` fetch
  `C7` was already waiting on. All three now unblock together, and that fetch is the user's
  call: `run_controls_phase2.sh` will not make it without `--allow-egress`.
- `C7` is the three-way MSA diagnostic that settles §4 by measurement. Two of its three
  arms are now in hand: `single_sequence` on a native chain gives 49.33 and 43.09 pLDDT,
  and an uninformative 9-row alignment gives 38.28 — i.e. the same thing, which is the
  point. **The full-MSA arm is now in hand too**: run 2's 3600-sequence alignment gives
  85.42, so §4's three-way comparison is complete on the target side — 38.4 unaligned,
  38.28 on a synthetic alignment, 85.42 on a real one. §4's decision is measured, not
  assumed.
- Phase 2 does not merge if `C7` shows the target-only alignment failing to recover the
  full-MSA numbers — that is the §11.1 gate, and the answer is to re-make the §4 decision,
  not to patch around it.

**Phase 3 (calibration):** thresholds re-derived from the controls and written into the
README beside each number, with what was measured. Until then `pae_interaction` ships as
a provisional band, not a gate (§7), and `plddt_binder` ships knowing a poly-alanine
clears it.

## Harness

Seventeen pieces: seven for Tier 1, ten for Tier 2. One already existed and was extended
in place rather than forked. Five more sit outside both gates and are listed at the end:
two static audits, two probes that answered a question once and are kept so the answer can
be re-taken, and one hand smoke test.

**The two audits are there because the suite missed something.** Both were written after a
defect got past it, and both answer their question statically, in a second, without staging
anything: `audit_ports.py` after node 02 wrote three files and declared one, and
`audit_coverage.py` after a rendered column turned out to have no check. Neither replaces
the suite. What they do is close the gap the suite cannot close by itself — noticing what
is *absent*, which is §8.3's whole subject and the hardest thing for a test to see.

| Piece | Role |
|---|---|
| `make_designs.py` | 037's, **extended in place**. Builds the design CIFs that are 040's *input*. See below. |
| `make_predictions.py` | Builds the synthetic *predictions* — a `rank_001` PDB plus a scores JSON — with a known correct answer. |
| `make_target_msa.py` | Builds the target alignment node 01b reads on the complex path, with the query taken **out of the inventory node 01 just wrote** and the homologs built from it by point substitution. A hard-coded a3m would mismatch the query and 01b would correctly refuse it, which would test the refusal instead of the path. It refuses nothing itself: a monomer, or a batch disagreeing about its target, is 01b's refusal to make, and a harness that pre-empted it would leave the node's guard never shown refusing (§8.13). |
| `probe_design.py` | Measures a design CIF independently: chains, lengths, sequences, residue ids, gaps, and an md5 of the Cα coordinates in order. Shares no parser with any node, per 037's `probe_entry.py` (§8.4). |
| `run_fixtures.sh` | The entry point, at the name 037's suite uses. A wrapper. |
| `run_fixtures.py` | Stages and runs every CI case, and **decides nothing**. Leaves each step's inputs, outputs, log and exit code on disk. |
| `check_fixtures.py` | The `CHECKS` table and the falsification pass. Reads the tree; **runs nothing**. Each check returns `(status, detail)` and the detail carries the numbers, so a failure reads as evidence rather than as an assertion. |

Tier 2 has the same split -- one piece builds, one runs, one judges, one attacks the judge:

| Piece | Role |
|---|---|
| `make_controls.py` | Turns a deposited mmCIF into 040's input format: picks a chain by `auth_asym_id`, applies `native` / `scrambled` / `poly-alanine` to the **sequence only**, asserts the backbone did not move, and records what it did. |
| `make_c12_provenance.py` | Measures the provenance of `C12`, the one control that comes from 037's `make_designs.py` rather than the PDB, with the same reader and field names as the other four. |
| `run_controls.sh` | Fetches the entries, probes them, builds the controls, and runs 037 node 04 plus all five 040 nodes **in the image, on the GPU, with `--network none`**. Guards free space first and refuses below 8G. |
| `report_controls.py` | Judges Gate B Phase 1: per-control verdict, separation margin with its sign, provenance. Reads `design_scores.json`; recomputes nothing. |
| `falsify_controls.sh` | Mutates one number or flag in a copy of a control run and requires `report_controls.py` to refuse. A `MET` verdict means nothing without it (§8.13). |
| `run_c6.sh` | Control `C6`: starts a container that **outlives the node**, runs node 03 in it under a short budget against a real prediction, samples what is alive mid-run, and asks afterwards what survived. |
| `report_c6.py` | Judges `C6`'s five claims, and refuses a process listing it cannot show to be a listing. |

And the same four-way split again for Phase 2, because the interface metrics are a
different claim and share nothing with the self-consistency ones but the tree they are
read from:

| Piece | Role |
|---|---|
| `run_controls_phase2.sh` | `C8` and `C9` in **one run, one target, two binders**: barnase native and barnase shuffled on barstar. Identical coordinates, identical composition, identical numbering; the sequence is the only difference, which is what makes it a control rather than two experiments. Runs node 01b, both prediction inputs, the multimer model on the GPU, and nodes 04–05 — and shows node 03 refusing `single_sequence` on the complex path before spending GPU time on the real one. |
| `report_controls_phase2.py` | Judges Gate B Phase 2. **Applies a 70.0 pLDDT modelled-chain floor first, to the positive's two chains and to the negative's target**, and returns `NOT INTERPRETABLE` (exit 2) without printing any separation margin when any of them is below it, because a margin read off a floored chain measures the floor (`8e4772a7`). The **negative's binder is exempt**: scrambling destroys the fold and that is the intervention, not an artifact of the flags, so requiring it to model would require the negative to stop being a negative. When it is floored the run is still judged and the confound is printed as a `limit:` line, never as a `  - ` bullet, which is reserved for refusals. Reads `pair.txt` for which control is which. Otherwise `iptm` gates; `pae_interaction`, `plddt_target` and `plddt_binder_in_complex` are diagnostics, since no control has calibrated them. |
| `falsify_controls_phase2.sh` | Eight mutations, each of which must be refused: the positive collapsing, the negative scoring as well as the positive, the separation inverting, the gating metric going missing, a control row vanishing, a control appearing twice, **a chain below the modelled floor** (which must come back `NOT INTERPRETABLE`, not MET and not NOT MET), and the `single_sequence` refusal never being exercised. Checks the honest run passes first (§8.16), so on a real run it **aborts** while Phase 2 cannot pass. `--synthetic` builds a fabricated passing tree so the judge can be shown refusing at all (§8.13); that tree's numbers are typed, not measured, and the file says so. |

**What `C8`/`C9` can and cannot establish** — and this paragraph used to get it wrong, so
the correction is left visible rather than tidied away.

It said: the offline target alignment is synthetic, so the absolute numbers are not
threshold material, but what the run still establishes is **separation** — whether 040 can
tell a real binder from the same backbone with its residues shuffled.

**The second half was an assumption, it was never measured, and the run refuted it.** With
a synthetic alignment the target is not modelled at all (38.28 pLDDT, §4's
`single_sequence` figure), and per `8e4772a7` the interface can be no better than the
worse-modelled chain — so both arms sit on the same floor and the ordering is noise.
`iptm` came out 0.0900 native against 0.1700 scrambled.

Worse, §11.1 had already measured the cost of a synthetic a3m and this paragraph cited it:
`iptm` 0.120 with the alignment against 0.270 without. The number saying "synthetic
alignments can be worse than none" was quoted one sentence before the claim it undermines.

So what `C8`/`C9` establish offline is the **plumbing**: node 01b aligns, node 02 builds a
paired a3m, node 03 runs the multimer model and refuses `single_sequence`, node 04 slices
the binder's block out of the complex, node 05 reports. All of that is now demonstrated on
real deposited coordinates on a GPU. **Separation is not establishable offline**, and
§8.6 still stands: `iptm` is a number whatever went in, which is exactly why the negative
control is required and why it cannot be run against a floored target.

`C7` is the control that needs a real target MSA, which needs one fetch from
`api.colabfold.com`. That is outward-facing, so it is not something the script does on its
own: `--allow-egress` turns it on, and until someone turns it on §4's decision stays half
measured.

**This paragraph used to end with a false reassurance, and it was the load-bearing one.**
It said the binder is not an input to node 01b, so no designed sequence can be sent, and
that this was "structural rather than a promise". `design_inventory.json` carries
`binder_sequence` for every design and it is 01b's only input, so the designed sequences
are inputs. What actually kept them out of the payload was that `target_of()` returns
target-derived fields and `from_server()` reads `target['sequence']` — correct, and one
edit away from not being correct, in the only node that can open a socket.

It is now a check: `assert_no_designed_sequence()` runs immediately before the POST,
against the binder sequences read from the real inventory, and the case
`egress-refuses-a-designed-sequence` requires it to refuse by name before any socket
opens. Found while checking that claim rather than trusting it, immediately before turning
egress on for the first time.

And four standing checks that are not part of either gate — two audits and two probes:

| Piece | Role |
|---|---|
| `audit_coverage.py` | Asks which of node 04's columns no check and no fixture ever names. Written after `plddt_binder_in_complex` turned out to be one of them, and it found a second: `binder_length`, the column a reader judges every other number on a row against, travelling three hops from the CIF with nothing asserting it at the end. Output is a **list to justify, not a verdict**: a column either gets a check or gets an entry in `ASSERTED_INDIRECTLY` saying what covers it, so the answer is written down rather than left to whoever reads the diff. Word-boundary matching on purpose — `plddt_binder` must not count as covering `plddt_binder_in_complex`, which is the exact pair that slipped through. |
| `audit_ports.py` | Checks every node's declared `inputs`/`outputs` against the `./inputs/<name>` and `./outputs/<name>` paths its code actually mentions. Written after node 02 wrote three files and declared one, which `silva validate` cannot see because it checks that declarations are well formed, not that they match the code. Run-time-built names are **printed, not skipped** — a tool that quietly ignored what it could not parse would be §8.3's case. An undeclared write has to appear in `DELIBERATELY_UNDECLARED` with its reason, so the exception list cannot grow by accident. Takes a second and stages nothing; it is a second opinion, not a replacement for the suite. |
| `probe_msa_clamp.sh` + `report_msa_clamp.py` | The measurement §11.1 rests on: the same a3m under both `msa_mode` values, offline, asking whether `single_sequence` discards it. It does. The probe's own verdict says that **which arm scores higher means nothing** — the homologs are synthetic and the finding is the difference, not its sign. |
| `smoke_phase2.sh` | Walks the complex path once on the host interpreter with no GPU, printing what each node wrote. It decides nothing and asserts nothing; it exists so the fixtures written against the path are written against something that has actually run. It is also the thing that did *not* catch node 02's undeclared outputs, because it copies `n2/outputs/*` wholesale — which is the difference between a smoke test and a suite. |

Running and judging are separate files on purpose. A runner that also judged could only
report pass or fail, and when something failed there was nothing left to look at — which
is how 037's first suite went. Here a verdict can be re-taken, with a changed check,
against a run already on disk:

```
bash tests/run_fixtures.sh                       # stage, run, judge
python3 tests/check_fixtures.py tests/fixture-runs/latest --verbose
python3 tests/check_fixtures.py tests/fixture-runs/latest --no-falsify
bash tests/run_fixtures.sh --only rmsd-identity  # or --section scoring
```

### How a case says what it needs

Every CI entry carries a `harness` field: one space-separated `key=value` grammar for all
four sections, not one per section, because a harness that has to know which section a
case came from is a harness that can stage the wrong thing.

| Token | Meaning |
|---|---|
| `shape=` | a `make_designs.py` shape (default `compact`) |
| `n=` / `len=` | how many designs, and the binder length |
| `metrics=` | `node04` (default) runs **workflow-037's own node 04** to produce the real `design_metrics.json`; `none` withholds it |
| `mutate=` | a named edit applied to a staged file after it is written and before the next node reads it |
| `also=` | a second, independent tree in the same case, for a claim that needs two shapes |
| `stage=` | how far to run: `ingest`, `rerun`, `predict-dry`, `predict-dry-cplx`, `predict-timeout`, `predict-partial`, `full` |
| `mp=` | everything after it goes to `make_predictions.py` verbatim, so it comes last |

The harness never restates what the entry already says: parameters come from `params`, and
whether a case must fail comes from `expect_error`.

`design_metrics.json` is **not synthesised.** It is 037 node 04's output, the whole
`designed_chain` contract rests on what that node actually writes, and a stand-in would
agree with the spec instead of with 037. Negative cases mutate the real file.

### Two stand-in predictors, on PATH

Node 03 resolves `colabfold_batch` from `PATH` and that is deliberately not overridable by
an environment variable, so two cases put a stand-in of that name in the case's own `bin/`
and prepend it. One installs `trap '' TERM` and leaves a worker in the same process group;
the other fails for exactly one design and writes plausible output for the rest.
`nvidia-smi` is stood in the same way, because those cases are about the subprocess
contract rather than about device detection. Both stand-ins print what they are, into the
log the checker reads.

### `make_designs.py` — extended, not forked

It already built six shapes that vary **the design**: `compact`, `extended`, `helix`,
`broken`, `clash`, `swap`, at any length, with exact 3.8 Å Cα spacing. 040 needs shapes
that vary **the target** and **the residue names** instead, because that is what its
ingest node has to get right, so six were added to the same file:

| Shape | What it is | Which case needs it |
|---|---|---|
| `monomer` | the design chain alone, no target | `monomer-single-chain`, `monomer-on-complex-path` |
| `multichain` | one design, two target chains **A and C** — skipping the design's own B, so nothing passes by assuming the targets are the letters after it | `multichain-target` |
| `gapped` | 4 residues absent from the target's numbering, second segment moved 12 Å so the junction is not a peptide bond either | `gapped-target` |
| `renumbered` | target numbered from 3, where barnase starts in 1BRS | `target-numbering-from-3` |
| `nonstandard` | 9KK, CCS, SAR among ordinary residues: some X, still foldable | `nonstandard-residues`, the count |
| `allnonstandard` | every design residue modified: the sequence is entirely X | `nonstandard-residues`, the skip |

A `--manifest` flag writes `generation_manifest.json` carrying the target chain ids the
generator **actually used**. 037's own harness writes that file inline with
`target_chains: ["A"]`, which is right for the six original shapes and wrong for
`multichain` and `monomer`; the flag is the general form, and it means the harness stops
restating a fact the generator decides.

Nothing the original six shapes produce changed. That was verified rather than asserted:
all six were generated from the pre-change file and the post-change file at lengths 10, 30
and 50, three designs each, and diffed — **byte-identical, 18 of 18**.

**`design_metrics.json` is not synthesised.** It is `designed_chain_source`'s only source,
and inventing a file to carry it would be inventing the answer. The harness runs
**workflow-037's node 04** over the generated structures and uses what comes out, so
`resolved-chain-good-path` asserts a value the real producer really produced. The negative
cases then mutate that file: `named-chain-absent` rewrites `designed_chain` to a chain the
CIF does not contain, and `no-metrics-file` withholds it.

### `make_predictions.py` — the part that carries the weight

It emits, per case, a prediction directory and a `truth.json`. Three constructions, chosen
so that the answer does not depend on the generator being right:

| Shape | Construction | True `sc_rmsd_A` | Reported | Why this one |
|---|---|---|---|---|
| `identity` | the design backbone, copied | **0, by construction** | `0.0` | needs no Kabsch to know the answer |
| `rotated` | the design backbone under a rigid rotation and a large translation | **0, by construction** | `0.0005` | needs no Kabsch to know the answer, and it is the keystone test |
| `displaced:<d>` | a displacement field of RMS magnitude exactly *d*, projected orthogonal to every rigid motion, then rigidly moved | **d** | `1.9999` at *d* = 2 | calibrates magnitude |

#### Why `displaced` needs the projection, and how the generator proves it

A displacement with any component along a translation or a rotation is partly absorbed by
the superposition, so the true RMSD falls below *d* by an amount that depends on the
geometry — and then no fixture can state it.

With `P = Q + D`, both centred, the cross-covariance is `H = Qᵀ Q + Dᵀ Q`, and the optimal
rotation is the identity exactly when `H` is symmetric positive definite. `Qᵀ Q` always is.
The antisymmetric part of `Dᵀ Q` vanishes iff `Σᵢ (Qᵢ × Dᵢ) = 0`, which is precisely the
statement that `D` is orthogonal to every infinitesimal rotation. So the generator starts
from an alternating field, removes its mean, removes the least-squares rotation generator,
and only then scales the remainder to RMS *d*.

That is an argument, so it is also checked. `make_predictions.py` runs **its own Kabsch,
which node 04 never sees**, and refuses to write the case unless the construction measures
*d* to 1e-9 **and** the recovered rotation is the identity to 1e-9. If a geometry ever makes
`H` non-positive — *d* large against the structure's own extent — the generator fails loudly
rather than quietly handing node 04 an expected value that is wrong.

#### The reported numbers are not the constructed ones, and that is the format's floor

A PDB `ATOM` record carries three decimal places. Every coordinate is therefore rounded to
0.001 Å on the way out — about 0.0005 Å per axis — which puts a floor under the RMSD of
roughly 1e-4 Å. Measured on the 30-residue case:

| Shape | Constructed | As written to the PDB | Node 04 reports |
|---|---|---|---|
| `identity` | 0 | 2.06e-15 | `0.0` |
| `rotated` | 0 | 0.00050538 | `0.0005` |
| `displaced:2.0` | 2.0 | 1.99988314 | `1.9999` |

`identity` loses nothing because the lattice walk's coordinates are already whole
thousandths. `rotated` does, because rotating them lands between representable values.

Two consequences, both deliberate. `truth.json` records `sc_rmsd_A` **and**
`sc_rmsd_A_as_written`, so a check that wants better than 1e-3 compares against the file
rather than against the intention. And node 04 reports `sc_rmsd_A` to **four** decimal
places — one more than the data carries — because rounding to three would print the
keystone case as `0.001`, sitting exactly on its own tolerance.

None of which blunts the keystone: 0.0005 Å is five orders of magnitude below the
**259.98 Å** that the same two structures give when the superposition is skipped.

`identity` and `rotated` are the important two, and they are important because their
answer is independent of any superposition code. **A node 04 that forgets to superimpose
returns ~0 for `identity` and something enormous for `rotated`** — and that bug rejects
every good design while looking like a batch of bad designs, which is precisely how 029's
chain-order defect presented.

For `displaced:<d>`, the generator computes the truth with its **own** Kabsch and refuses
to emit the case if the measured value differs from `d` by more than 1e-6. That keeps the
case honest without pretending the number is free.

It also controls the scores JSON directly, so the per-residue `plddt` array, the `pae`
matrix blocks, and the presence or absence of `iptm` are all inputs to a case rather than
incidental.

### The scores-file shape is measured, not guessed

`workflow-026/sample_outputs/confidence_summary.json` holds a real ColabFold **1.6.1**
monomer run, 164 residues, five models. Measured from it:

- `plddt_per_residue` has length 164, exactly `chain_lengths[0]` — the array is
  per-residue and carries no chain boundaries.
- `pae` is 164×164, square and matching.
- `ptm` is present on all five models, 0.88–0.90.
- **`iptm` is absent.** So is `interface_pae_mean`. A monomer prediction has no interface
  quantity at all.

That last line is why §8.7 is a live hazard for Phase 1 and not a hypothetical:
029 reads `scores.get('iptm', 0.0)`, which on Phase 1's monomer-only path would report
**0.0 — a measured-looking bad interface — for every design in every run.** 026 does it
correctly, in one line: `iptm = float(data["iptm"]) if "iptm" in data else None`
(`026/03_analyze_confidence/script.py:86`). Copy 026, not 029.

Both of these were open when this plan was written, and both are now measured — see
[reference/](reference/) for the files and their provenance:

1. The **complex** scores file: captured. `plddt` is a flat `list[63]` spanning both
   chains, `pae` is `63×63`, `iptm` is present at 0.2. The predicted PDB put the target in
   chain A and the binder in chain B, so `TARGET:BINDER` makes the binder the **tail** of
   the array.
2. The **output filename prefix**: confirmed. A record named `mono_design_0` produced
   `mono_design_0_scores_rank_001_alphafold2_ptm_model_1_seed_000.json` and
   `mono_design_0_unrelaxed_rank_001_...pdb`. So the prefix is the record id exactly, and
   node 02's per-design filename flows straight through — which is what lets node 04 map
   output back to design by prefix rather than by listing order. Node 02 must still make
   ids filesystem-safe (`54bf21b6`).

One trap the capture exposed: the raw scores file and
`026/sample_outputs/confidence_summary.json` are **not the same shape**. The latter is
026's post-processed summary, with `plddt_per_residue`, `plddt_mean` and
`interface_pae_mean`. A parser written against those names fails on the real file. This is
`54dc7def` in miniature — it read the real package and found "several of the documented
guesses this workflow was built on were wrong." A fixture earns its place by measurement,
never by reputation.

## The experiments

Full detail, with params and expectations, is in `fixtures.json`. This is the map.

### Section `ingest` — node 01 and node 02, real and synthetic design CIFs

| id | What it catches | Pins |
|---|---|---|
| `resolved-chain-good-path` | `designed_chain_source == manifest-target-chains` on an ordinary input — that the **good path was taken**, not merely available | §8.2 |
| `reversed-chain-order` | the binder resolved by reading metrics, not by file order | #27 |
| `no-metrics-file` | absent `design_metrics.json` produces a stated fallback, not a silent guess | §8.2 |
| `monomer-single-chain` | `single-chain` accepted on the mono path and marked ineligible for the complex path | §5 |
| `named-chain-absent` | metrics naming a chain the CIF does not have is refused | §6 |
| `multichain-target` | all target chains recorded, in order, when the target is more than one chain | `53d1d460` |
| `gapped-target` | an internal numbering gap is measured and reported, so the fusion can be disclosed | §8.12 |
| `target-numbering-from-3` | a target whose numbering does not start at 1 maps by position, not by residue number | `ef74646e` |
| `nonstandard-residues` | `X` residues counted and reported; an all-`X` design skipped with a warning, not written as junk | `54bf21b6` |
| `mono-input-has-no-colon` | the `mono_` file contains no `:` | `d3d707ed`, inverted |
| `cplx-input-has-one-colon` | the `cplx_` file contains exactly one | same |
| `one-file-per-design` | N designs produce N single-record files and never a batch file | `818954e9` |
| `chain-order-recorded` | node 02 records the order node 04 will slice by | §8.1 |
| `rerun-over-populated-dir` | re-running is safe or refused, never half-overwritten | §8.11 |

### Section `predict` — node 03 under `--dry-run`

| id | What it catches | Pins |
|---|---|---|
| `argv-no-host-url` | `--host-url` never appears in argv | 026's unconditional default |
| `argv-model-type-mono` | `alphafold2_ptm` **and** `--msa-mode single_sequence` on the mono path | §6, §4 |
| `argv-model-type-cplx` | `alphafold2_multimer_v3` on the cplx path, still with no `--host-url` | 029 |
| `timeout-kills-process-group` | a child that ignores SIGTERM is still killed, because the predictor spawns workers that outlive the direct child | `755d4af2` |
| `per-design-failure-continues` | one failed prediction is recorded and the batch continues | §6 |

`--dry-run` is node 03's own flag, copied from `026/02_predict/script.py:37`. It resolves
every argv, writes the manifest and exits without starting the predictor or touching a
device — which is what makes the offline and model-type guarantees assertable on a machine
with no GPU. The flags *are* the guarantee, and they are decided in this node.

**What the node cannot assert about the network, and who does.** It can guarantee
`--host-url` is absent, and records `host_url_passed: false` in the manifest. It cannot
prove from inside its own process that no egress happened. That proof is the harness
running it under `docker run --network none`, which is how the offline claim was measured
in the first place — see [reference/](reference/). So `no_network_reached` is a check on
the *harness*, not on the node, and the node records the flags it would have needed.

### Section `scoring` — nodes 04 and 05, synthetic predictions

This is the core. Every case has an answer known before the node runs.

| id | What it catches | Pins |
|---|---|---|
| `rmsd-identity` | `sc_rmsd_A == 0` | — |
| **`rmsd-rotated-copy`** | **`sc_rmsd_A == 0` for a rotated, translated copy** — a missing superposition rejects every good design | keystone |
| `rmsd-known-displacement` | `sc_rmsd_A == d` for a construction whose truth is verified independently | — |
| `rmsd-length-mismatch` | a prediction of the wrong length is refused, not truncated and scored | §8.1 |
| `plddt-slice-binder-first` | the binder's pLDDT read from the head when the order is binder-first | §8.1 |
| **`plddt-slice-target-first`** | **the same, read from the tail when the order is target-first** — a node hardcoding 029's head-slice passes the previous case and fails this one | §8.1 |
| `plddt-length-mismatch` | `len(plddt) != n_target + n_binder` is refused | §8.1 |
| `missing-iptm-is-null` | a monomer's absent `iptm` becomes `null`, never 0.0 | §8.7 |
| `missing-plddt-is-null` | an absent `plddt` becomes `null` and the design fails on "not measured", not on an invented number — and this is the one that **gates** | §8.7 |
| `missing-pae-is-null` | an absent `pae` becomes `null`, never `inf` | §8.7 |
| `pae-both-blocks-averaged` | an asymmetric PAE matrix is averaged over **both** off-diagonal blocks | §7 |
| `plddt-target-recorded` | the target's pLDDT is recorded and never gates | `2359ffa4` |
| `merge-by-name-not-position` | a shuffled metrics file does not shift metrics onto the wrong design | `818954e9` |
| `no-score-file-is-failure` | a missing `rank_001` file is a recorded failure, not a zero | §8.7 |
| `cplx-returned-one-chain` | a complex prediction that came back single-chain fails rather than scoring | 026's bug |
| `failed-design-appears-in-report` | a design with no prediction is a row with a stated reason, not an omission | §8.5 |
| `metrics-are-columns` | every gating metric is a rendered column, read from the report's `DATA` payload and never from its prose | §8.4, `179003b9` |
| `source-shown-in-report` | `designed_chain_source` reaches the reader | §8.2 |
| `numeric-ordering-at-12` | `design_10` does not sit between `design_1` and `design_2` | #51 |
| `clash-sunk-at-12` | a design 037 flagged as clashing is **sunk to the bottom and not failed**, and the inter-chain distance behind the flag reaches the row and the report. `design_0` carries the clash, so numeric order puts it **first** and the sink has the whole table to travel; with `prediction=identity` it scores 0.0 A at 90.0 pLDDT and so passes both gating thresholds while its chains pass through the target — the synthetic twin of `design_4` at 0.2832 A / 96.97. The check refuses to pass if nothing is flagged, if the flagged design was last anyway, or if it does not still pass | §8.13, §8.1, `e8326b55` |
| `offline-report-keeps-provenance` | with the CDN unreachable, the provenance and biosafety block still renders | `cb418341` |
| `biosafety-tag-travels` | `passing_sequences.fasta` records carry the tag, with no `:` in it and no `;` banner | `7709809b` |
| `threshold-recorded-beside-value` | a reader can re-filter without re-running | §7 |

### Section `rejections` — every guard shown refusing, and one shown accepting

| id | What it catches |
|---|---|
| `threshold-nan` / `threshold-inf` | refused **by name**; neither is caught by a range check, because every comparison against `nan` is false (`55edd8fc`) |
| `threshold-non-numeric` | fails the same way every other bad parameter does (`975ab379`) |
| `num-models-non-integer` | a count read as a float: `float("2.5")` succeeds where `int("2.5")` raises, so the cast decides whether the typo is caught at all |
| `binder-too-short-for-rmsd` | fewer than 4 Cα makes the superposition exactly determined by its own inputs, so the RMSD is a *small* number without a meaning — it reads as an excellent design |
| `sequence-outside-alphabet` | a code 026 would refuse inside the predictor, refused here instead, before the GPU is allocated |
| `inventory-arrays-misaligned` | sequence and coordinate arrays of different lengths, which would shift every residue after the break |
| `threshold-negative` | refused |
| `monomer-on-complex-path` | refused, not scored against an absent target |
| `cplx-input-missing-colon` | refused at node 02, where it costs nothing, rather than at the predictor |
| `boundary-value-accepted` | a threshold exactly on its limit is **accepted** — so no guard can pass by refusing everything (`4b1a611a`, `b6b741e9`) |

Every parameter is refused at **node 01**. It is the only node guaranteed to run before
the GPU node, and a `nan` first noticed by node 05 has already cost the GPU its minutes.
Nodes 04 and 05 still parse their own thresholds with the same helper, so a node run
standalone is safe too — node 01 is the gate, not the only check.

Three of these entries asserted a message string before any node existed, and the built
node showed two of them were wrong about their own subject (§8.16, suspect the harness
first). They now carry a `measured` field saying so:

- `threshold-inf` expected the substring `inf`, which is in neither `1e400` nor "must be
  a finite number". The node now names the **parsed** value — "which parses as inf" —
  which is both better diagnostics and an assertion that can actually hold.
- `threshold-non-numeric` expected "whole number" for `min_plddt_binder`, which is a
  float; 037's helper says "a whole number" only for an `int` cast. The float path says
  "must be a number", and the `int` path got its own entry so both messages are pinned.

### Section `controls` — Tier 2, GPU

| id | Phase | Experiment | Must | Status |
|---|---|---|---|---|
| `C12` | 1 | **the positive control**: 037's idealised 60-residue helix carrying its `ALEKIAELKA` designed sequence, mono path | score well | **0.9272 Å, 95.05 — passes** |
| `C3` | 1 | the `C1` backbone with its sequence scrambled | score badly | 18.8308 Å, 44.94 — fails |
| `C4` | 1 | the `C1` backbone with a poly-alanine sequence | score badly | 49.0800 Å, **95.81** — fails on RMSD only |
| `C1` | 1 | 4ZQK: PD-1's own sequence on its own backbone, mono path | *was* "score well"; now a `single_sequence` diagnostic | 16.5096 Å, 49.33 |
| `C2` | 1 | 1BRS: barnase's own sequence on its own backbone, mono path, exercising its label numbering starting at 3 | *was* "score well"; now a `single_sequence` diagnostic | 11.5737 Å, 43.09 |
| `C5` | 1 | real archived 037 designs | record the numbers — this is 040's first honest ranking | **measured 2026-12-14, not reproducible from the repo.** 24 real RFD4 designs against the vendored PD-L1 target, both phases: 24 in, 20 pass, 16.7% rejected. Written up in [reference/real-batch-24design-5o45.md](reference/real-batch-24design-5o45.md); evidence `john@100.112.149.103:~/wf040-evidence/filter-rate-24design-5o45/` and `john@100.112.149.103:~/wf040-evidence/phase2-24design-5o45/`. The designs are still not committed, so the suite cannot re-run it and this is not scored as met |
| `C6` | 1 | a prediction killed at a short budget | the whole process tree dies and `nvidia-smi` shows the device freed | **met** — 2357 MiB held, killed at a 35 s budget, nothing surviving in a container that outlived the node, device back to 1 MiB |
| `C7` | 2 | **4ZQK complex, three ways**: `single_sequence`, target-only MSA, full MSA — reading `iptm`, `pae_interaction` and **both** chains' pLDDT each time | settle §4 by measurement; the §11.1 gate | arm 1 of 3 in hand, from `C1`/`C2` |
| `C8` | 2 | 1BRS barnase on barstar, native | good interface metrics | **run twice 2026-11-22; `NOT INTERPRETABLE`.** Real 3600-seq MSA lifted the target to 85.42, but the binder is native barnase at 38.55 and §4 gives the binder no alignment. Mis-specified: needs a **designed** binder |
| `C9` | 2 | the same backbone, binder sequence scrambled | bad interface metrics | **run twice; scored above the positive both times** (0.1700, then 0.2500). Reproducible, and a property of unaligned native barnase versus a scramble of it rather than of 040 |
| `C10` | 2 | a real `cplx_` input with its `:` stripped | come back one chain and be refused | **MET** 2026-11-22, `tests/run_c10.sh`. Measured: the two sequences are **silently fused into one 195-residue chain** and the predictor does not complain. **No `iptm` is reported**, which refutes the half of the rationale I had asserted rather than measured |
| `C11` | 2 | a real target carrying an internal gap, folded whole | both chains' pLDDT recorded; the whole-chain fold not degraded as `8e4772a7`'s trim was | **MET** from run 2, no extra compute. Barstar's real 2-residue gap at 63→66, fused and disclosed through three files, whole chain at **85.42** pLDDT against the trim's ~42 |

**`C12` was added after the first control run and it is the reason Phase 1 has a verdict
at all.** `C1`–`C4` between them cannot tell a mis-specified positive control apart from a
broken scorer: when the natives fail, both explanations fit. A designed positive in the
same run decides it. That it was missing from revision 1's plan is recorded as §8.4's
fifth instance, because "use a real experimentally validated complex" is the kind of
choice that passes review on its pedigree without anyone checking it against the
prediction mode two sections earlier.

`C7` is the experiment that earns its GPU time twice over: it is both the Phase 2 gate and
the calibration input for `pae_interaction`, and it is the reason `plddt_target` is a
first-class output rather than a diagnostic afterthought. `C1` and `C2` are now its
baseline arm rather than dead weight.

## Choosing a fixture

Same rule as 037, and it is the rule that matters most here:

> A fixture earns its place by **measurement**, never by reputation.

Every entry in `fixtures.json` carries an `evidence` string recording what was measured
and by what. Where 040 reuses an entry 037 already probed — 4ZQK, 1BRS, 12E8, 5O45 — the
evidence is **inherited from 037's `fixtures.json` rather than restated from memory**,
which is the same "don't re-derive an upstream fact" rule the workflow itself follows.

029's counter-example is why this is not pedantry: its README described its benchmark as
IL-7Rα and cited hotspots to a paper, when the file was the IL-2 receptor complex and the
hotspots were residue numbers from a different protein. They "passed validation because
they exist, not because they meant anything" (`11ddf044`). 040's controls set the
thresholds, so a mislabelled control miscalibrates the whole workflow.

## Scope

69 experiments, 61 distinct checks, all implemented, all invoked, none vacuous. Counted
from `fixtures.json` rather than carried forward: the `rejections` row below had been
stale at 11 since a case was added without this table being touched, which is the same
defect class as every other stale sentence here.

| Section | Cases | Phase 1 | Phase 2 | Blocked |
|---|---|---|---|---|
| `ingest` | 14 | 11 | 3 | — |
| `predict` | 7 | 5 | 2 | — |
| `scoring` | 23 | 15 | 8 | — |
| `rejections` | 12 | 9 | 3 | — |
| `controls` (GPU) | 12 | 7 | 5 | 1 |

So Phase 1's gate is 40 CI cases plus 7 GPU controls, and Phase 2 adds 16 CI cases and 5
controls. Nothing is blocked on the harness any more: the six generator shapes four
`ingest` cases were waiting on are built, and the one case the suite still cannot run is
`C5`, which needs real archived 037 designs that are not in this repo. `C5` has since been
**measured by hand** on 24 real designs — see
[reference/real-batch-24design-5o45.md](reference/real-batch-24design-5o45.md) — but a
measurement the suite cannot repeat is not a case the suite enforces, so it is not counted
as met.

Read these off `fixtures.json` rather than trusting the table — it had drifted by three
while the suite grew, which is the ordinary fate of a count kept by hand:

```
python3 -c 'import json; d = json.load(open("tests/fixtures.json"));
print({k: len(v) for k, v in d.items() if isinstance(v, list)})'
```

### Where it stands

All 57 CI cases run, on both paths. Measured on the host interpreter on 2026-12-24,
after `clash-sunk-at-12` landed:

| | |
|---|---|
| cases | **57 pass, 0 FAIL, 0 gap** of 57 |
| checks | 61 named, 61 implemented, 61 invoked |
| falsification | 59 broken by a corruption, 3 not in the tree and accounted for, **0 vacuous** |
| Gate A on the host | **met** |

One caveat on reading a host run: `sigterm_ignoring_child_killed` is the one check whose
claim is sampled live rather than read from a file — whether `/proc/<pid>` still exists
once node 03 has returned. It **failed once** on 2026-12-24 in a full run made while other
work was loading the same machine, and passed both alone and in a full run with the box
otherwise idle. Nothing in that run touched node 03. Treat a lone failure of that check
under load as a scheduling artefact and re-run it idle before believing it; every other
check in the suite reads an artifact and is not timing-dependent.
| Gate A **in the image** | **met on the current 57-case suite** — 56 pass, 0 FAIL, 1 gap of 57; 61 checks implemented, 61 named, 61 invoked; 59 broken by a corruption, 2 not in the tree and accounted for, **0 vacuous** — measured **2026-12-24 at commit `af07e726`** in `colabfold:2026_10_08` (`sha256:5729276005a6…`), 3813 s wall. `clash-sunk-at-12` passed and both its checks were falsified there. The one gap is `sigterm_ignoring_child_killed`, by design: the pid node 03 records is in the container's pid namespace and means nothing on this host, and the container's own exit would have ended the worker anyway, so the check refuses rather than passing for the wrong reason (§8.4); it is established by the host-interpreter run of the same case. **The in-image tally reads 2 not-in-the-tree where the host reads 3** for that same reason — the falsification tally counts only checks that had a passing invocation to corrupt, and in the image this one is a gap. Nothing about the check changed. The tree that ran was extracted from `git archive af07e726`, so it **is** the commit by construction, and was compared anyway: **65 files, zero differing**. That is 63 tracked under `workflow-040` plus the two workflow-037 files the harness executes — `make_designs.py` (`GENERATOR`) and `04-analyze/script.py` (`METRICS_NODE`). The previous fingerprint listed 64 and **omitted `04-analyze/script.py`**, the node that produces every `design_metrics.json` the suite reads; that omission is closed here. Evidence at `john@100.112.149.103:~/wf040-evidence/tier1-image-57case-af07e726/`. The commit recording this verdict sits one above `af07e726` and touches **only `.md` files**, so the fingerprint above will not reproduce against it byte for byte while every file the suite executes is unchanged — that is the one way the measured tree and `HEAD` differ, and it is stated here rather than left for a reader to discover by hashing. Note the run must be driven **from the host**, so the harness launches each node *into* the image; run inside the container it cannot see `docker` and correctly reports itself a dry run |
| Gate B Phase 1 | **met**, measured twice on the GPU, offline; `C6` met separately |
| Gate B Phase 1, falsified | 6 mutations, 6 refused — and that pass found 2 defects in the judge |
| Gate B Phase 2 | **met**, on `C13`/`C14`, run 3. `iptm` **0.8400 against 0.2700, margin +0.5700** (gating); `pae_interaction` 9.8550 against 23.4140. First Phase 2 control with **both chains above 70**: `plddt_target` 90.30, `plddt_binder_in_complex` **88.92**, which is the measurement this repo had never made, that a designed sequence folds unaided in a complex. Two limits printed by the judge itself: `C14` is an **easy** negative, its binder floored at 32.35, so part of the margin is a badly modelled chimera; and the gate shows direction and dynamic range, **not calibration**. Evidence `john@100.112.149.103:~/wf040-evidence/tier2-phase2-c13-met/` |
| Gate B Phase 2, runs 1–2 | **`NOT INTERPRETABLE`**, and correctly so. Run 2's real 3600-sequence alignment lifted `plddt_target` 38.28 → 85.42 as §4 predicted, but the **positive's binder** is floored at 38.55 (native barnase, given no alignment by §4's design), so the interface was capped. A verdict on the control, not on the scoring. Still `NOT INTERPRETABLE` under the narrowed floor, which is the regression that keeps the narrowing honest |
| Gate B Phase 2, falsified | **10 mutations refused against the REAL run 3 tree**, plus 1 exemption granted and disclosed. Run 3 is the first Phase 2 run to pass the judge, so the falsifier no longer aborts under §8.16 and the fabricated-tree limitation is retired. New mutations cover the narrowing's boundary: the positive's target floored, and the negative's target floored. The exemption arm (`permit()`) fails both if the judge refuses the exempt case and if it accepts it without disclosing the limit. Also still 10/10 against `--synthetic` |
| Gate B Phase 2, a defect it found | The first falsification of run 3 reported all 10 refused with reasons that were **fiction**: the new limits block printed `  - ` bullets and `reason()` quotes the first one, so every mutation was recorded as caught by the honest run's own floored negative. Refusals real, record false. Third time that seam produced a wrong record, and the first time it was a non-refusal using the reserved shape rather than a refusal avoiding it. §8.18 |
| Gate B Phase 3 | **not met, and its original definition is refuted.** `C13` is a crystallised, deposited, published binder and 040's two **gating** thresholds reject it (`sc_rmsd_A` 5.141 > 2.0; `plddt_binder` 74.4 < 80.0, so `passes: false`), while the two it refuses to gate on, `min_iptm` 0.5 and `max_pae_interaction` 10.0, classify **both** controls correctly. The obvious repair — a length-normalised `sc_rmsd_A`, which §7 had named as the suspect — was **fitted on 2026-12-14 across `C12` (60 res), 24 real designs (59–120) and `C13` (124), and it fails.** Admitting `C13` while rejecting `design_6` (3.2719 Å at 100 res, chains through the target) needs `f(124)/f(100) > 1.5713`; the largest of six normalisations reaches 1.5376. **Dominance closes it regardless of form:** `design_6` beats `C13` on *both* gating metrics at once (3.2719 vs 5.1410 Å; 75.71 vs 74.40), so every gate monotone in the pair admits the clash whenever it admits the binder. Calibrating these two is therefore not achievable, not merely unfinished — the ordering is wrong, and a threshold only moves a boundary. The target moves to `iptm`/`pae_interaction`, which classify every labelled point correctly, and the blocker becomes **labels, not compute**: `C13` is the only positive and `C14` is an easy negative, so fitting on them is §8.17. See [reference/real-batch-24design-5o45.md](reference/real-batch-24design-5o45.md). `C11` **met**; `C10` **met** |

**The five complex-path gaps are closed.** Every case in the suite now reaches the thing
it is about, which is the first run where that has been true. The five are listed under
"Known gaps" below with what each was waiting for and the four defects that came out of
making them run — including one that would have degraded every complex prediction to a
monomer, silently, on a real Silva run.

**The 54th case exists because a column had no check.** `plddt_binder_in_complex` is
rendered by node 05 and, until `binder-plddt-in-complex-is-the-binder`, was asserted by
nothing and appeared nowhere in `fixtures.json`. It is sliced out of the complex's pLDDT
array by the recorded chain order, so slicing the wrong block reports the *target's*
confidence as the binder's — 026's defect by another route, and a number that reads as
entirely ordinary (§8.6). The check re-slices the raw array itself rather than comparing a
fill value, and refuses a case whose two blocks are within 1.0 pLDDT of each other,
because a swapped slice passes that one.

Writing it turned up a second defect in node 04, which its own source had predicted. The
comment beside `METRICS_NULLED_ON_BAIL` reads "a metric added to COLUMNS and forgotten here
comes out null and unexplained" — and `plddt_binder_in_complex` had been added to `COLUMNS`
and forgotten there. On every Phase 1 run it came out `null` in the JSON with no reason
attached while the CSV omitted the column altogether, which is the §8.7 case and the way a
reader concludes a metric was measured and came back empty.

**Gate A is only satisfied in `colabfold:2026_10_08`**, which is the only run that
counts; the host figures above are a dry run and the suite says so in its own verdict. The suite prints `RUNNING IN colabfold:2026_10_08 -- this is the gate.` at the top
of that run, and a dry run says so instead, in its header, in `run.json` and in its
verdict.

The image run differs from the host run in one way it was built to differ in, and in one
consequence of that. The difference is **one gap rather than none**:
`sigterm_ignoring_child_killed` reports a gap in a container because a pid recorded inside
one means nothing on the host — the claim is established by the host run and the image run
says so rather than quietly passing (§8.4). The consequence is that the falsification
tally reads **2 not in the tree in the image against 3 on the host**: it counts only
checks that had a passing invocation to corrupt, and a check that gapped has none. Both
numbers describe the same check set; neither is a change to a check. Expect that pair of
differences and nothing else — any third difference between a host run and an image run is
a finding, not a quirk of the container.

**Gate A in the image now covers the complex path.** All five cases that had reported a
gap in every previous run — `cplx-input-has-one-colon`, `gapped-target`,
`argv-model-type-cplx`, `monomer-on-complex-path` and `cplx-input-missing-colon` — pass in
`colabfold:2026_10_08`. That is the first run in which the suite has had nothing left to
say it could not measure.

Two cases were added after the 53-case image run started,
`binder-plddt-in-complex-is-the-binder` and the `binder_length_measured` expectation on
`rmsd-identity`, bringing the suite **as it then stood** to 54 and the checks to 58. That
run was redone on the whole of it and Gate A was met on all 54, so the earlier figure was
superseded rather than patched. The suite has grown twice since — to 56, and now to 57 —
and each time the verdict was re-measured rather than carried forward; the current figures
are the ones in the table above, not the 54 in this paragraph.

Worth recording how close that went wrong. The 53-case run was very nearly reported as
covering 54: the trees on both machines hashed identically when checked, which looked like
confirmation. It was not — the run had started 31 minutes **before** the two cases were
rsynced, so an identical tree at check time said nothing about the tree at run time. What
caught it was the run's own case count disagreeing with the host's by one. The lesson is
narrow and worth keeping: **a hash proves what a file is now, not what a process read
earlier.** The evidence directory now stores the md5s next to the verdict, written in the
same step, so the two cannot drift apart again.

The count grew by eight — five while nodes 01–04 were written, one from running the GPU
controls, and two from the audits — and every one came from building or measuring rather
than from planning:

- `num-models-non-integer`, when the built node showed `threshold-non-numeric` was
  asserting a message for the wrong cast.
- `binder-too-short-for-rmsd`, `sequence-outside-alphabet` and
  `inventory-arrays-misaligned`, which are three guards node 02 needed and nothing else in
  the suite could be seen refusing (§8.13). One of them, `sequence-outside-alphabet`,
  **cannot be reached from any generator shape at all**, because node 01 maps every
  unrecognised residue to `X` and `X` is in the alphabet; it mutates the inventory, and
  its `measured` field says so.
- `missing-plddt-is-null`, the companion to `missing-iptm-is-null` and the one that
  matters more, because `plddt_binder` gates and `iptm` does not. A node defaulting it to
  0.0 fails the design and a node defaulting it to 100.0 passes it; both read as verdicts.
- `timeout-tail-falls-back-to-predictor-log`, from control `C6`, and the only case in the
  suite that exists because a **stand-in** was wrong rather than a node. The real
  predictor's stdout is block-buffered and a kill destroys it; `STANDIN_SIGTERM` flushes
  line by line, so `timeout_message_carries_output` was passing on output the real tool
  does not produce at that moment. There is now a second stand-in that reproduces the
  buffering, and the new case requires node 03's stdout capture to be genuinely zero
  bytes so it cannot drift into testing the ordinary path.
- `binder-plddt-in-complex-is-the-binder` and the `binder_length_measured` expectation,
  both from the audits rather than from a failure. Neither column was wrong; both were
  **unasserted**, which is the condition an audit can see and a passing suite cannot.

Where the built node's output differs from the constructed truth, a `measured` field says
by how much and why.

## Known gaps

### Closed: the complex path, measured

**These five were gaps in every run until 2026-11-21, and are now checks.** They are
recorded here rather than deleted, because what each one was waiting for, and what it
found when it finally ran, is the only reason to believe the check means anything.

| Case | What it was waiting for | What it found |
|---|---|---|
| `cplx-input-has-one-colon` | a `cplx_` file to count colons in | passes. One colon, halves of 20 and 10 residues |
| `gapped-target` → `fusion_disclosed` | a folded target, so a fusion could be disclosed | passes, and the check itself was wrong: see below |
| `argv-model-type-cplx` → `argv_includes` | a record asking for the multimer model | passes, and found the harness reading one argv per design where the complex path runs two |
| `monomer-on-complex-path` | the single-chain refusal to live somewhere reachable | passes. Node 01b refuses: a monomer declares no target chain, so there is nothing to align |
| `cplx-input-missing-colon` | an input that reaches node 03 missing its colon | passes, and moved node 03's guard from a per-design failure to a hard stop |
| `one-query-per-input-dir` → `one_query_per_input_dir` | nothing: written after the defect below was measured | passes. One predictor-readable file per staged directory, across both arms |

Four defects came out of making them run, and none of them was visible from reading the
code:

**Node 02 wrote three files and declared one.** `job.toml` listed `mono_*.fasta` and
`prediction_inputs.json` as its outputs while the node also wrote `cplx_*.fasta` and
`pairedmsa_*.a3m`. `silva validate` reported "6 job(s) ok", the smoke test passed, and
every complex would have degraded silently to monomer-only on a real run, because Silva
copies a node's *declared* outputs and nothing else. The suite caught it because its
harness reads those globs out of `job.toml` rather than carrying its own copy of the port
list — which is the one thing the harness docstring says that choice is for.

**`fusion_disclosed` passed on a key name.** It searched `prediction_inputs.json` for the
substring `fus`, and the payload carries a `fusion` key whether or not anything was fused.
It now counts the numbering gaps node 01 measured and requires each one's boundary
residues to appear in the disclosure. §8.4, again: a check that passes for the wrong
reason is worse than no check.

**The argv checks read one prediction per design.** `_argvs` was keyed on the design name,
and on the complex path node 03 runs each design twice — monomer through `alphafold2_ptm`,
complex through `alphafold2_multimer_v3`. One of the two silently replaced the other, so
whichever survived was the one every argv check then read, and `--model-type` would have
been compared against the wrong path's value depending only on manifest order. Keyed on
`design/mode` now, and `argv_includes` takes an optional `mode` so a flag whose correct
value differs by path can be asserted at all.

**A corrupt input was a per-design failure.** Node 03 recorded the missing colon against
that design and carried on, which is right for a predictor that fell over on one sequence
and wrong here: node 02 writes both files and reads them back before returning, so a
disagreement means something changed the tree after it ran, and nothing in node 03 can say
what else that touched. It is a hard stop now, and the per-design contract — 037's
measured lesson (`755d4af2`) — is untouched for actual prediction failures.

A fifth, smaller one: node 03's warning counted prediction records and called them
designs, so a design whose monomer was fine and whose complex was not read as
"1 of 2 design(s) have no usable prediction: design_0". Both counts are stated now.

**A sixth, and the suite did not find it — a real batch did.** Recorded here because where
a defect came from is part of what the suite's coverage claim is worth. Node 03 keyed its
scratch input directory on `design` alone, so both arms of one design shared
`./cf/<design>/in`: node 02 appends the mono record first, mono ran first and left its
fasta behind, and the cplx arm copied its a3m in beside it. `colabfold_batch` makes **one
query per file** in the directory it is handed (`colabfold/input.py:334`, read in the
image), so every complex invocation ran a second query over the designed binder's bare
fasta — which, having no alignment, goes to the MSA server under `mmseqs2_uniref_env`.

The comment directly above that line had claimed the opposite for as long as the line
existed: *"a directory with two designs in it is 026's conflation bug"*, and in the cplx
branch, *"the fasta is deliberately not copied in beside it"*. Both describe the intended
behaviour. Neither was checked, which is §8.13 — a guard that cannot be shown refusing is
not a guard — and the claim being in a comment rather than in a check is the whole reason
it survived.

Nothing caught it for three Phase 2 runs because ColabFold logs a per-query MSA failure
and *continues* (`colabfold/batch.py:1460-1462`), so the process exits 0 and the surviving
query still writes `rank_001`. Node 03's two success checks — returncode, then the
`rank_001` artifact — are both blind to a query that was skipped. §8.3, "exit codes see
nothing", firing on this node's own checks.

Measured in the retained predictor logs: five `Could not get MSA/templates for mono_C8` and
five for `mono_C9` in each of runs 1 and 2, and five each for `mono_C13` and `mono_C14` in
**run 3 — the run Gate B Phase 2 was declared on**. `Query 1/2` and `Query 2/2` each appear
30 times across the three runs against `Query 1/1` 18 times. The control numbers are
unaffected: the a3m query produced them and ran normally. What was wrong is that node 03
reported a two-query invocation as a one-query success. Corrected in
[`reference/tier2-phase2-controls.md`](reference/tier2-phase2-controls.md).

Fixed three ways, because the defect had three separate places it could have been caught:
the scratch path is keyed on design **and** mode; `assert_one_query()` refuses more than
one predictor-readable file before launching, under `--dry-run` too; and
`skipped_queries()` fails a design whose predictor log names a query it skipped. The first
makes it impossible, the second makes it visible in CI with no GPU, and the third would
catch any other route to the same end. Enforced by `one-query-per-input-dir` and falsified
by `share-input-dir-between-arms`, which restores exactly the shared directory.

One thing this does **not** fix: node 03's `job.toml` still declares no `[network]`
section, so the offline guarantee in its own `description` rests on every harness pinning
it with `docker run --network none` rather than on the platform. Under Silva it gets
whatever network the container ambiently has. An `egress = "none"` counterpart to 01b's
`egress = "optional"` is the obvious addition and is deliberately **not** made yet: this
silva build has no `validate` subcommand to check the value against, and shipping an
unrecognised key to assert a security property would be asserting rather than measuring.
Stated in the manifest's own comment so it is a known gap rather than a silence.

### One claim each run cannot make

`timeout-kills-process-group` → `sigterm_ignoring_child_killed` passes on the host and
reports `GAP` **in the image**, which is why the two runs are not interchangeable.

The worker records its own pid and the harness looks for `/proc/<pid>` afterwards. Inside
a container that number belongs to the container's own pid namespace, so looking for it on
the host finds nothing whatever node 03 did — and the check would have passed for exactly
the reason §8.4 calls worse than no check. Probing from inside the container answers a
different question, because the container's exit ends the worker regardless. So the
harness records whether it could observe anything, and the check says so.

The claim is established by the host run. Everything else is established by the image run.
Both are needed and neither subsumes the other; the gate is the image run plus this one
line.

Seven other Phase 2 `scoring` cases pass for a different reason: node 04 slices from the
recorded `chain_order` rather than from an assumption, and reads `iptm` and
`pae_interaction` whenever they are present. Those ran green through the whole of Phase 1,
over predictions `make_predictions.py` built to carry interface metrics. They are
evidence about node 04's arithmetic and not about the complex path, which is why they
were never counted as Phase 2 being partly done.

### Carried forward as blocked

Each is a build task, not an excuse — listed here so none of them becomes a silent
omission.

**Needs a measurement before the case can exist:**

- ~~The complex scores-file shape is unmeasured.~~ **Done.** Both the monomer and the
  complex scores files are captured in [reference/](reference/), measured on the GPU host
  with `--network none`. `iptm` is absent from the monomer file and present at 0.2 in the
  complex one; neither carries a chain boundary. The working target-only-MSA a3m is
  captured there too, which closed §11.1.
- **`C11` needs a target with a measured internal gap.** 029 records chain D of 2B5I
  carrying a 38-residue gap whose ends are 33.9 Å apart (`11ddf044`), which is a starting
  point — but it must be re-probed rather than taken from a commit message, which is the
  rule in "Choosing a fixture" above.

**Needs inputs that are not in the repo:**

- **`C5` has no inputs in the repo, and has been measured outside it.** 037's archived GPU
  designs are not committed. It was the most valuable missing case in the suite — `C12`
  establishes that the scorer works on a designed sequence, and `C5` is the only thing
  that would say how it ranks designs that were not built to be easy — so it was run by
  hand on 2026-12-14: 24 RFD4 designs regenerated against the vendored PD-L1 target and
  put through both phases. The numbers, and the three findings they produced, are in
  [reference/real-batch-24design-5o45.md](reference/real-batch-24design-5o45.md).

  That does not close the case. The 24 designs are still not committed, so nothing in CI
  or on the GPU host re-runs it and no fixture enforces its result. Closing it means
  committing a few CIFs plus their `design_metrics.json`, or regenerating them from the
  recorded seed (`1040`, RFD4-Proteina 0.0.3, revision `a06e2509`) and pinning the
  expectation.

  The sample now committed in [../input_files/](../input_files/) does **not** satisfy
  this. Those four structures come from `make_designs.py`, so they carry one repeated
  design cycle at four lengths; they make the workflow runnable without 037, which is a
  different claim from ranking designs nobody built to be easy. `C5` stays open until
  real designs land in the repo.

~~**Run by hand, not yet run:** `C6`.~~ **Done**, and it found a node 03 defect plus two
defects in its own judge. See [reference/tier2-phase1-controls.md](reference/tier2-phase1-controls.md).

**Needs a generator shape `make_designs.py` does not have:**

~~Four `ingest` cases carry a `needs` field.~~ **Done**, extended in 037's tree in place so
both workflows' suites get the shapes. No entry carries `needs` any more.

## What building the nodes found

Kept here because a suite that never caught anything is not evidence that the code is
right — it is evidence that nothing was asked of it.

**`rmsd-length-mismatch` caught a real defect in node 04.** The node compared the
prediction against node 02's *declaration*, which agreed, and never against the design it
is supposed to be a refolding of. So `zip()` silently truncated to the shorter array: a
32-residue prediction scored against a 30-residue design came out at **`sc_rmsd_A` = 0.0,
reported as PASSING**. Every other check in the node passed. The fix is a second, separate
assertion against the designed length, and the case's `measured` field records the
sequence of events.

That is the whole argument for the case, and it is worth noticing that the case was
written before node 04 existed and the defect was not one anybody predicted — the fixture
specified an outcome, and the outcome is what caught it.

**Two fixtures were wrong about their own subject** (`threshold-inf`,
`threshold-non-numeric`), and the built node is what showed it. Details above, in the
`rejections` section.

**One guard turned out to be unreachable from the generator** (`sequence-outside-alphabet`),
because node 01 maps every unrecognised residue to `X` and `X` is in the alphabet. The
case mutates the inventory instead, which is a less tidy fixture and a more honest one.

**The reported RMSD is not the constructed RMSD**, and that is the PDB format's three
decimal places rather than an inaccuracy. It changed how node 04 rounds. Details above,
under `make_predictions.py`.

## What running the Tier 1 suite found

**`no-score-file-is-failure` caught a second real defect in node 04.** §8.7 says a metric
that could not be computed is `null` with a recorded reason, because a null with no reason
cannot be told apart from a null nobody noticed. `score_one()` returns early in four cases,
and only one of them filled `null_reasons`. So a design whose prediction came back with no
`rank_001` scores file was reported with a blank `plddt_binder` and **nothing beside it** —
exactly the state the section forbids, arrived at through a different door. All four early
returns now go through one `bail()` that writes the row's cause into every metric, so a
branch added later cannot forget. Three of the four were unreachable from any fixture; the
one that was reachable is what found them.

**The case was itself wrong twice before it could find that.** It asked for a reason naming
`no_score_file`, a snake_case token no node in this repo writes, and the harness was
marking the design failed in the manifest — so node 04 was *reading a verdict* rather than
reaching one, and would have passed while noticing nothing. `make_predictions.py` now
records the prediction as `ok` and simply writes no scores file, which is the only version
of this case node 04 has to solve. §8.16, twice over, on one fixture.

**The first stand-in predictor was unfair, and the unfairness was worth writing down.** It
put its worker behind `setsid`, the worker survived the process-group kill, and the case
failed — correctly, because a process-group kill cannot reach a process that has left the
group. That is a real limit of 037's fix rather than a defect in it, and catching it would
mean walking `/proc` or a cgroup, neither of which 037 did or claimed. The stand-in now
reproduces what 037 actually measured; the limit is stated in `validation_pipeline.md` §6
instead of being hidden behind a stand-in nothing could pass.

**One check came out vacuous on the first falsification pass**, and one corruption was a
no-op. `mono_record_count` could not be broken, because the only corruption that changed a
record count merged several files and the case it runs on has one design; it now has a
corruption that appends a second record to a single file. And `blank-node-log` emptied the
`.log` files beside the tree while the checker reads stdout from `run.json`, so two
log-reading checks were being credited to deleting an artifact instead. Both are the
falsification pass doing its job on the suite rather than on the nodes.

**Four of the five harness strings were wrong when first written**, in ways that made cases
test less than they claimed: two lost the `make_predictions.py` options that created the
failure they were about, one withheld nothing where the case needed the fallback path, and
one ran two nodes where the check needed five. Every one of them showed up as a `FAIL` on
the first full run. The lesson is the one already in §8.16 and it keeps arriving: the
harness is the least-reviewed code in the repo and the most likely thing to be wrong.

## What running the Tier 2 controls found

Tier 1 found defects in nodes and in the harness. Tier 2 found defects in the *plan*,
which is the only tier that can.

**The pipeline is correct on the input class it is for.** `C12`, a designed sequence on an
idealised backbone, went through ingest, input construction, a real offline GPU
prediction, superposition, filtering and the report, and came out at **0.9272 Å and 95.05
pLDDT** — the one design exported, carrying its `UNSCREENED` tag with the thresholds
printed beside the values. Node 04's numbers matched the predictor's own log to the digit
(49.3→49.33, 43.1→43.09, 45→44.94, 95.8→95.81), which independently confirms the pLDDT
slicing and the parsing.

**The positive controls in revision 1's plan were the wrong controls.** Native complexes
predicted at `single_sequence` score 49.33 and 43.09 pLDDT, because §4 chose that mode for
designed binders and a native immunoglobulin domain is the opposite case. The plan asked
for the most defensible-sounding control available and nobody carried it back five
sections to check it against the prediction mode. Recorded as §8.4's fifth instance;
`C1`/`C2` are now diagnostics and the `single_sequence` baseline for §4's Phase 2 arms.

**`plddt_binder` cannot gate alone.** `C4`, 115 alanines, scores **95.81** — above the
real design's 95.05, and past the 80.0 threshold. Only `sc_rmsd_A` rejects it, at 49 Å.
This is §8.6 in a sharper form than the class was written for: the metric computable on
garbage does not look ordinary on garbage, it looks *excellent*, and it is a gating
metric. `plddt_binder` may reject a design, never admit one.

**The Gate B judge could lose its own verdict.** `report_controls.py` raised a `KeyError`
on a provenance field one control did not carry, after the results table and before the
verdict line — so a control run's `VERDICT.txt` is a file that reads like a complete
report and contains no verdict at all. Then the fix had the same defect inverted: a
*deleted* provenance record produced no row and passed, while a *partial* one was
correctly refused. Both found by `falsify_controls.sh`, neither visible by reading the
code, and both now §8.3 instances.

**4ZQK chain B has an 8-residue internal gap.** Probing before choosing, per §8.14, moved
the binder to chain A. Had it not, the positive control would have failed for a reason
unrelated to the score — and given that the natives failed anyway, the gap would have been
a second wrong explanation sitting underneath the first.

## What this suite does not establish

Stating this plainly is part of the suite, for the same reason 037 states its own limits
(`5a2d9b3f`): reading the control set as proof of more than it shows would be the most
expensive mistake available here.

- **It does not establish that a passing design binds.** There is no experimental binding
  data anywhere in this repo. Everything here is in silico, and a design that passes every
  threshold is a better hypothesis, not a result.
- **The positive control is a synthetic idealised helix, which is the easiest designed
  positive there is.** `C12` is a textbook backbone carrying a repeating designed
  sequence. It establishes that the scorer is not broken; it does not establish that the
  scorer discriminates among *real* designs, which is `C5`. The native complexes that
  were supposed to do this job cannot: predicted at `single_sequence` they fail for a
  reason unrelated to the score (finding 2). `C5` has since been measured outside the
  suite on 24 real designs, and the answer is that **the gating pair does not
  discriminate**: it ships `design_4` at 0.2832 Å and 96.97 pLDDT with its chains passing
  through the target, and `plddt_binder` rejects nothing `sc_rmsd_A` does not already
  reject. See [reference/real-batch-24design-5o45.md](reference/real-batch-24design-5o45.md).
- **The negative controls are scrambles, and a scramble is an easy negative.** The hard
  case is a design that looks fine and does not bind, and nothing in this repo can produce
  one without wet-lab data. So the suite can catch a scorer that is broken or merely
  generous; it cannot measure how well a working scorer ranks real candidates.
- **Five models, one seed, and a two-run variance figure that is not a distribution.**
  Repeating the whole Phase 1 control set gave `sc_rmsd_A` within ~0.03 Å and
  `plddt_binder` within ~0.04 — enough to say a 2 Å threshold is not being decided by
  noise, and not enough to be called variance. Nothing here varies the seed or the model
  set. 029 recorded all five AF2 models agreeing on one native complex (iPTM 0.850–0.857);
  nothing establishes that designs behave as tidily, and 037 found its own seed
  reproducibility was empirical rather than guaranteed, since `torch_deterministic` is
  left false upstream (`11bb5149`).
- **A passing `plddt_binder` means very little on its own.** Measured: 115 alanines
  score 95.81, above the real design. `sc_rmsd_A` is doing the discriminating, and any
  future metric added to the gate has to be shown to survive the poly-alanine control
  before it is trusted (§8.6).
- **Nothing here tests 037.** 040 consumes 037's output and `validation_pipeline.md` §10
  requires no changes to it. If 037 changes its contract, this suite notices only through
  the `ingest` section's fixtures.
