# Gate B — the correctness controls

**Nothing here has been run.** This file is the pre-registration. Each control below states
what will be measured and what each verdict would mean, written before any of them has
produced a number, so that an unwelcome result cannot be quietly reinterpreted as a pass.

The controls themselves are specified in
[`../../antibody_triage_pipeline.md § Verification plan`](../../antibody_triage_pipeline.md)
in increasing strength, and keyed to the entries in [`../fixtures.json`](../fixtures.json).

When a control runs, its section here gains:

- the numbers, every one of them, including the ones that are inconvenient;
- the version of every tool that produced them, and the host;
- the verdict — `MET`, `NOT MET`, or `NOT INTERPRETABLE`;
- and, where the verdict is not `MET`, whether the fault is in the workflow or **in the
  control**. 040 had to downgrade two native-protein positives to diagnostics after
  measuring them, and then make the same mistake again on the other chain. A control that
  cannot distinguish a broken workflow from a broken control establishes nothing, and saying
  so is the finding.

Nothing in this file is deleted or reworded when it turns out wrong. Outcomes are appended
under the claim they bear on.

## Status

| control | what it measures | verdict |
|---|---|---|
| `H1` | promb's documented VH returns `0.7142857142857143` | not run |
| `H2` | published IMGT boundaries on known VH/VL | not run, blocked |
| `H3` | every guard shown refusing, three shown accepting | not run |
| `M1` | CDR-H3 RMSD near the published 2.81 Å | not run, blocked |
| `D1` | CDR-vicinity PSH against CST 123.30 ± 16.60 | not run, blocked |
| `D2` | therapeutic vs liability-loaded variant separate | not run, blocked |
| `D3` | no degenerate construct comes out green | not run |
| `D4` | flag-direction agreement with the TAP web server | not run, blocked |
| `R1` | a panel survives one unnumberable clone | not run |

## What is blocked, and on what

- **`H2`** — antibodies whose IMGT CDR boundaries are published per residue, with a citable
  source for each.
- **`M1`** — solved Fv structures. Either a few coordinate files committed here with their
  provenance, or an explicit decision to fetch them on the control host.
- **`D1`, `D2`** — a clinical-stage antibody panel. The plan is to derive one from the TAP
  paper's own clinical-stage set together with Thera-SAbDab, recording each sequence's
  provenance as fixture evidence. If the paper's exact set turns out not to be recoverable,
  `D1` stays open and this file says so rather than substituting a panel that happens to be
  available and calling it the same thing.
- **`D4`** — published TAP web-server output for specific antibodies. The server is not
  scriptable from here and its output cannot be derived from the paper, so this needs output
  someone has already published or run.

## The pre-registered claim for `D1`

Stated here in full because it is the gate that decides what workflow-039 is.

Node 03 computes CDR-vicinity PSH from whole-residue relative solvent accessibility,
normalised against the Tien et al. theoretical maxima. TAP computes it from **side-chain**
relative accessibility normalised against Yang, Zhu and Blundell. That is a documented
deviation and its magnitude has never been measured.

The published reference is a mean PSH of **123.30 ± 16.60** over 137 clinical-stage
therapeutic models.

- **`MET`** — the panel mean sits within 1 SD of 123.30. The offset is recorded and the
  Table 2 bands ship as flags.
- **`NOT MET`** — the panel mean sits beyond 3 SD. The bands do **not** ship: node 03 reports
  the metrics as numbers, the README says why, and workflow-039 merges as a reporter rather
  than as a gate. The thresholds are not adjusted until they agree; a threshold tuned to make
  its own control pass is not a threshold.
- **`NOT INTERPRETABLE`** — fewer clones than can estimate a mean against a 16.60 SD. **This
  is the expected result on the bundled two-clone panel**, and it is a verdict on the control,
  not on node 03.

A verdict of `MET` on a panel smaller than the one the control calls for is not available.
