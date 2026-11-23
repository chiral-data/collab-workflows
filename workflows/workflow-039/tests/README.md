# workflow-039 test suite — plan and merge gate

**Status: the `unit` section runs. Nothing else does.** `fixtures.json` beside this file holds
49 cases and names 43 checks, of which the 13 host-tier checks are implemented in
`unit_checks.py` and the other 30 are not. Every expectation still carries `"status": "open"`,
because the harness that stages a tree and judges it does not exist yet. This document and
that file are the **acceptance criteria** for workflow-039; the defect classes in
[`antibody_triage_pipeline.md`](../antibody_triage_pipeline.md) are what they are derived
from, and its *Verification plan* is where the Gate B controls are pre-registered.

## Why this exists

Nothing in workflow-039 has ever been run. Seven nodes, 2,400 lines of Python, and the only
test was a flat script of 95 assertions that passed, and that **share every assumption
with the code they test**. They build residues in memory and call node 03's own functions on
them. Not one of them would notice a wrong file format, a mis-staged input, or a model whose
residues were renumbered on the way in.

Two things are already known to be wrong, and both were found in minutes by reading rather
than running, which is the argument for this suite in one line:

- **The models directory was declared in a shape that stages nothing — now fixed.** Pointing
  workflow-040's `audit_ports.py` at this workflow reported three problems that turned out to
  be one: node 02 wrote `./outputs/models` while declaring only `models/*.pdb`, and nodes 03
  and 07 declared `models/*.pdb` as an **input**. 038 measured that Silva matches an inputs
  entry by basename, so a subdirectory glob matches nothing and the directory is never staged;
  it lost a whole alignment directory to that exact declaration and the run went green. All
  three now declare the bare directory `models`, which is 038's fix, and `audit_ports.py`
  enforces it — the auditor gained a `BASENAME TRAP` check so the shape cannot come back
  (§D7).

- **Two nodes blamed the wrong thing for a missing model — now fixed.** Tracing what the port
  defect would have done found a second one. Node 03 recorded `"no model from node 02"` for
  both reasons a model can be absent, so a staging failure was reported as node 02's fault, on
  every clone at once. Node 07 was worse: its "the 3D viewer will be empty" warning was guarded
  by `glob.glob("./inputs/models/*.pdb")`, so it could fire only when models *were* present and
  none matched a shortlisted clone — the benign case — and in the case that mattered, no models
  staged at all, the glob was empty, nothing was warned, and the report rendered complete with
  an empty viewer (§D1, §D3).

  Both now classify the state and report which one it is: node 03 distinguishes `not-staged`
  from `staged` and records it in `developability.json`; node 07 distinguishes four states and
  carries the sentence into the page, so the report says *why* the viewer is empty rather than
  one sentence that fits every cause. `unit_missing_models_is_diagnosed` enforces it — 17
  checks over all six states, including the regression directly: the three causes of an empty
  viewer must have three different names and three different sentences.
- **Five flags have two sets of names.** `developability.csv` declares `flag_psh`,
  `flag_ppc`, `flag_pnc`; `flags.csv`, node 06 and node 07 all use
  `flag_psh_cdr_vicinity` and friends. Both files are internally consistent, nothing is
  silently empty, and nothing reads the short names at all — which is the problem (§D10).

Neither moves an exit code. Neither would ever be caught by a unit test. That is the defect
class this suite is for.

## Why this suite cannot stop where 037's did

037 says in writing that it tests the plumbing and not the science:

> Passing means the pipeline does not silently corrupt, drop, mislabel or misnumber its
> input, and that its geometry flags fire where they should. It does not mean a design is
> good. (`5a2d9b3f`)

040 already argued that this was the honest claim for a generator and could not be the
standard for a scorer. **039 is one step further out than either.** 040's `sc_rmsd_A` is
defined by geometry: it is right or it is wrong, and a control can settle it. 039's PSH is a
**reimplementation of someone else's published number**, carrying a deviation that is
documented and has never been measured — we normalise whole-residue relative ASA against
Tien et al., TAP normalises side-chain relative ASA against Yang, Zhu and Blundell.

So a 039 that passes every plumbing check and has the exposure reference wrong flags the
wrong clones on every run, forever, and every flag looks entirely ordinary. A reviewer
reading the report cannot tell. The clone that gets dropped does not come back to complain.

One thing is easier here than in 038 or 040: **039 is CPU-only.** Their strongest tier needs
a GPU and is run by hand; ours needs a container and a few minutes. 039's gate can be
stronger than either of theirs, and there is no excuse available for it not being.

## The three tiers

### Tier 1 — host. Stdlib only, deterministic, runs on every change.

The node logic that needs no input file: border tables, motif scanning, the charge table,
the [1,2] normalisation, pair sums on a hand-built geometry, every Table 2 boundary, the
ranking order. These are the original 95 checks, moved under the suite as `unit_checks.py`,
plus the 17 that a fix in this suite's own history added — 112 in 12 units.

A Tier 1 run **is not the gate** and says so in its own banner.

```sh
python3 -I tests/audit_ports.py             # declared ports vs what the code touches
python3 -I tests/audit_coverage.py          # output columns no check names
python3 -I tests/unit_checks.py             # print the table
python3 -I tests/unit_checks.py out.json    # also write {unit: {status, detail}}
python3 -I tests/plan.py checks             # every check name fixtures.json expects
python3 -I tests/plan.py needs              # every case, and what it is waiting for
```

### Tier 2 — the image, `--network none`. This is Gate A.

All seven nodes staged and run over real panels and over synthetic models, judged from the
tree they leave on disk. Nodes 03, 06 and 07 are reached without the modeller the same way
040 reached its nodes 04–05 without a GPU: they read structured output, not a predictor, so
a hand-built model exercises them exactly as a real one does, and deterministically.

The image is the gate rather than a convenience. Every metric in node 03 goes through
biotite's SASA, and a different biotite is a different number.

### Tier 3 — the controls. This is Gate B.

The controls that can falsify the triage rather than the plumbing. Still CPU, still offline,
but they need reference data this repo does not have: clinical-stage antibody sequences,
solved Fv structures, and published TAP web-server output. Pre-registered in the design doc,
measured into [`reference/gate-b-controls.md`](reference/gate-b-controls.md).

## Merge gate

### Gate A — Tier 1 and Tier 2, mechanical, every run

1. **Zero `FAIL`.** As in 037 and 038, known gaps carry `"status": "open"`, report as `GAP`,
   and do not fail the run.
2. **Every `GAP` is listed under "Known gaps" below**, with what it is and why it is not
   fixed. An unlisted gap is a fail.
3. **Every check demonstrated non-vacuous — mechanically, every run.** `check_fixtures.py`
   reads a tree on disk and nothing else, so corrupting that tree suppresses the behaviour a
   check asserts. After judging, it copies each case's tree once per corruption, applies one
   edit a plausibly-wrong node would have produced, and re-runs every check that passed. A
   check that no corruption can break is reported `VACUOUS` and **fails the gate**. Claims
   that live in no artifact — exit codes, the container's `--network none` — are named in
   `NOT_IN_THE_TREE` with what does falsify each, so "nothing broke it" cannot quietly mean
   two different things. This is not ceremony: 037 shipped four checks that passed for the
   wrong reason, and a check that passes vacuously is worse than no check because it is also
   evidence (§D4).
4. **Docs updated in the same commit** as the behaviour they describe (§D9, `CLAUDE.md`).

Items 1–3 are enforced by the suite and printed at the end of every run. Items 1 and 3 also
decide its exit code. A run that was not in the image prints `NOT THE GATE` and why.

The corruptions, each the shape of a defect this workflow could actually have:

| corruption | must break |
|---|---|
| shift one CDR boundary by a position in `annotations.json` | anchor derivation, CDR-vicinity membership |
| relabel which chain is heavy in `panel_manifest.json` | SFvCSP. If *nothing* breaks, the sign convention is untested, and that is the finding |
| move one atom across the 7.5 % exposure line | PSH, PPC, PNC |
| renumber a model's residues | the sequence-index join (§D3) |
| delete one `liabilities.csv` row | the exposed-liability ranking key |
| round `peptide_content` to 2 dp | the humanness column and the rank tiebreak |

### Gate B — Tier 3, per control

Pre-registered in increasing strength in
[`antibody_triage_pipeline.md § Verification plan`](../antibody_triage_pipeline.md), in 038's
form: the gate keeps its original wording and the measured outcome is appended **in bold**
underneath it. Nothing is deleted or reworded if the answer is unwelcome — that is the point
of writing it down first.

| | control | verdict |
|---|---|---|
| `H1` | promb's documented VH returns `0.7142857142857143` | **not run** |
| `H2` | known VH/VL get their published IMGT boundaries | **not run** — blocked on per-residue published boundaries |
| `H3` | every guard shown refusing, three shown accepting | **not run** |
| `M1` | CDR-H3 RMSD near ImmuneBuilder's published 2.81 Å | **not run** — blocked on solved structures not in this repo |
| `D1` | CDR-vicinity PSH against the CST mean 123.30 ± 16.60 | **not run** — blocked on a clinical-stage panel |
| `D2` | a therapeutic and a liability-loaded variant separate | **not run** — blocked on the same panel |
| `D3` | no degenerate construct comes out green on any metric | **not run** |
| `D4` | flag-direction agreement with the TAP web server | **not run** — blocked on published server output |
| `R1` | a panel survives one unnumberable clone, end to end | **not run** |

Three things about this table are deliberate:

- **`D1` is the one that decides what 039 is.** If the panel PSH mean sits far from the
  published CST distribution, the Table 2 thresholds do not transfer, and the honest
  response is to **remove the bands and ship 039 as a reporter** — metrics as numbers, not
  verdicts. Not to adjust the thresholds until they agree. Failing Gate B while passing Gate
  A is a coherent, shippable outcome; shipping bands on an uncalibrated metric is not.
- **`NOT INTERPRETABLE` is a distinct verdict from `NOT MET`**, as it is in 040. It is the
  *expected* first result for `D1`: the bundled panel has two clones, and two antibodies
  cannot estimate a mean against a 16.60 SD. That is a verdict on the control, not on node
  03, and saying so in advance is what stops it being read as a pass.
- **The judge must itself be shown refusing.** `falsify_controls.sh` mutates one measured
  number at a time and requires `NOT MET` each time. 040 ran six and got six refusals, and
  that pass found two defects in the judge (§D13).

## Harness

Four files, and the split is the design:

| | |
|---|---|
| `fixtures.json` | what each case is, what it needs, and what must come out of it |
| `plan.py` | turns `fixtures.json` into a TSV run plan, so no driver holds a second copy of the case list. A case added to `fixtures.json` is run by the driver with no change to the driver. **Built** |
| `unit_checks.py` | the `unit` section: 112 checks in 12 units, reporting `{unit: {status, detail}}` so a failure lands in the same table as everything else. **Built** |
| `probe_panel.py` | measures a panel CSV or FASTA with its own reader. **Built** |
| `probe_model.py` | measures a PDB off the fixed columns, with its own distance arithmetic. **Built** |
| `audit_ports.py` | every node's declared ports against the paths its code touches, plus 038's basename trap. Ported from 040. **Built, and clean** |
| `audit_coverage.py` | every column of `developability.csv`, `flags.csv` and `ranked_panel.csv` that no check and no fixture names. Ported from 040. **Built; 42 columns still to justify** |
| `run_fixtures.sh` | does the work and decides nothing. Stages a tree per case, runs each node, leaves its inputs, outputs, log and exit code on disk |
| `check_fixtures.py` | reads that tree and judges it. Re-runnable over a finished run without paying for the run again |

Running and judging are separate files for the reason 037 recorded: a runner that also judged
could only report pass or fail, and when a case failed there was nothing left to look at.

Output globs are read **out of each node's own `job.toml`** rather than restated here. A
harness carrying its own copy of the port list would keep passing after `job.toml` changed,
which is the shape of defect this suite exists to catch (§D7).

Every node runs in the image with `--network none`. Each node's exit code goes to
`<tag>.rc` and its output to `<tag>.log`, both read by the checker — which is what lets it
tell *this node produced nothing* from *this node was never reached*.

**The probes share no parser with the nodes.** `probe_panel.py` parses the panel CSV and
FASTA by hand; `probe_model.py` parses `ATOM` records off the fixed columns by hand. No
biotite, no Biopython, no ANARCI, no `csv`, no numpy, and nothing imported from any node. A
measurement taken through the code's own parser shares the code's own bugs and agrees with it
for the wrong reason (§D11) — this is the one rule 038 credits its whole suite to, and it is
exactly what the unit checks do not do, the 17 added in this suite's own history
included.

With a CSV the risk is not that `csv` is buggy. It is that node 01 makes four interpretive
decisions on the way in and reusing its reader would reuse all four: which column is the heavy
chain (`vh`/`vhh`/`heavy`/`h`), what sequence cleaning removes, what a blank `clone_id` falls
back to, and how FASTA records are paired by name suffix. Each is a place where the panel can
be read completely and wrongly. `probe_panel.py` derives all four independently and reports
the raw length beside the cleaned one, so a cleaning step that removed something the node then
numbered is visible rather than assumed away.

`probe_model.py`'s arithmetic is itself checked against a hand-built structure rather than
asserted: a three-residue PDB with `LYS1:NZ` at the origin and `ASP2:OD1` at (3, 0, 0) must
report one salt-bridge candidate at exactly 3.0000 Å, one residue pair inside 7.5 Å by closest
atom and one by centroid, and a third residue 20 Å away excluded by both. It does, on all six
facts. It also reports the pair count **both** ways, by centroid and by closest atom, because
node 03 uses a centroid pre-filter before a closest-atom test and a pre-filter that is too
tight silently drops pairs the real test would have kept.

**The generators build the answer, not just the input.** `make_models.py` writes Fv PDBs with
hand-placed atoms whose CDR-vicinity PSH is arithmetic the suite computes independently;
`make_panel.py` and `make_metrics.py` do the same for sequences and metric tables. Seeded
from a CRC, never from `hash()` of a `str` — Python salts that per process, and 038's
fixtures were silently non-deterministic for a while under a comment claiming they were
byte-identical (§D13).

Judges and probes are stdlib-only and run on the host under `python3 -I`. Only the generators
and `unit_checks.py` need the scientific stack, and those run inside the image. Reference
structures are untrusted input: they stay in their own directory and nothing is executed from
it.

## Choosing a fixture

Same rule as 037 and 038, and it is the one that matters most here:

> A fixture earns its place by **measurement**, never by reputation.

Every entry in `fixtures.json` carries an `evidence` string recording what was measured and
by what — and at this commit almost none of them do, because almost nothing has been
measured. Those entries carry `needs` instead, naming the generator or probe that does not
exist yet, so an entry that cannot run says so rather than silently passing.

## Scope

| section | cases | tier | implemented |
|---|---|---|---|
| `unit` | 12 | host | 12 of 13 checks; `unit_judge_is_never_skipped` waits on the judge |
| `fixtures` | 7 | image | none |
| `rejections` | 11 | image | none |
| `downstream` | 10 | image, 1 host | none |
| `controls` | 9 | control | none |

49 cases naming 43 distinct checks, **13 implemented**. Read these off the file rather than
trusting the table — 040's had drifted by three while the suite grew, which is the ordinary
fate of a count kept by hand:

```
python3 -c 'import json; d = json.load(open("tests/fixtures.json"));
print({k: len(v) for k, v in d.items() if isinstance(v, list) and not k.startswith("_")})'
```

### Where it stands

| | |
|---|---|
| cases | 49 named, **12 runnable** (the `unit` section) |
| checks | 43 named, **13 implemented**, 12 passing and 1 a recorded gap |
| expectations | 44 still `"status": "open"`, **1 enforced** — the first one a fix closed |
| `unit` section | **112 checks in 12 units, 112 pass, 1 unit a gap**, measured on the host |
| falsification | not built |
| Gate A on the host | **not met** — nothing stages a tree yet |
| Gate A in the image | **not met** — and the image has never been built |
| Gate B | **not met** — no control has been run; 5 of 9 are blocked on reference data |

Four things have actually been measured:

- `audit_ports.py` reported three port problems, which were one defect and are now fixed; it
  reports clean. The finding in *Why this exists*.
- `audit_coverage.py` reports **65 columns across the three output tables, 21 named by a check
  or a fixture, 2 justified as indirect, and 42 that nothing mentions** — and it surfaced the
  §D10 flag-naming split on its own, as a separate section, without being told to look for it.
- `unit_checks.py` reads its unit list out of `fixtures.json` rather than restating it, and
  the first run of that cross-check reported one unit running checks the fixtures did not
  name and one named unit with nothing attributed to it. Both are now reconciled; the
  mechanism stays, because a check nothing attributes is a check nobody reads (§D13).
- `probe_panel.py` on the bundled panel: 2 clones, VH 121aa both, VL 107aa and 112aa, exactly
  2 cysteines per chain so the parity is even on all four, zero N-X-S/T sequons anywhere, and
  no length changed by cleaning. That is the `evidence` string on the `bundled-paired-panel`
  case, and it is the first entry in this suite to have one.

## Known gaps

Expectations marked `"status": "open"` in `fixtures.json` report as `GAP` and do not fail the
run. They are real, reproduced, and not yet fixed.

**44 of the 45 expectations are open, because the harness that would run them does not exist.**
That is close to the honest state of a suite at its spec commit, and it is not a gap in the
usual sense — it is the plan. The exception is the one expectation a fix has closed:
`unit_missing_models_is_diagnosed` carries no `status`, so the suite enforces it and a
regression shows up as `FAIL` rather than as silence. That is the mechanism working, and the
count is here so the ratio has to move. The gaps worth naming
separately are the ones that will still be open after the harness exists:

- **Five of the nine Gate B controls are blocked on reference data this repo does not have.**
  `H2` needs antibodies with per-residue published IMGT boundaries. `M1` needs solved Fv
  structures. `D1` and `D2` need a clinical-stage panel — the plan is to derive one from the
  TAP paper's own set and Thera-SAbDab, recording each sequence's provenance, and if the
  paper's exact set is not recoverable then `D1` stays open and says so. `D4` needs published
  TAP web-server output, which is not scriptable from here and cannot be derived from the
  paper. Each carries a `blocked_on` field saying exactly this, the way 040 records `C5`.
- **The image has never been built.** Design doc open item 1: whether bioconda's `anarci`
  resolves alongside `openmm` and `pdbfixer` at python 3.11 is untested, and it is the first
  thing that can stop Tier 2 existing at all.
- **42 output columns are named by no check and no fixture.** `audit_coverage.py` lists them
  and exits non-zero. That is the honest reading of a suite with 30 of its 42 checks
  unimplemented, and the count is recorded here so it has to shrink visibly rather than
  quietly. Each one eventually gets a check or an entry in that file's `ASSERTED_INDIRECTLY`
  table saying what covers it; in 040 a column sat in this list unnoticed through a whole
  phase of work.
- **Provenance is thin.** Node 03 records `implementation` and `calibration` blocks; node 01
  records `motif_source`. That is two provenance fields against workflow-040's fifteen. Where
  these nodes take a fallback, most of them do not record that they did (§D3), and the
  fixtures pin that as a gap rather than quietly fixing it.

Marking a finding open is how a reproduced but unfixed defect gets recorded: add
`"status": "open"` and the suite reports it without failing. Deleting the field enforces it,
and a regression then shows up as `FAIL` rather than as silence.

## What this suite does not establish

Stating this plainly is part of the suite, for the same reason 037 and 040 state their own
limits: reading the controls as proof of more than they show would be the most expensive
mistake available here.

- **It does not establish that a clone is developable.** There is no experimental data
  anywhere in this repo. A clone that passes every flag is a better hypothesis, not a result.
  Approved therapeutics violate these guidelines.
- **Passing Gate A says nothing about whether the metrics are TAP's.** Gate A compares node
  03 against a construction the suite built. Only `D1` and `D4` compare it against anything
  external, and both are blocked.
- **No antigen is considered anywhere**, so nothing here speaks to potency, specificity or
  epitope coverage. A clone can pass everything and not bind.
- **Humanness is not immunogenicity.** No T-cell epitope prediction is performed, by design
  — see *The MHC-II hole* in the design doc. `H1` checks that the proxy is computed
  correctly, not that the proxy is right.
- **Predicted structures carry error, and CDR-H3 carries the most** — the loop that matters
  most is modelled worst. `M1` would catch a broken bake, not a wrong loop.
- **The negative controls in `D3` are degenerate sequences, and a poly-alanine is an easy
  negative.** Separating an antibody from a poly-alanine is the weakest possible evidence
  that the metrics discriminate. It is included because 040 measured a metric that failed
  even that.
- **Nothing here tests the other workflows.** Node 02 overlaps the unmerged
  `workflow-abodybuilder3` branch (open item 8) and this suite has no opinion on which
  modeller should win.

## Adding a fixture

1. Measure the input first — `probe_panel.py` for a panel, `probe_model.py` for a structure —
   and put what it reported in `evidence`. Never a recollection, never a citation standing in
   for a measurement (§D14).
2. Add the entry to `fixtures.json` with its `tier`, the `params` to run it under, a `why`
   saying what a reader would get wrong without it, and a `pins` naming the defect class.
3. Add `expect` entries naming existing checks. A new kind of check goes in the `CHECKS` table
   in `check_fixtures.py` and returns `(status, detail)` — the detail string should carry the
   numbers, so a failure reads as evidence rather than as an assertion.
4. If the check is new, add a corruption that breaks it, or the next run reports it `VACUOUS`
   and the gate fails. If no corruption can reach it, name it in `NOT_IN_THE_TREE` with what
   does falsify it.
5. If it needs a harness capability that does not exist, give it `needs` rather than leaving
   it to pass silently.
