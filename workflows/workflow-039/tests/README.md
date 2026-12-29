# workflow-039 test suite — plan and merge gate

**Status: Gate A is met in the image, on all seven nodes, and nothing is blocked.** The image
builds, every node runs inside it through its own `run.sh` with `--network none`, every baked
weight is opened as UID 65534 before any case is judged, and the most recent judged run —
**2026-12-29, in the rebuilt `antibody-triage:2026_11_11` (`a57f51a39e32`)** — is **22 cases,
105 pass, 0 FAIL, 0 gap, 39 of 39 passing checks falsified, 0 `VACUOUS`, 7 of 7 declared nodes
exercised**. `fixtures.json` beside this file holds 65 cases and names 72 checks, of which 39
are implemented in the judge and 45 of 74 expectations are enforced; the rest still carry
`"status": "open"` and report as gaps.

With `make_models.py` in place, **node 03's arithmetic is now checked against an answer this
suite computed itself** rather than only against its own internal consistency — the one claim
in here that is about a number being right. Gate B, the controls that could falsify the triage
rather than the plumbing, **has still not been run at all**, so nothing yet says those numbers
are *TAP's*. This document and `fixtures.json` are the **acceptance criteria** for
workflow-039; the defect classes in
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
plus the 17 that a fix in this suite's own history added and the 29 the two rounds of review
fixes brought with them — 141 in 18 units.

**And nodes 06 and 07 run end to end here, with no image at all.** An AST pass over all
seven nodes found that those two import nothing third-party — not at module level and not
lazily, where the other five hide `anarci`, `ImmuneBuilder`, `Bio`, `biotite`, `promb` and
`ablang2`. They are also where the output is decided: node 06 turns five tables into a
rank and node 07 is the only artifact most readers will open. So the harness drives them
over hand-built panels on the host, which is 15 of the suite's cases and the full
falsification pass. They read structured output rather than a model, which is what makes a
hand-built panel exercise them exactly as a real one does — the argument 040 used to reach
its scorer without a GPU.

A Tier 1 run **is not the gate** and says so in its own banner, for both halves of it.

```sh
python3 -I tests/audit_ports.py             # declared ports vs what the code touches
python3 -I tests/audit_coverage.py          # output columns no check names
python3 -I tests/unit_checks.py             # print the table
python3 -I tests/unit_checks.py out.json    # also write {unit: {status, detail}}
python3 -I tests/plan.py checks             # every check name fixtures.json expects
python3 -I tests/plan.py needs              # every case, and what it is waiting for

python3 -I tests/make_metrics.py --list     # the hand-built panels, by name
python3 -I tests/run_fixtures.py            # stage and run; judges nothing
python3 -I tests/check_fixtures.py          # judge the tree the previous line left
python3 -I tests/check_fixtures.py --verbose           # with the falsification detail
python3 -I tests/check_fixtures.py --no-falsify        # the verdicts alone
```

The second command decides nothing and the third runs nothing, so the same tree can be
re-judged after an expectation is edited and the difference is attributable — which is the
only way to tell a changed expectation from a changed result.

### Tier 2 — the image, `--network none`, non-root. This is Gate A.

All seven nodes staged and run over real panels and over synthetic models, judged from the
tree they leave on disk. **This now runs.** The image is built, and
`the-bundled-panel-end-to-end-through-every-node` puts the bundled two-clone panel in at
node 01 and lets every later node read whatever the node before it actually produced — real
ImmuneBuilder models, real biotite SASA, real AbLang2 probabilities — in the image, through
each node's own `run.sh`, with `--network none`. And `make_models.py` builds structures whose
TAP answer is known by construction, so node 03's geometry is exercised against a number this
suite computed rather than only against itself. **No case is blocked.**

The image is the gate rather than a convenience. Every metric in node 03 goes through
biotite's SASA, and a different biotite is a different number. That argument does not
stretch to nodes 06 and 07 — they import nothing, so what runs on the host is the code the
image would run — but a subset of nodes passing is not a gate however large the subset, and
a host run says so in its own banner rather than leaving the reader to work it out. Gate A
item 5 is the mechanical form of the same argument: it fails on any declared node no case
ran, so the gate cannot be met by a slice of the workflow again.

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
4. **Every declared node was actually exercised.** The judge reads the node list off the
   directory tree, not off a list in its own source, and a declared node that no case ran is
   a **fail**. Deliberately not downgradeable to a gap: the first time this suite reported a
   met gate it had run two nodes of seven, and every other item was satisfied. "Zero FAIL"
   over whichever part of a workflow happens to have coverage is the most comfortable false
   negative available to a test suite, and this item is the only thing standing between this
   gate and it.
5. **Docs updated in the same commit** as the behaviour they describe (§D9, `CLAUDE.md`).

Items 1–4 are enforced by the suite and printed at the end of every run. Items 1, 3 and 4
decide its exit code. A run that was not in the image prints `NOT THE GATE` and why.

**45 corruptions are implemented** in `check_fixtures.py`'s `CORRUPTIONS` table, and the
most recent run falsified **39 of 39 passing
checks with nothing `VACUOUS`**. Their order is load-bearing: `falsify()` stops at the
first corruption that flips a check, so the precise ones come before the blunt ones and
the deletions come last — a check credited to `delete-ranked-panel` has been shown to read
*a* file, and nothing more. They fall into five groups:

- **value-level, right file** — re-sort the panel on `clone_id`; put the failed clone first
  with a rank; drop every non-shortlisted row; give a clone node 01's liability claim
  instead of the recount; blank the clone whose `receptor_type` comes from the fallback;
  inflate `n_proposals` by one; drop the carried-through columns; shift the peptide-content
  mean by 0.05; null it; empty `clean_clones`; empty the summary's shortlist; raise
  `n_scorable`.
- **node 03's measurements** — raise one clone's PSH by 0.1; drop a residue from the CDR
  vicinity; flip a residue's exposure verdict against its own reported relative exposure;
  copy the bridged clone's metrics onto the unbridged one, as a node ignoring the 3.2 A
  cutoff would; drop a salt bridge the model contains from the record of what was found;
  negate one SFvCSP; move one half of the relabelled pair so the two no longer agree; report
  a nanobody's undefined SFvCSP as a green 0.0.
- **node 05** — report that no clone was scanned and every one failed; rewrite one proposal's
  wild-type residue; rewrite the dry run's recorded `scan_region`.
- **the report** — rewrite every red and amber as green; strip the three caveats; push one
  below the first table; remove the per-clone CDR-H3 error; claim `structuresState: ok`
  whatever was staged; blank the note that says which of the four states happened.
- **the record, where the claims that live in no file are kept** — clear `unstaged`; report
  every declared input as unstaged; record an undeclared write; force `rc` to 0; force it
  to 1; empty every node's log.

`NOT_IN_THE_TREE` is **empty**, and that is a result rather than an omission: every one of
the 39 checks reads something a corruption can reach, so none of them needs the exemption.

Two of these were written badly first, and the falsifier caught both, which is the argument
for running it on every judge rather than once. `every_node_produced_its_declared_outputs`
read the runner's record instead of globbing the disk, so no corruption of the tree could
touch it and it was asserting that the runner agreed with itself. And
`break-the-relabelling-pair` moved whichever clone sorted first rather than one of the two
the fixture names, so the check it existed to falsify came back `VACUOUS` — a corruption
that cannot reach what a check looks at proves nothing about that check.

The Tier 2 corruptions, each the shape of a defect this workflow could actually have, and
not yet implemented because the tree they would corrupt needs the image:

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
| `unit_checks.py` | the `unit` section: 141 checks in 18 units, reporting `{unit: {status, detail}}` so a failure lands in the same table as everything else. **Built** |
| `probe_panel.py` | measures a panel CSV or FASTA with its own reader. **Built** |
| `probe_model.py` | measures a PDB off the fixed columns, with its own distance arithmetic. **Built** |
| `audit_ports.py` | every node's declared ports against the paths its code touches, **and every declared port against the code**, plus 038's basename trap. Ported from 040. **Built, and clean** — the mirror direction found two declared inputs no node read, now removed |
| `audit_coverage.py` | every column of `developability.csv`, `flags.csv` and `ranked_panel.csv` that no check and no fixture names. Ported from 040. **Built; 34 of 65 columns still to justify, and it exits non-zero on them** |
| `make_metrics.py` | hand-built panels for nodes 06 and 07 whose correct answer is a literal column of a table, not the output of a sort. **Built; 5 cases** |
| `make_models.py` | hand-placed Fv structures whose PSH, PPC, PNC, salt bridges, vicinity and SFvCSP it computes itself, from Kyte-Doolittle and Tien tables transcribed from the papers rather than imported from the node. **Built; 6 cases** |
| `run_fixtures.py` | does the work and decides nothing. Stages a tree per case, runs each node, and writes every exit code, log, staged port and produced artifact into `run.json`. Which generator a case needs, the params it runs under and the argv it passes are the recipe's business. **Built; 22 cases run in the image, none blocked** |
| `check_fixtures.py` | reads that tree and judges it. Re-runnable over a finished run without paying for the run again. **Built; 39 checks, 45 corruptions, `NOT_IN_THE_TREE` empty** |

`run_fixtures.py` is Python and not the `run_fixtures.sh` the plan named, for one reason:
it reads the ports out of each node's own `job.toml`, and that is the rule below.

Running and judging are separate files for the reason 037 recorded: a runner that also judged
could only report pass or fail, and when a case failed there was nothing left to look at.

Output globs are read **out of each node's own `job.toml`** rather than restated here. A
harness carrying its own copy of the port list would keep passing after `job.toml` changed,
which is the shape of defect this suite exists to catch (§D7).

**Staging emulates Silva, deliberately.** Silva gives a node the inputs it *declares*,
matched by basename, and copies the outputs it *declares* — not whatever the code happens
to read or write. So the runner resolves each declared input name against a pool of the
generator's files plus the declared outputs of the nodes before it, records a name that
resolves to nothing as `unstaged`, and **runs the node anyway**, which is exactly what
Silva would do. Two of the suite's checks then fall out of the staging rather than being
asserted on top of it: `every_declared_input_was_staged` and `no_undeclared_output`. This
is the mechanism that would have caught `models/*.pdb` on the day it was written.

A case that *means* to leave an input unstaged pre-registers it in the recipe, so the judge
reads which absences were deliberate instead of deciding for itself — and an absence that
turns out to stage after all fails too, because the case then no longer tests what it says.

Every node's exit code, stdout and stderr go into `run.json` beside the tree, which is what
lets the judge tell *this node produced nothing* from *this node was never reached*. In the
image each node additionally runs with `--network none`.

**The non-root claim is made by a probe, not by the node runs.** Once per run, before any
case, `non_root_probe()` starts the image as **UID 65534** with `--network none` and
**nothing mounted**, and opens every baked weight and database. The result goes into
`run.json` and is stamped onto every case record, `no_node_reached_the_network` fails a run
whose probe is missing or failing, and `fail-the-non-root-probe` is one of the corruptions
the falsification pass applies. The gate needs this because 038's suite was green on an image
that could not start a single node under Silva (issue #290), and nothing in a run as the
daemon's default user would have said so.

It is a probe rather than a `--user` flag on each node for a mechanical reason worth keeping
written down. A node has to **write** its mounted job directory, and which UID can do that is
a property of the daemon: on a rootless daemon, container root maps to the invoking host user,
so `--user $(id -u)` maps to a subordinate UID that owns nothing — tried here, and it produced
`PermissionError: './outputs/ranked_panel.csv'` from node 06 in 21 of 22 cases. Whether a
baked weight can be **read** by an arbitrary UID is a property of the image alone. Mounting
nothing separates the two questions, so each is answered by something that can actually answer
it.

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
| `downstream` | 21 | 14 host, 7 image | **all 21 run in the image and pass, as 22 case instances** |
| `controls` | 9 | control | none |

60 cases naming 67 distinct checks, **39 implemented in the judge** and 40 of 69 expectations
enforced. The 21 `downstream` entries run as 22 cases because one of them is parameterised
over four states of its `models` input. Read these off the file rather than
trusting the table — 040's had drifted by three while the suite grew, which is the ordinary
fate of a count kept by hand:

```
python3 -c 'import json; d = json.load(open("tests/fixtures.json"));
print({k: len(v) for k, v in d.items() if isinstance(v, list) and not k.startswith("_")})'
```

### Where it stands

| | |
|---|---|
| cases | 65 named — 31 host, 25 image, 9 control. **22 run in the image, none blocked** |
| checks | 72 named, **39 implemented in the judge**, all 39 passing |
| expectations | 29 still `"status": "open"`, **45 enforced** |
| `unit` section | **141 checks in 18 units, 141 pass, 1 unit a gap**, measured on the host |
| `downstream`, in the image | **22 runs, 105 pass, 0 FAIL, 0 gap**, all seven nodes |
| falsification | **39 of 39 passing checks falsified, 0 `VACUOUS`, `NOT_IN_THE_TREE` empty** |
| node coverage | **7 of 7 declared nodes exercised**, `ran in: ['image']`, `entrypoint: ['run.sh']` |
| node 03's arithmetic | **PSH, PPC and PNC agree with an independent computation to 1e-6**, over structures `make_models.py` placed atom by atom |
| Gate A in the image | **met.** Zero FAIL, every gap written down, every passing check falsified, in the image, every node exercised |
| Gate B | **not met** — no control has been run; 5 of 9 are blocked on reference data |
| what Gate A still cannot see | whether any of those numbers is the number *TAP* defines. Only `D1` and `D4` ask that, and both are Gate B's and unrun |

What has actually been measured:

- `audit_ports.py` reported three port problems, which were one defect and are now fixed. It
  then grew the mirror question — every *declared* port against the code — and found two more:
  node 02 declared `panel_manifest.json` and node 04 declared `clones.fasta`, and neither
  node's code ever touched either path. Both declarations are removed; both nodes already
  declared `annotations.json`, so the dependency edge on node 01 is unchanged. It reports
  clean. The original finding is in *Why this exists*.
- **The first in-image run found a defect that four commits of reading had not.** Node 05
  raised `ValueError` on 100% of clones — it handed AbLang2 a joined `"VH|VL"` string where
  the paired model takes a `[heavy, light]` pair — and still exited 0, still wrote every
  declared output, and still recorded `n_proposals: 0` in a manifest nothing read. Fixing the
  input shape then exposed a second defect underneath it: AbLang2 scores the string it formats
  internally, `"<VH>|<VL>"`, which is four characters longer, so the node's hand-computed
  offsets were wrong by one in VH and by three in VL. That one could not have failed loudly —
  the rows exist and the probabilities are real — it would simply have proposed mutations at
  the wrong residues, forever. Two checks now pin both, and the offsets are read off AbLang2's
  own `add_extra_tokens` and verified against each chain's annotated sequence before anything
  is scored.
- **Node 03's arithmetic agrees with an independent computation**, which is the one thing in
  this suite that is a statement about a number rather than about plumbing. `make_models.py`
  places atoms at coordinates it chooses, then computes PSH, PPC, PNC, the salt-bridge set,
  the CDR vicinity and SFvCSP itself, from a Kyte-Doolittle table and a Tien table
  transcribed from the papers rather than imported from the node or from biopython. Node 03
  matches to 1e-6 on every clone, the CDR vicinity is exactly the constructed set, and the
  numbers themselves are small enough to read: PSH 0.5991935 over four pair terms, each
  written out in `expected.json` with its distance and both weights. What this does **not**
  say is that the formula is TAP's; both implementations could be wrong the same way, and
  only `D1` and `D4` ask the external question.
- **The salt-bridge substitution is visible from outside the node.** Two clones 0.3 A apart
  across the 3.2 A cutoff: PSH 0.7649 → 0.3669, PPC and PNC 0.0 → 0.04, bridges 2 → 0. A
  bridged residue takes glycine's hydrophobicity and zero charge, and a zero weight leaves
  the sum entirely, so the two directions of travel are opposite — which is why a single
  metric could not have caught a substitution applied in the wrong place.
- **A residue reported at exactly the exposure threshold is counted.** The caged alanine at
  cage radius 5.3550 measures 0.075457 relative ASA, which node 03 prints as **0.075** — the
  threshold itself — and includes. Its neighbour at 5.3490 measures 0.074409, one sphere
  point of area below, and is excluded.
- **`probe_model.py` finds the same salt bridges node 03 does**, at the same distances,
  parsing the PDB off its fixed columns with its own arithmetic. That is the only check here
  that measures a model rather than reading what node 03 said about one.
- `audit_coverage.py` reports **65 columns across the three output tables, 31 named by a check
  or a fixture, 0 justified as indirect, and 34 that nothing mentions** — and it surfaced the
  §D10 flag-naming split on its own, as a separate section, without being told to look for it.
- `unit_checks.py` reads its unit list out of `fixtures.json` rather than restating it, and
  the first run of that cross-check reported one unit running checks the fixtures did not
  name and one named unit with nothing attributed to it. Both are now reconciled; the
  mechanism stays, because a check nothing attributes is a check nobody reads (§D13).
- `probe_panel.py` on the bundled panel: 2 clones, VH 121aa both, VL 107aa and 112aa, exactly
  2 cysteines per chain so the parity is even on all four, zero N-X-S/T sequons anywhere, and
  no length changed by cleaning. That is the `evidence` string on the `bundled-paired-panel`
  case, and it was the first entry in this suite to have one.
- **Nodes 06 and 07, end to end, 15 times.** The hand-written rank order in
  `make_metrics.py`'s `PANEL` table and node 06's output agree clone for clone in all three
  flag modes. Every adjacent pair in that table differs at exactly one tier of the ranking
  policy while being equal at every earlier tier, so each tier is pinned by a single pair
  and dropping any tier provably inverts that pair — the panel is non-vacuous against each
  tier separately, by construction, and when a pair does invert the judge names the tier to
  look at rather than printing two lists.
- **Three defects, found by running it.** Node 06 preferred its own liability recount over
  node 01's figure in silence; `flags.csv` could contradict itself and the explicit count
  won in silence, putting a clone whose flag column reads `red` at the top of the shortlist;
  and node 07's `ok` model state was indistinguishable, to a check, from a state carrying no
  note. The first two were fixed in node 06 with the fixtures that found them; the third was
  a defect in the check and is recorded as one below.
- **A fourth finding that was mine, not the code's.** `report_carries_the_caveats` first
  looked for `"TAP-style risk indicators"` — node 06's wording in `panel_summary.json`,
  which the report renders further down the page — and reported a defect where the report
  was correct: its own "How to read this report" block makes every one of those claims above
  the table, in its own words. A check that fails for the wrong reason is worth little more
  than one that passes for the wrong reason (§D4), so the phrases it matches are now the
  report's and the summary's caveat is checked separately, for presence anywhere.

## Known gaps

Expectations marked `"status": "open"` in `fixtures.json` report as `GAP` and do not fail the
run. They are real, reproduced, and not yet fixed.

**29 of the 74 expectations are open; 45 are enforced.** The open ones are almost all
waiting on the image or on reference data, not on a decision. The ratio moved from 1
enforced to 45 over the last two rounds, and it is recorded here so it has to keep moving.
The two figures in this paragraph are counted out of `fixtures.json`, not remembered: they
read 38 of 63 for a while after the count had moved, which is the same defect this file
exists to catch, one level up.

Closed in this round, with the fixture that now enforces each:

| was a gap | closed by | enforced by |
|---|---|---|
| node 06 read a blank measurement as a measured zero, so a clone nothing scored was reported in `clean_clones` as carrying no flag and no exposed liability — 99 in the sort key and 0 in the summary, for the same blank | `measured_zero`, blank flag counts where nothing measured them, and a `WARNING` naming the clones nothing judged | `unit_a_blank_is_not_a_measured_zero`, and `clean_clones_matches_construction` over a case whose hand-written answer is now no clean clones at all |
| node 05's re-screen compared motif *names*, so a substitution completing a second sequon passed whenever the chain already carried one anywhere — which most do | `introduced_motifs` comparing (name, offset) pairs, which a point substitution leaves aligned | `unit_rescreen_rules`, with the second-sequon case the name comparison returned `[]` for |
| node 07 embedded the payload with `json.dumps`, which does not escape `<`, so a clone id holding `</script>` ended the data block and the rest was parsed as markup | `embed_json`, escaping the markup characters and the two JavaScript line terminators | `unit_the_data_block_cannot_be_closed_from_the_panel` |
| node 04 averaged over the chains that scored, so a paired clone whose light chain raised kept an `ok` row whose every mean covered the heavy chain alone — and node 06 ranks on that column | `chain_coverage`, a `partial` status naming the chain, and node 06 reading `partial` as a degraded stage | `unit_a_mean_says_which_chains_it_covers` and `unit_a_partial_stage_is_not_a_clean_stage` |
| node 06 classified none of its inputs, so an absent `developability.csv` and one that scored no clone produced the same table | `classify_input`, a three-state map in `panel_summary.json`, and a `WARNING` naming the pair that decides every threshold | `unit_which_inputs_arrived_is_recorded` |
| AbLang2's weights extracted `-rwx------ 1000:1000` (the mode stored in its tarball, restored by `tar` running as root), so root could read them and no Silva UID could; the image also set no `HOME`, which is how 038 failed every node (issue #290) | `chmod -R a+rX` over the path asked of the package itself, `/models/{hf,promb,torch}` created `1777` so the declared paths are real, `HOME=/tmp`, and a build-time check that opens every weight as UID 65534 | the build's own final `RUN`, plus `non_root_probe` in every image-tier run and the `fail-the-non-root-probe` corruption |
| nodes 03 and 07 declared `models/*.pdb`, which Silva matches by basename and stages as nothing | the bare `models` declaration on both sides | `every_declared_input_was_staged`, over every case in the run |
| node 07's empty-viewer warning could only fire in the harmless case | `classify_models`, four states with four notes | `report_states_which_model_state`, over four runs that differ only in what was staged |
| node 06 preferred its own liability recount over node 01's figure, silently | a `WARNING` naming the clone and both numbers | `the_recount_disagreement_is_reported` |
| `flags.csv` could contradict itself and the explicit count won, silently, putting a clone whose flag column reads `red` at the top of the shortlist | a `WARNING` naming the clone, the count and every colour column | `the_colour_disagreement_is_reported` |
| the ranking policy was asserted only against node 06's own sort key | a hand-written panel where each tier is pinned by exactly one adjacent pair | `rank_order_matches_policy`, in three flag modes |

Still open, and worth naming separately — these are the ones that will still be open after
the image exists:

- **Five of the nine Gate B controls are blocked on reference data this repo does not have.**
  `H2` needs antibodies with per-residue published IMGT boundaries. `M1` needs solved Fv
  structures. `D1` and `D2` need a clinical-stage panel — the plan is to derive one from the
  TAP paper's own set and Thera-SAbDab, recording each sequence's provenance, and if the
  paper's exact set is not recoverable then `D1` stays open and says so. `D4` needs published
  TAP web-server output, which is not scriptable from here and cannot be derived from the
  paper. Each carries a `blocked_on` field saying exactly this, the way 040 records `C5`.
- **Closed: `make_models.py` exists, and the six cases that were blocked on it now run.**
  `psh-is-the-constructed-answer`, `a-residue-exactly-at-the-exposure-threshold`,
  `a-salt-bridge-changes-the-sum-it-is-in`, `sfvcsp-is-a-signed-product-of-two-chains`,
  `a-nanobody-reports-sfvcsp-as-undefined-not-as-zero` and
  `node-05-dry-run-resolves-every-setting-without-weights` are enforced rather than open, and
  nine checks that had no implementation have one.
- **Inclusivity at exact equality is not constructible, and is not claimed.** The exposure
  test is `relative_exposure >= 0.075`. A residue can be put a single sphere point of
  solvent-accessible area either side of that — SASA is quantised at 0.13519 A^2 for a lone
  carbon, which is 0.001048 of alanine's Tien reference — but no cage radius lands on 0.075
  exactly, so whether the source says `>=` or `>` cannot be observed from the tree. What
  `a-residue-exactly-at-the-exposure-threshold` does establish is the next strongest thing:
  a residue node 03 *reports* at exactly 0.075 is in the exposed set, and the adjacent
  measurable value below it is not. Node 03 rounds relative exposure to three decimals, so
  that reporting precision, not the suite, is the limit; residues inside half a rounding
  step of the threshold are left unjudged rather than guessed at.
- **34 output columns are named by no check and no fixture**, down from 42. `audit_coverage.py`
  lists them and exits non-zero. The count is recorded here so it has to shrink visibly rather
  than quietly. Each one eventually gets a check or an entry in that file's `ASSERTED_INDIRECTLY`
  table saying what covers it; in 040 a column sat in this list unnoticed through a whole
  phase of work.
- **Provenance is thin.** Node 03 records `implementation` and `calibration` blocks; node 01
  records `motif_source`. That is two provenance fields against workflow-040's fifteen. Where
  these nodes take a fallback, most of them do not record that they did (§D3), and the
  fixtures pin that as a gap rather than quietly fixing it.

- **`unit_judge_is_never_skipped` is still a gap**, and it is now the only one in the `unit`
  section. 038's equivalent introspects the judge's own `CHECKS` table and asserts that the
  check which judges a failure cannot itself be skipped — because a node that fails must
  never be able to skip the check that judges its failure, and 038 shipped that bug and
  turned a 16-check judgement into `0 pass, 0 fail, 16 skipped, exit 0`. 039's judge has a
  `CHECKS` table now, so this is reachable; it is left open because the skip-conversion it
  guards against does not exist yet either, and a guard written before the thing it guards
  is a guard nobody has seen refuse (§D5).

Marking a finding open is how a reproduced but unfixed defect gets recorded: add
`"status": "open"` and the suite reports it without failing. Deleting the field enforces it,
and a regression then shows up as `FAIL` rather than as silence. `check_fixtures.py` prints
the reverse case too — an expectation still marked open that now passes is listed by name
with an instruction to delete the field, so a gap cannot outlive the fix that closed it.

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
- **Node 03's numbers are checked against this suite's arithmetic, not against TAP's.**
  `make_models.py` and node 03 agree to 1e-6, which rules out a great many defects — a wrong
  cutoff, a dropped pair, a substitution applied to the wrong residue, a vicinity built from
  the wrong seeds — and rules out none of the three deviations in *The calibration problem*.
  Two independent readings of the same formula can agree and both differ from the paper.
- **All seven nodes run, and most of that is a statement about plumbing, not about numbers.**
  Nodes 01–05 execute in the image over the bundled panel, so annotation, modelling, every
  developability metric, humanness and the mutation scan are no longer untested code. What
  that case checks is that the chain holds together: declared outputs appear, the clone set
  survives every join, proposals name the residues the annotation carries, and no node
  reaches the network. It compares **no number against anything external**. The panel is two
  clones, so nothing it produces is a calibration claim.
- **The one external number the run did produce is a warning, not a result.** Node 03 put the
  panel's mean CDR-vicinity PSH at **67.4 against the published CST mean of 123.30 ± 16.60**,
  i.e. −3.4 SD, and emitted its calibration warning. Both clones flagged **red on PSH**, and
  both are ordinary human antibodies — ImmuneBuilder's and AbLang2's own example sequences —
  which is the kind of molecule that ought to sit *inside* that distribution. That is
  consistent with the exposure-reference deviation this suite was built to find (§D1: TAP
  normalises side-chain relative ASA against Yang-Zhu-Blundell, node 03 uses whole-residue
  Tien), and it is **not evidence of it**: n=2 cannot estimate a mean, and a panel of two can
  be unusual for free. The honest verdict is the one `D1` was pre-registered with —
  `NOT INTERPRETABLE — the control is too small` — and it now has a measured number attached
  rather than a hypothesis. Nothing in this workflow's output should be read as a PSH
  judgement until `D1` runs on a real clinical-stage set.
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
