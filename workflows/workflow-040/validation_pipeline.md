# workflow-040: closing the validation loop — design spec

Status: **built.** Phases 1 and 2 are implemented and their gates are met; Phase 3
(calibration) is not started, and §7 and §12 record the measured reason it cannot proceed
as originally defined. This file began as a proposal and kept its structure as the nodes
were written, so read a section's own status line, not this document's title, for what is
true of that part.

Context: workflow-037 generates binder candidates and stops. This specifies what has to
exist for those candidates to be *ranked* rather than merely listed.

## 0. Revision note

Revision 2, 2026-11-20. Revision 1 was written during the workflow-037 review and lived
outside the repo as `~/wf037-notes/validation_loop_spec.md`.

What changed, and why it matters before anyone starts building:

1. **The `single_sequence` default was wrong for the complex path, and the reason is not
   the one revision 1 assumed.** Workflow-029 measured it. §4 and §7.
2. **Three of revision 1's five open questions are closed** by evidence already in this
   repo rather than by new spikes. §11.
3. **Two of the three changes revision 1 asked for in workflow-037 have already
   landed.** Asking for them again would be exactly the defect this repo keeps fixing —
   a document describing a state that has since changed. §10.
4. **The data contract named a field vocabulary that does not exist.** Node 04 of 037
   writes three values for `designed_chain_source`, not two. §5.
5. **New §8** records the defect classes from 037 and 029 that 040 is positioned to
   repeat, each with the evidence and the rule it implies here. This is the section to
   read before writing a node.
6. **Phasing is now a decision rather than a plan.** Phase 1 is what gets built; Phase 2
   has a settled architecture and a gating spike. §12.

## 1. The problem, stated precisely

Workflow-037 emits designs whose quality nobody has measured. Its metrics are geometric
by declaration — contact counts at an 8 Å Cα–Cα cutoff, radius of gyration, net charge,
composition. Every one of them is computable on a design that folds into nothing and
binds nothing, and on such a design they all look ordinary. 037 knows this and says so:
`fd75d77b` added a broken-model check for exactly this reason, and `5a2d9b3f` put the
limits of its own test suite in writing.

The standard way to tell a real candidate from a plausible-looking one is to refold the
designed sequence with a structure predictor that never saw the design, and ask two
questions:

1. **Does the sequence encode the structure that was designed?** Superimpose the refolded
   binder on the designed binder and take the Cα RMSD. This is *self-consistency*. A
   sequence that does not recover its own backbone is not a candidate.
2. **Does the complex hold together?** Predict target+binder jointly and read the
   interface confidence. This is the metric that correlates with experimental success.

Neither is computable today, for a structural reason: **node 06 exports sequences, and a
sequence alone cannot be compared against a backbone that stayed behind.** The handoff is
lossy by construction.

Note what 037 has already fixed, because it changes what is left to do. Its report no
longer ranks on contact count (`e8326b55`), so there is no longer a misleading ranking to
displace — there is simply no ranking at all. 040's job is to supply the first honest one.

## 2. What is already known, and from where

Revision 1 treated this as greenfield. It is not. Three workflows in this repo have
already paid for knowledge 040 needs, and one of them has built most of node 04.

| Question | Answered by | Answer |
|---|---|---|
| What does `colabfold_batch` emit, and does it carry chain boundaries? | `029/04_fold_and_filter/script.py` | `*_scores_rank_001_*.json` carries `plddt` (flat per-residue array), `pae` (full N×N matrix), `iptm`, `ptm`. It carries **no chain boundaries**. 029 derives the split from a chain length it knows a priori. |
| How is `pae_interaction` computed in practice? | same | Mean over both off-diagonal blocks of the PAE matrix, concatenated. 040's §7 definition matches. |
| Can `single_sequence` mode produce usable interface metrics? | `2361277f` | No. See §4. |
| Does supplying the target's coordinates as a template rescue `single_sequence`? | `92cf05b5` | **No — measured.** This rules out the obvious cheap fix. |
| What happens if the target chain is trimmed to the segment that matters? | `8e4772a7` | It models far worse. A carved-out segment reaches ~42 pLDDT where the whole chain reaches 81, and the interface PAE floor moved 7.6 → 15.4 Å against a threshold of 10, putting that filter out of reach for *every* design: two 8×2 runs scored 2/16 before and 0/16 after. |
| Why does either of those break the interface metrics? | `8e4772a7` | **Interface PAE can be no better than the worse-modelled of the two chains.** This single rule explains both results and drives §4. |
| Is a separate monomer prediction needed for Cα RMSD? | `029/04` | Unresolved here. 029 takes its backbone RMSD from the complex prediction alone, so it is possible in principle; 040 has never measured the two against each other and has no column to do it with. See §11.4. |
| Does a `--dry-run` path for a prediction node already exist? | `026/02_predict/script.py:37` | Yes. Copy that pattern. |
| Why can 026 not predict a complex? | `d3d707ed` | `026/01_validate_fasta` checks every sequence against `ACDEFGHIKLMNPQRSTVWYX`, which has no `:`. The only syntax that encodes a complex is rejected before prediction. |

**029's node 04 is the single most useful artifact for whoever builds 040.** It already
computes `iptm`, `plddt_binder`, `pae_interaction` and a Cα RMSD, one design per
`colabfold_batch` invocation, in a temp directory. Read it before writing node 04 here.

It is prior art, not a dependency. 040 must not import from it or depend on it: it is
welded to 029's pipeline, reading ProteinMPNN sequence files and RFdiffusion backbones,
and it carries at least two defects 040 must not inherit (§8.7, §8.11).

## 3. Decision: a new workflow, not an extension of 037

**Recommendation, unchanged from revision 1: build `workflow-040`.** 038 and 039 are
taken by work in progress — both are untracked in the tree and open as draft PRs #280 and
#279 — so 040 is the next free number.

The deciding argument is that the handoff is only lossy because we chose to export the
wrong artifact. The `*_generated.cif` files already contain the designed binder backbone
*and* the target, in one file. A validation workflow that ingests **the CIFs instead of
the FASTA** has everything it needs. No information is lost across the boundary, so there
is no structural reason to fuse the two workflows.

Given that, separation wins on four counts:

1. **Reusability.** Self-consistency and interface scoring apply to binders from any
   source — RFdiffusion, RFD4, Chroma, hallucination, or hand-built. Welding them into
   037 throws that away.
2. **Different runtime shape.** Generation and prediction have different images, GPU
   profiles and failure modes. Users will want to generate once and re-validate several
   times under different settings. A single linear chain forces re-running generation.
3. **Reviewability.** 037 is six nodes and it took 60-odd commits to make those six
   honest. An eight-node chain with two heavy GPU stages is harder to reason about, and
   one failure in the last stage costs the whole run.
4. **No blast radius into 026.** We neither depend on nor modify someone else's workflow.

**Cost accepted:** validation is opt-in, so someone can still read 037's report without
it. 037 already states that its numbers rank nothing, so this no longer risks a reader
mistaking an ordering for a verdict.

### Rejected alternatives

- **Extend 037 to 8 nodes.** Rejected for the four reasons above. Reconsider only if
  Silva gains a way to compose workflows, which would remove the main objection.
- **Fix 026 to accept complexes.** Rejected as a dependency. 026 has its own users and
  loosening its validator to admit `:` is a behaviour change we should not make on their
  behalf while blocking our own work on it. 037 reached the same conclusion twice, in
  `d3d707ed` and `818954e9`, and the rule it settled on holds here: do not reach into
  another workflow to suit this one.
- **Reuse 029's node 04 directly.** Rejected. It reads 029's own artifacts and carries
  defects listed in §8. Read it; do not depend on it.

## 4. Decision: how the complex prediction gets its MSA

This is the substantive change from revision 1, which specified
`--msa-mode single_sequence` as the default and called it "both the right science for a
de novo binder (it has no homologs, so an MSA is noise) and the setting that keeps the
run offline."

The first half of that is true of the **binder**. It is false of the **target**, and the
target is what breaks.

### The measurement

029 ran a native complex through its node 04's exact flags, changing only `msa_mode`
(`2361277f`):

| Metric | `single_sequence` | `mmseqs2_uniref_env` |
|---|---|---|
| iPTM | 0.100 | 0.860 |
| interface PAE | 27.6 Å | 7.7 Å |
| receptor-side pLDDT | 38.4 | 83.7 |

All five AF2 models agreed (iPTM 0.850–0.857). Cost is roughly 2× wall clock per
prediction.

### The mechanism, which is not interface co-evolution

It would be easy to read that table as co-evolutionary signal across the interface. For a
*designed* binder there is no such signal to recover — the binder has no homologs, so
there is no binder MSA to pair against the target's.

What the table actually shows is the **target being modelled at ~40 pLDDT instead of
~84**, and `8e4772a7`'s rule then does the rest: interface PAE can be no better than the
worse-modelled of the two chains. A badly folded target caps the interface metrics
regardless of the design. `8e4772a7` is the same finding arrived at from the other
direction — trimming the target produced a ~42 pLDDT chain and moved the PAE floor out of
reach of the threshold.

Two consequences:

- **029's 0.100 → 0.860 is an upper bound for a designed complex, not a prediction.**
  It was measured on a native pair where both chains have deep MSAs. Nothing in this repo
  has measured the designed case.
- **The deficit is addressable without aligning the binder.** That is what makes the
  decision below available at all.

### Decision

**Phase 1 uses `single_sequence`, and this is correct rather than a compromise.** Phase 1
predicts the binder alone. A de novo designed binder is the one case where AF2 does well
without an MSA — designed proteins are idealised, which is why the self-consistency
convention exists at all. No MSA, no egress, no server dependency.

**Phase 2 aligns the target only, once per run, and reuses it.** The target chain is
public native protein, so aligning it discloses nothing. The designed binder is paired
against it unaligned, and never leaves the machine. Cost is one alignment per *run*
rather than per design, which matters because batches of designs are the entire point of
040.

This is gated on a spike (§11.1): whether `colabfold_batch` accepts a precomputed
per-chain a3m in which one chain is present only as its bare query sequence. The `.a3m`
input path and its `#`-prefixed chain-length/cardinality header are documented upstream;
the unaligned-partner shape is not confirmed, and it is the whole mechanism. **If the
spike fails, Phase 2 does not proceed on this design** — it falls back to the first
rejected alternative below, and that is a decision to re-make, not a detail to patch.

The alignment is its own node for a reason beyond caching: it makes network egress a
single declared boundary in one `job.toml`, which is what `92cf05b5` and `8a6dcebf` had
to retrofit onto 029.

### Rejected alternatives

- **Public MSA server for the whole complex** (029's current default). Known to work,
  zero mechanism risk, and the fallback if the spike fails. Rejected as the default on
  cost and reproducibility rather than on safety: it is one query per *design* against a
  shared, rate-limited community resource, at ~2× wall clock, and the server's databases
  drift, so scores are not reproducible across months.

  Worth stating plainly, because revision 1 overstated it: sending a designed sequence to
  an MSA server is a **custody and disclosure** problem, not really a biosecurity one. The
  server synthesises nothing, and the real gate is DNA synthesis screening, which is
  downstream and unaffected. What is true is that an unscreened, unpublished design ends
  up held by a third party, which sits awkwardly beside the notice 037 carries on every
  artifact (`7709809b`). That is a reason to prefer not doing it, not a reason to call it
  unsafe. If this fallback is taken, the egress is declared in the node's `job.toml` and
  in the README, as 029 now does.
- **Local MSA databases.** Correct science, zero egress, fully reproducible, and the only
  option that works air-gapped. Rejected on cost: ColabFold's database set runs to
  hundreds of GB, the setup lands on whoever runs the workflow rather than whoever builds
  it, and choosing a thinner subset is itself an unmeasured science question. 037 hit
  "no space left on device" on an 82 GB fetch (`8affe1e8`), so this estate has form.
  Revisit if an air-gapped deployment is ever asked for.
- **Target coordinates as a template, keeping `single_sequence`.** Rejected because it was
  **measured not to work** (`92cf05b5`). Recorded here so nobody re-proposes it.

## 5. Data contract

Everything crossing the boundary, and who owns it.

| Artifact | From | Required | Why |
|---|---|---|---|
| `*_generated.cif` | 037 node 03 | yes | designed binder backbone + target, in one file |
| `design_metrics.json` | 037 node 04 | strongly recommended | carries `designed_chain` and `designed_chain_source` |
| `generation_manifest.json` | 037 node 03 | optional | provenance chaining; carries `target_chains` |

**`design_metrics.json` is recommended for a specific reason.** Its rows carry
`designed_chain` per design. Without it, 040 has to re-derive which chain is the binder,
and the only available heuristic is chain order — which is exactly the assumption that
produced finding #27 in 037, where reversing two chains silently relabelled every metric
(`252ee072`). 040 must **read** the designed chain, not re-derive it.

### Read 037's vocabulary, do not invent one

Revision 1 said `designed_chain_source` is either `metrics` or `assumed-first-chain`.
That is wrong on both counts. 037's `resolve_designed_chain()`
(`04-analyze/script.py:248`) writes exactly three values, and 040 must handle each:

| Value | Meaning | What 040 does |
|---|---|---|
| `manifest-target-chains` | resolved by set difference against the target's recorded chain ids. The good path. | Trust it. |
| `single-chain` | the file holds one chain, so it is the design by construction — a monomer or `motif_scaffold` run. | Accept for self-consistency. **Refuse for the complex path**: there is no target to score an interface against. |
| `assumed-first-chain` | 037 declined to answer and fell back to chain order. | Proceed, say so loudly in the output, and carry the value into the report. |

Inventing a fourth value, or collapsing these three into two, would make 040's own output
unreadable against 037's. Read the string; do not re-map it.

### The fallback is the dangerous case, not the absent file

This is the sharpest lesson available from 037, and it is worth more than the rule it
amends. `ef74646e` found that the `assumed-first-chain` fallback had been in force on
**every real run** of 037, because node 03 recorded `target_chains` by listing every
`label_asym_id` in `target.cif` — which on 4ZQK is the target chain, the chain the contig
dropped, a sodium and two solvent groups. The designed chain was in that list, so the set
difference found no candidate and the fallback fired every time.

**And it happened to be right**, because the design does come out first. So nothing
failed, nothing looked wrong, and the only thing standing between a correct answer and a
silent mis-attribution was a chain order nothing checked.

The rule for 040: a fallback that produces the right answer is still a defect, and the
test that catches it is not a test of the fallback. It is a test that **the good path was
taken** on an ordinary input. §9 requires one.

## 6. Nodes

Five nodes for Phase 1, mirroring 037's shape. Phase 2 inserts one.

### Node numbering

Phase 2's target-alignment node is `01b-align-target`, not a renumbering of 02–05.
Renumbering a shipped workflow invalidates every saved `params.json`, every README
cross-reference and every fixture path, for a cosmetic gain. The letter-suffix form is
already used in this repo (`025/04a_run_vina`, `025/04b_run_gnina`). `01b` also sorts
where it runs: it depends only on node 01's inventory and runs once per run, not per
design.

### 01-ingest-designs

Read the CIFs and the optional metrics. For each design, resolve the binder chain and
the target chain(s), extract both sequences, and record residue numbering for each.

Emit `design_inventory.json`: one entry per design with binder chain id, binder sequence,
binder residue ids **in chain order**, target chain ids and sequences, and
`designed_chain_source` carried through verbatim from §5.

Fails when: no CIFs, a CIF has fewer than two chains for a complex run, or the named
designed chain is absent from the file.

Does **not** fail when `design_metrics.json` is absent — that is the stated-fallback path,
not an error. It fails loudly in the report instead (§8.2).

### 01b-align-target — Phase 2 only

Align the target chain once and cache the result. One target per run, so one alignment
per run.

This is the only node in the workflow permitted network egress, and it declares it in
its `job.toml`. The designed sequences **are** inputs to this node — `design_inventory.json`
carries `binder_sequence` for every design — so there is **no structural reason they
cannot leak from it**. What keeps them out of the payload is `assert_no_designed_sequence()`
immediately before the POST, shown refusing by the `egress-refuses-a-designed-sequence`
fixture. See §6's `01b` entry in §12 for the correction history.

Fails when: the alignment cannot be obtained. A Phase 2 run without a target alignment
must not silently fall back to `single_sequence` and report interface numbers — §4 is the
whole argument for why those numbers would be meaningless.

### 02-build-prediction-inputs

Write, per design:

- `mono_<design>.fasta` — the binder sequence alone, one record. Feeds self-consistency.
  Phase 1 and Phase 2.
- `cplx_<design>.*` — one record, target and binder as two chains. Feeds interface
  scoring. Phase 2 only; the file format depends on the §11.1 spike.

One design per file, always. Never a batch file. The conflation bug in 026 — globbing
every design's scores together and taking the job id from whichever sorts first — is a
direct consequence of batching, and it produces a confident report about a design that
does not exist (`818954e9`).

**Record the chain order in the output, because node 04 depends on it.** The scores JSON
carries no chain boundaries (§2), so node 04 must slice the per-residue `plddt` array by
position. 029 slices `plddt[:binder_length]` because its binder is first; if 040 writes
`TARGET:BINDER` then the binder is the *tail*, and a node 04 that copies 029's slice
verbatim will average the target's pLDDT and call it the binder's. The order is a fact
this node decides, so this node records it and node 04 reads it. Node 04 additionally
asserts that the two recorded lengths sum to the array length (§8.1).

Validate here: residue alphabet, length bounds, chain count. Failing at this node costs
nothing; failing inside the predictor costs GPU minutes — which is why 037 made spec
validation its own CPU node (`37c23bb5`).

Note the inverse of 026's bug: a `:` is **required** in a `cplx_` input and **forbidden**
in a `mono_` one. Check both, rather than checking neither and relying on the predictor.

### 03-predict

Run the predictor once per input file. GPU.

| | Phase 1 (monomer) | Phase 2 (complex) |
|---|---|---|
| `--model-type` | `alphafold2_ptm` | `alphafold2_multimer_v3` |
| `--msa-mode` | `single_sequence` | target-only a3m per §4 |
| `--num-models` | 5 | 5 |
| `--num-recycle` | 3 | **raise it — see below** |
| `--host-url` | not passed | not passed |

Revision 1 specified `--num-recycle 3` on both paths. 026's own pipeline doc records the
value as "`3` for monomers — recommended 6–12 for multimers, set explicitly per run type",
and 029 exposes it as a parameter. So 3 is right for Phase 1 and probably too few for
Phase 2. Recycles multiply wall clock directly, so this is also an input to §11.5 rather
than a free change.

`--model-type` was missing from revision 1 entirely. It is not optional: the multimer
model is what produces `iptm` at all, and running a single chain through it is not the
monomer prediction anyone means. 029 sets `alphafold2_multimer_v3` explicitly.

**Do not pass `--host-url`.** 026 passes it unconditionally, defaulting to
`https://api.colabfold.com` (`026/02_predict/script.py:58`), which is how a workflow
reaches a third-party service without anyone deciding that it should.

Required assertions, each of which exists because its absence produced a silent wrong
answer somewhere in this repo:

- A `cplx_` prediction must come back with the expected number of chains. If it returns
  one, the `:` was dropped somewhere and the result is a monomer masquerading as a
  complex. Fail loudly.
- Weights must be baked into the image and the run must not reach the network.
  §11.1 settles whether that holds.

Per-design timeout, as in 037 node 03, and **by the mechanism 037 arrived at**, not by
`subprocess.run(timeout=...)`: generation spawns workers that go on holding the GPU after
the direct child is signalled, so `755d4af2` moved to `Popen` in its own process group
with a `kill_tree()` that escalates SIGTERM → SIGKILL. A prediction that stalls holds the
device exactly the same way. Budgets differ per path: a 5-model complex prediction is not
a monomer prediction.

**What that mechanism does not cover, measured while building the suite.** A process-group
kill reaches every process still in the group, which is what makes it the right fix for
workers that merely ignore SIGTERM. It cannot reach a process that has left the group. The
suite's first stand-in predictor put its worker behind `setsid`, the worker survived the
kill, and the case failed — correctly, and for a reason that is not a defect in node 03:
catching that would mean walking `/proc` for descendants or running the predictor under a
cgroup, neither of which 037 did or claimed. `colabfold_batch` and JAX do not detach their
workers, so the limit is theoretical for this workflow and is written down rather than
chased. The stand-in now reproduces what 037 actually measured: a worker in the same group
with `trap '' TERM`, which the SIGTERM → SIGKILL escalation ends.

**Verified against the real predictor, in control `C6`.** A 35 s budget against
`colabfold_batch` holding 2357 MiB: 85 predictor process lines sampled mid-prediction, the
process group killed at the budget, **nothing of the predictor alive afterwards inside a
container that outlived the node**, and the device back to 1 MiB. The container has to be
started first and left up for that claim to mean anything — under `docker run` the
container's exit kills everything in it whatever `kill_tree()` did, which is the same
reason the Tier 1 suite reports a gap rather than a pass for this in the image.

**Retaining the output is harder than it looks, and node 03 was getting it wrong.**
`colabfold_batch`'s stdout is a pipe rather than a tty, so it is block-buffered: a
completed prediction leaves a 3 KB captured log and one killed at 35 s leaves **zero
bytes**. The timeout reason therefore read `Last lines: ` with nothing after it — the one
thing a reader needs at that moment. The lines were never lost, because ColabFold also
logs through the `logging` module to its own `<record>_log.txt`, which `collect()` has
already copied into `./outputs` before the reason is built. So the tail falls back to that
file and **names which source it came from**: "the predictor said nothing" and "the
predictor's output was buffered away" are different facts, and a reason that conflates
them is worse than one that admits the gap (§8.7).

The OOM scan had the same blind spot — it only ever read stdout, so an allocator OOM
followed by a timeout was invisible, which is the precise scenario `755d4af2` exists for:
the allocator warns, the job keeps the GPU without progressing, the budget kills it, and
every line that said so dies in the buffer. The fallback file is scanned for the markers
too.

Retain the predictor's output so a failure can be diagnosed rather than inferred
(`755d4af2` for the OOM case; `2359ffa4` for the opposite mistake — 029 discarded
ColabFold output unless the design passed, so a failing funnel could not be diagnosed
afterwards).

Partial failure is recorded per design and does not abort the batch. The manifest records
which designs have no prediction, and the report shows them as failed rather than
omitting them (§8.5).

### 04-score

Per design, compute:

- **`sc_rmsd_A`** — Cα RMSD, refolded binder vs designed binder, after Kabsch
  superposition. Correspondence is by *position in the chain*, established in node 01.
  **Both predictors and the generator renumber**: ColabFold renumbers from 1 per chain,
  and RFD4 renumbers the preserved target chain from 1 in its output, so for a target
  whose label numbering does not start at 1 — barnase in 1BRS starts at 3 — the generated
  structure's target numbering is already shifted from what 037 node 02 conditioned on
  (`ef74646e`). Map explicitly, assert the mapping (equal lengths, 1:1), never match on
  residue number.
- **`plddt_binder`** — mean pLDDT over binder residues, sliced by the order node 02
  recorded, with the length assertion of §8.1.
- **`plddt_target`** — the same for the target residues. **Diagnostic only: no threshold,
  no contribution to pass or fail.** This is not optional and it is not padding. 029 added
  it (`2359ffa4`) after its absence caused a wrong diagnosis: the interface filters were
  read as unreachable because the receptor had been predicted blind, and the receptor
  pLDDT needed to test that had to be computed by hand, outside the pipeline. Given §4,
  a badly-modelled target is 040's single most likely cause of bad interface numbers, so
  the number that distinguishes it is a first-class output.
- **`iptm`** — interface pTM from the complex prediction. Phase 2 only.
- **`pae_interaction`** — mean PAE over the off-diagonal blocks between target and binder,
  taken in both directions and averaged. Phase 2 only.

Merge with 037's metrics when present, **keyed by design name, never by position**
(`818954e9`; 026 takes its job id from whichever scores file sorts first).

A metric that could not be computed is `null` with a recorded reason. It is never 0.0 and
never `inf` — see §8.7, which is a defect 029 carries today.

### 05-filter-and-report

Apply thresholds, rank, emit `passing_sequences.fasta`, a metrics table and an HTML
report.

Every metric that gates a decision is a rendered column, not a log line and not an
embedded JSON field (`179003b9`: 037's node 04 warned about an unfolded design in the log
while the report rendered it as an ordinary row). Designs that failed prediction appear
with blank metrics and a stated reason.

Ordering: node 04 sorts, node 05 inherits, so there is one source of order
(`179003b9`, `e8326b55`). Sort **numerically**, not lexicographically, or `design_10`
lands between `design_1` and `design_2` (finding #51). Designs carrying workflow-037's
`steric_clash` flag sink below the rest, numeric order kept within each group — see the
subsection at the end of §7 for why that is a sink and not a gate.

The report says what its order means. 040 is allowed to rank — that is the point of it —
but only on a calibrated metric, and until §12's Phase 3 runs, `pae_interaction` is
presented as a value with a provisional band rather than a gate (§7).

Renderers are isolated and provenance is drawn first. 037's report could lose its
screening disclaimer entirely when offline, because Plotly comes from a CDN and the
exception aborted the rest of the script, taking the run-info block with it
(`cb418341`).

**Amended during the build.** Isolating renderers is the fix 037 reached for, and it is
not the strongest one available: the parts of this page that matter are written as **static
HTML, server-side**, so no arrangement of a missing CDN, a disabled script or a hostile
cache can remove the provenance block, the biosafety notice, the thresholds or the metrics
table. JavaScript is enhancement only — sorting the table — and is still wrapped in 037's
`RENDERERS` loop, so the pattern is carried rather than discarded. A side benefit that
matters for the suite: the offline case is now checkable by reading the file instead of by
driving a browser.

**Amended during the build: `top_n` does not embed structures.** Revision 1 had it mean
"structures embedded in the report". It means the size of the shortlist the report
highlights, and every design is still in the table.

The reason is worth more than the feature. What a reader wants is the refolded binder laid
*over* the designed one, and that is not a structure, it is a **superposition** — node 04's,
the rotation it already computed to produce `sc_rmsd_A`. A viewer here would either
re-derive it, which is §8.1 exactly, or show two structures in unrelated frames and invite
the reader to eyeball an RMSD, which is worse than showing nothing because it looks like
evidence. It would also cost two passthroughs: the PDBs reach node 04 and stop there.

So Phase 1's report carries numbers and provenance, which is what §7 says its job is while
the ranking metric is uncalibrated. Writing *superposed* coordinates out of node 04 and
viewing them here is a well-scoped later change, and it belongs with Phase 3, where there
is something calibrated to look at.

The biosafety statement from 037 travels into every artifact here. A sequence that has
passed validation is *more* likely to be synthesised, not less, so the screening notice
matters more at this stage than at generation. Two mechanical constraints on the tag,
both learned the hard way in `7709809b`: no leading `;` comment banner, because Biopython
1.87 raises on comment lines; and no colon in the tag, because a colon in a record id or
description is read as a chain-break marker. The second is sharper here than in 037,
since 040 uses colons deliberately in its `cplx_` inputs.

## 7. Metrics, thresholds and their provenance

Thresholds are **defaults to calibrate**, not truth. Each is recorded in the output
alongside the value so a reader can re-filter without re-running.

| Metric | Default | Source | Caveat |
|---|---|---|---|
| `sc_rmsd_A` | < 2.0 | common self-consistency convention in the design literature | scale-dependent; a 30-mer and a 150-mer should not share a cutoff — but length is **not** the defect, see the dominance result below |
| `plddt_binder` | > 80 | standard AF2 confidence banding | **may reject, never admit** — measured: 115 alanines score 95.8 (§8.6) |
| `pae_interaction` | < 10 | Bennett et al. 2023, the strongest in-silico discriminator they report | **see below** |
| `iptm` | > 0.5 | AF2-multimer convention | weaker than `pae_interaction`; secondary |
| `plddt_target` | none | — | diagnostic only; never gates |

029 runs the same four thresholds with `min_iptm = 0.6`, `min_plddt_binder = 80.0`,
`max_pae_interaction = 10.0`. Where 040 chooses a different number it should say why, so
two workflows in one repo do not quietly disagree about what a good design is.

**The `pae_interaction` caveat is important and must be in the README, not just here.**
The published cutoff comes from protocols using *AF2 initial guess* — the predictor is
given the designed complex as a starting point, which sharply improves discrimination.
Vanilla ColabFold does not do this. The number will therefore not transfer unchanged.

And it is now clear that it will not transfer for a second, independent reason: §4's
measurement shows the metric's floor is set by how well the **target** was modelled. Any
cutoff carried over from the literature assumes a well-modelled target. `8e4772a7` is the
cautionary case — a target modelled at ~42 pLDDT moved the floor from 7.6 to 15.4 Å and
made a threshold of 10 unreachable for every design in the batch, which read as "all
designs are bad" rather than as "the target was never modelled". Until Phase 3's
calibration exists, present `pae_interaction` with a provisional band and always beside
`plddt_target`.

**Do not ship a threshold that has not been measured against something.** 037's
compactness check was first drafted at 1.5 and would have fired on three real monomer
designs sitting at 1.44, 1.46 and 1.49; running it across the archive before shipping is
what caught that (`fd75d77b`). The same discipline applies to all four numbers above.

**Narrow every claim to what was measured.** 037's compactness ratio was presented as a
folded-or-not verdict until `7968abeb` measured it against real structures and found it
flags a textbook α-helix at every length in the default binder range — spectrin at 2.27,
tropomyosin at 6.35, where a straight chain is 6.3. The threshold survived; the claim was
narrowed to "not compact for their length". For 040: `sc_rmsd_A` under a cutoff means the
sequence recovers its own backbone. It does not mean the design binds, and the report must
not imply it.

### The gating pair cannot be calibrated, and that is measured

Measured 2026-12-14 on a real 037 batch — 24 RFD4 designs against the vendored PD-L1
target, both phases, written up in `tests/reference/real-batch-24design-5o45.md`. Three
findings bear directly on the numbers in the table above.

**`plddt_binder` adds nothing to `sc_rmsd_A`.** On the batch, `sc_rmsd_A ≤ 2.0` alone
admits 20 of 24; `plddt_binder ≥ 80` alone admits 21; together they admit the same 20.
One design is caught by RMSD and not pLDDT; the converse set is empty. This is §8.6 from a
second direction — `C4`'s 115 alanines at 95.81 said the metric cannot admit, and the real
batch says it does not reject either.

**`sc_rmsd_A` is blind to a binder occupying the target, and this is now measured rather
than argued.** `design_4` scores **0.2832 Å and 96.97 pLDDT** — fifth best in the batch —
while 037 flags its chains as passing through the target at inter-chain CA-CA < 3.8 Å. The
shipped gate ships it. It cannot do otherwise: the monomer prediction never sees the
target, so the metric is blind to this failure by construction.

**Length normalisation does not fix the `C13` false negative, and neither does any other
cutoff.** The obvious repair for `C13` — a deposited binder rejected at 5.1410 Å / 74.40 —
is the scale-dependence this table already names. It was fitted across `C12` (60 res), the
24 designs (59–120) and `C13` (124). Six forms were tried and all six have a feasible
window on the labelled controls alone; none survives the batch. Admitting `C13` while
rejecting `design_6` (3.2719 Å at 100 res, chains through the target) requires
`f(124)/f(100) > 1.5713`, and the largest of the six reaches 1.5376. It needs `f` growing
faster than `N^2.07`, which is a different metric and not a length correction.

The dominance argument closes it independently of functional form:

```
C13        sc_rmsd_A  5.1410   plddt_binder  74.40     deposited, crystallised, published
design_6   sc_rmsd_A  3.2719   plddt_binder  75.71     037: inter-chain CA-CA < 3.8 A
```

`design_6` beats the real binder on **both** gating metrics simultaneously, so every gate
monotone in the two — every threshold pair, every normalisation of either, every weighted
combination — admits `design_6` whenever it admits `C13`. Calibration moves a boundary; it
cannot repair an ordering.

Two honest limits on that. `design_6`'s label is 037's geometry heuristic, not an
experiment, where `C13`'s is a crystal structure; the labels are not of equal quality. And
if `design_6` is not genuinely bad, the gate has no demonstrated true positive instead.
Neither reading rescues the pair.

What did separate, on every labelled point available, is `iptm` and `pae_interaction`:
they classify `C13` and `C14` correctly, and on the batch neither interface threshold
admits either clashing design. That is where §12's Phase 3 should aim — and it is blocked
on labels rather than on compute, because `C13` is the suite's only positive.

### What 040 does with 037's clash flag, and why it is a sink and not a gate

037 already measures the collision the gating pair is blind to. Its node 04 records
`min_interchain_ca_distance_A` and sets `steric_clash` when the closest inter-chain
Cα–Cα falls below a covalent Cα–Cα bond length, which is backbone passing through
backbone rather than a tight interface. 040 **reads both** — the verdict and the distance
— and recomputes neither, so the 3.8 Å threshold is stated in exactly one place in the
repo (`CLAUDE.md`).

Node 04 sinks a flagged design to the bottom of the order and leaves `passes` alone. Three
reasons, in order of force:

1. **It cannot gate honestly.** `design_metrics.json` is an *optional* input: node 01
   warns and carries on without it, which is the stated-fallback path and not an error.
   A threshold built on an absent file admits everything and can never be shown refusing,
   which is §8.13 exactly. Sinking is the strongest claim that stays true when the input
   is missing.
2. **The evidence for it is n=2.** Two designs in one 24-design batch. There is no
   measured false-positive rate, and a design dropped before the predictor leaves no
   metrics against which the drop could be checked — the same §8.17 trap Phase 3 is in.
3. **Gating it would hide the finding.** `design_4` is this workflow's sharpest measured
   result: the gate ranks it near the top at 0.2832 Å and 96.97 pLDDT and its chains pass
   through the target. A pre-predictor skip would remove it from every future batch while
   leaving the dominance result untouched — suppressing the symptom that proves the
   diagnosis.

Carrying the distance is not decoration. 037 computes the verdict as `min_distance is not
None and min_distance < 3.8`, so a design whose inter-chain distance could **not be
measured at all** — a monomer, a target chain that did not resolve — comes back `false`,
reading exactly like a design measured and clean. The distance beside it is what separates
the two, and node 04 warns separately when a `false` has no number behind it. The boolean
alone is also unauditable: a reader cannot tell a design that missed by 0.01 Å from one
that missed by 3.

Enforced by `clash-sunk-at-12`, which puts the clash on `design_0` — first in numeric
order, so the sink has the whole table to travel — and refuses to pass unless the flagged
design still clears both gating thresholds, since `passes` staying true is the whole
difference between sinking and failing.

## 8. Defect classes from 037 and 029 that 040 must not repeat

037 took roughly sixty fix commits to make six nodes honest. Most of those fixes are
instances of a dozen or so classes, and 040 is positioned to repeat nearly all of them.
This section is the pre-build checklist.

### 8.1 Do not re-derive what an upstream node already decided

The repo's `CLAUDE.md` names this as the recurring defect class, and 037 fixed it at least
four times (`252ee072`, `ef74646e`, `179003b9`, `f8262f20`). Every instance looked like an
ordinary answer.

040's exposures, in order of likelihood:

- **The designed chain.** Read `designed_chain` (§5). Never chain order.
- **The chain order in the prediction input.** Node 02 decides it; node 04 reads it. The
  scores JSON has no chain boundaries, so a wrong slice silently averages the wrong
  chain's pLDDT. Assert `len(plddt) == n_target + n_binder` before slicing, and fail if
  it does not — that assertion is the only thing standing between a position assumption
  and a plausible wrong number.
- **Residue correspondence for RMSD.** Established in node 01, asserted in node 04.
- **Pass/fail.** Decided once, in node 04, and carried. Not recomputed in node 05 from
  the thresholds. `179003b9` is explicit about why: two nodes applying the same rule
  eventually disagree about the same design.

### 8.2 A fallback that gives the right answer is still a defect

§5 tells the story: 037's first-chain fallback was in force on every real run for weeks,
and was right every time. Carry `designed_chain_source` into the report, not just the
manifest, and test that the good path is taken on an ordinary input (§9).

### 8.3 Exit codes see nothing

All ten of 037's fixture entries exited 0 on nodes 01 and 02 before its suite existed.
The first run of real checks found twelve defects, **none of which moved an exit code**,
because the failure mode for a bad input shape is silence (`13153c89`).

040's equivalents: a prediction that returns a monomer where a complex was asked for; an
RMSD computed against a mis-mapped residue range; a pLDDT slice off by the target's
length. All exit 0. All produce a number. Assert against a measurement of the input, with
a parser that is not the one under test — 037's `probe_entry.py` parses `_atom_site` by
hand for exactly this reason.

**And the inverse, found in 040's own Gate B judge.** `report_controls.py` crashed on a
provenance field one control did not carry. The `KeyError` landed after the results table
and before the verdict line, so the control run's `VERDICT.txt` is a file that reads like
a complete report and contains **no verdict at all** — correct numbers, absent conclusion,
and the only signal a non-zero exit nobody was reading. Then the fix for it had the same
shape pointed the other way: the provenance gate iterated the records that existed, so a
*deleted* record produced no row and passed while a *partial* one was refused.

Both say the same thing. **A thing that is absent generates no output to inspect**, so a
report has to enumerate what it expected and name what is missing, and a judge's verdict
has to be reachable even when part of the report fails. `tests/falsify_controls.sh` exists
because neither defect was visible by reading the code; both turned up the first time the
judge was asked to refuse something.

**A third instance, and this one got past both of node 03's success checks at once.** Node
03 keyed its scratch input directory on `design` alone, so the mono and cplx arms of one
design shared it and the complex invocation ran a second query over the designed binder's
bare fasta. ColabFold logs a per-query MSA failure and **continues**
(`colabfold/batch.py:1460-1462`), so the process exits 0 *and* the surviving query still
writes its `rank_001` files. Node 03 checks the returncode and then checks for `rank_001`.
Neither can see a query that was skipped, because the evidence of the extra query is only
in the predictor's own log and in the staged directory. It ran in all three Phase 2
control runs, run 3 — the run Gate B Phase 2 was declared on — included, and the record in
`tests/reference/tier2-phase2-controls.md` said "nothing here is a crash being read as a
result" for three weeks.

The lesson this adds to the two above: **two checks that are both downstream of the same
artifact are one check.** Returncode and `rank_001` presence both only ever look at what
the process left behind, so anything that leaves the expected artifact behind satisfies
both. The check that caught it reads the *input* the node staged, before the predictor
runs — a different side of the operation entirely, which is the same "parser that is not
the one under test" rule applied to a directory instead of a file.

### 8.4 A check that passes for the wrong reason is worse than no check

It is also evidence, which is what makes it worse. Four instances in 037:

- A log scan for component `NA` matched inside `NAG` and inside the string `nan`
  (`0e7c4881`).
- Checks matched prose in `report.html`, where node 05 explains its columns — so every
  column label appears in the file whether the column was built or not, and the checks
  passed either way (`bf84359b`). They read the report's own `DATA` payload now.
- A check matched the exact wording of a warning, so rewording it broke the check while
  the behaviour was unchanged (`7968abeb`).
- A check asked for a message that was itself wrong, and so would have failed the
  corrected node (`bf84359b`).

Rules for 040: assert on structured output and numbers, never on rendered prose; and
**verify every check is non-vacuous** by suppressing the behaviour and confirming the
check fails. 037 did this explicitly and recorded it in the commit message. In 040 this is
mechanical: `tests/check_fixtures.py` corrupts the artifact tree ~35 ways and requires
every passing check to fail under at least one corruption. That pass immediately found one
vacuous check and one corruption that was a no-op, both in the suite itself.

**A fifth instance, found in this spec, in revision 1's own test plan.** §9 asked for a
native validated complex as the positive control. It is the most defensible-sounding
choice available and it is wrong, because §4 — five sections earlier, in the same
document — fixes `msa_mode = single_sequence`, which is the mode a native protein cannot
be predicted in. Measured on the GPU: 4ZQK PD-1 49.33 pLDDT, 1BRS barnase 43.09.

This is the class pointed at a *control* rather than at a check, and the mechanism is the
same: **"use a real experimentally validated structure" is unimpeachable in the abstract,
so no one took it back to §4 to see whether it was being predicted in a mode it could
survive.** A control inherits every assumption of the pipeline it runs through. Choosing
it by its pedigree rather than against those assumptions is how a control ends up
measuring the settings instead of the thing.

What caught it was adding the control that distinguishes the two explanations — `C12`, a
designed positive. Without it, "the positives failed" is equally consistent with a broken
scorer; §9 records both.
**A sixth and a seventh, both from control `C6`, and the sixth is the most instructive
instance in this list because the check was correct.**

`timeout_message_carries_output` requires the predictor's own output in the recorded
timeout reason, and it passed. It passed because `STANDIN_SIGTERM` prints to stdout and
flushes line by line. The real `colabfold_batch` writes to a *pipe*, so its stdout is
block-buffered, and a process killed at 35 s takes the whole buffer with it: a completed
prediction leaves a 3 KB captured log, a killed one leaves **zero bytes**, and the reason
read `Last lines: ` with nothing after it.

Nothing was wrong with the check's logic. **The stand-in was not a stand-in for the thing
it stood in for**, on the one axis the check cared about. A stand-in is a claim about the
real tool's behaviour, and that claim needs the same scrutiny as an assertion — which is
easy to forget, because the stand-in lives in the harness and reads like scaffolding. The
answer was a second stand-in (`STANDIN_SILENT_LOGFILE`) that reproduces the buffering, and
a case that requires node 03's stdout capture to be genuinely zero bytes, so it cannot
quietly become a test of the ordinary path.

The seventh is the plainer kind, in `C6`'s own judge. It sampled processes with
`docker exec ps`; the image has no `ps`; the listing therefore held
`OCI runtime exec failed: ... executable file not found`, with no process lines in it, and
the judge read that as "nothing of the predictor survived" and **passed the single most
important claim in the control**. It now uses `docker top` and refuses any listing it
cannot show to be a listing — a listing that could not be taken is not an empty listing.

Both were found by running the thing against reality rather than by reading it. That is
the only method in this list that has ever worked.

**An eighth, and this spec was the one that got it wrong.** §11.1 closed the Phase 2 gate
partly on the words "`coverage.png` written, so an MSA was really consumed". ColabFold
writes that plot from the *parsed* alignment, before `max_seq` is applied, so it attests
that the a3m was read and not that the model ever saw it — and under
`--msa-mode single_sequence` the model sees exactly one sequence. The artifact that looked
like proof of consumption is produced identically whether or not consumption happened.

This is the class at its most expensive, because the wrong conclusion was **written into
the spec as a closed gate** and the whole of Phase 2 was built on top of it. What caught
it was not re-reading the sentence; it was reading `colabfold.batch`'s source while
implementing node 03, and then measuring both arms (`tests/probe_msa_clamp.sh`). The rule
this adds to the list: **an artifact is evidence of the step that writes it, and of
nothing downstream of that step.** Ask what writes the file before treating its existence
as a result.

**A ninth and a tenth, both found the first time the complex path's cases ran.** Neither
was visible by reading the check.

`fusion_disclosed` searched `prediction_inputs.json` for the substring `fus`. The payload
carries a `fusion` key whether or not anything was fused, so the check was satisfied by
the key's own name and would have passed a node that folded a gapped target in silence.
It now counts the numbering gaps node 01 measured and requires each one's boundary
residues to appear in the disclosure — and the corruption that falsifies it empties the
`fusion` list while leaving the gap and the complex intact, so the check fails for its own
reason rather than because the case stopped being a gapped target. **Order the
corruptions**: falsification stops at the first one that flips a check, so the first one
that flips it decides what the record says it establishes.

`_argvs` keyed its dictionary on the design name. On the complex path node 03 runs each
design twice, monomer through `alphafold2_ptm` and complex through
`alphafold2_multimer_v3`, so one silently replaced the other and whichever survived was
the argv every argv check then read. `--model-type` would have been compared against the
wrong path's value, passing or failing a correct node according to manifest order alone.
This is §8.16's shape as much as this one's: the case reported a gap, the first suspicion
was the node, and the defect was in the harness.

### 8.5 A design that failed must appear as failed, not vanish

026 drops what it cannot score. A report that omits failures reads as a batch where
everything worked. Node 05 renders failed designs with blank metrics and a stated reason.

### 8.6 Metrics computable on garbage look ordinary

This is 037's reason for existing in the shape it has, and 040 inherits the trap rather
than escaping it. `sc_rmsd_A` is computable on a prediction that converged on nothing;
`iptm` is a number whatever went in. The only defence is a negative control that must
score badly (§9).

**Measured, while building the Tier 2 controls.** The argument had never been run against
real structures. It has now. `C1` is PD-1 from 4ZQK with its own sequence on its own
backbone; `C3` is the same backbone with the same residues **permuted**. Through
workflow-037's node 04 they are not merely similar, they are identical on every column it
reports:

| | length | hydrophobic | net charge | Rg (Å) | compactness | contacts | min Cα (Å) | clash | breaks |
|---|---|---|---|---|---|---|---|---|---|
| `C1` native | 115 | 0.478 | −1 | 13.58 | 1.02 | 17 | 5.77 | no | 0 |
| `C3` scrambled | 115 | 0.478 | −1 | 13.58 | 1.02 | 17 | 5.77 | no | 0 |
| `C4` poly-alanine | 115 | 1.0 | 0 | 13.58 | 1.02 | 17 | 5.77 | no | 0 |

A permutation preserves composition, so even the composition columns do not move; `C4`
differs on two of ten and is otherwise the same structure. 037 cannot distinguish a native
binder from a scramble of it **at all**, and says so about itself — this is the measurement
behind that claim rather than an inference from it. Which is the case for 040 existing,
and also the reason `C3` is kept separate from `C4`: a scorer could plausibly be caught
out by a sequence with the right composition and not by one with the wrong composition.

**And measured for 040 itself, which is the half that matters here.** The paragraph above
says 037 cannot tell a native binder from a scramble of it, and offers 040's structural
metrics as the answer. One of those two metrics does not survive the same test:

| | `sc_rmsd_A` | `plddt_binder` |
|---|---|---|
| `C12` designed, the one passing design | 0.9272 | 95.05 |
| `C4` 115 alanines | 49.0800 | **95.81** |

**A sequence encoding nothing scores higher than the real design on `plddt_binder`**, and
clears §7's 80.0 threshold. This is the class in its sharpest form: the metric computable
on garbage does not merely look ordinary on garbage, it looks **excellent**, and it is a
gating metric. `sc_rmsd_A` is the one that discriminates, by a factor of 50.

The reason is not a defect in the metric but a limit on what it means. pLDDT is confidence
in *a* fold; poly-alanine genuinely does make a confident helix. Only `sc_rmsd_A` asks the
question this workflow is for — whether the fold is *the designed one*. Hence: `plddt_binder`
may reject, never admit (§9).

### 8.7 Never default a missing metric to a number

029 does this today, in two places: `scores.get('iptm', 0.0)` and `pae_interaction =
float('inf')` when the matrix is absent. A monomer prediction has no `iptm`, so 0.0 reads
as a measured bad interface; `inf` fails the threshold, so a missing measurement is
rendered as a verdict. Both are indistinguishable from a real result downstream.

040: `null` plus a recorded reason. Never a sentinel that survives into a comparison.

**Amended during the build.** The rule has a second half that was not written down and
was therefore half-implemented. Node 04 filled `null_reasons` on the branch where the
prediction was recorded as failed, and left it empty on three other early returns — no
manifest entry, a prediction recorded `ok` that named no rank_001 files, and a PDB that
would not parse. Each of those set the row's own `reason` and nothing per metric, so
`design_scores.json` carried a blank `plddt_binder` with nothing beside it: null, and
unexplained, which is the exact state this section exists to forbid. Found by the suite's
`no-score-file-is-failure` case, which is the only one of the four that the fixtures
reach. Fixed by making the three branches go through one `bail()` that writes the row's
cause into every metric's reason, so a branch added later cannot forget. The lesson is
that "a null carries a reason" has to be enforced in one place, not restated at each exit.

### 8.8 Refuse non-finite parameters by name

`numeric_param()` in 037 accepted `nan` and `inf`. Neither is caught by a range check,
because every comparison against `nan` is false: it passed "must be positive" and passed
"outside the expected range" without a warning, then made every distance test false, so
the node reported no contacts on a structure that has plenty (`55edd8fc`).

040 has four float thresholds, all of them compared against measurements. Reuse 037's
`int_param()` / `bool_param()` / `numeric_param()` shape, including the detail that every
bad parameter must fail the same way — `975ab379` exists because 037 added two clean
parameters and left two raw `int()` casts ten lines above them, so a typo read as the
workflow crashing.

### 8.9 Declare each shared parameter once

029's node 05 declared `receptor_chain = "B"` while the workflow declared `"A"`, and
Silva's TUI and headless runner differ in whether a node's `job.toml` defaults are
synthesised for overlay. In the TUI, node 05 inherited the workflow's `"A"`,
`PARAM_BINDER_CHAIN` was never set, and **every design was scored against itself** —
`prodigy --selection A A` (`72e3a492`). The fix was to recognise that neither value was
ever configuration and make them module constants.

040: declare shared parameters at workflow level only. Anything not genuinely
user-configurable is a module constant, not a parameter with a default in two places.

### 8.10 Declare resources, and never have two dependencies write the same filename

`[resources] gpu = "required"` on node 03, `"none"` elsewhere, `schema_version = "1.1"`
(`7eee47a8`). Note the trade-off `97a16f7c` records: under silva 0.5.0, whose schema
cannot see `[resources]`, `use_gpu = true` is the only thing that passes the device
through, so the GPU node carries both keys and accepts one cosmetic note under 0.6.0.

And the contract bug an end-to-end run passed only by luck: 037's node 03 depended on
both 01 and 02, and both wrote `target.cif`. Silva copies every dependency's outputs into
the dependent's inputs, so which file survived was down to iteration order — harmless for
three of four tasks and fatal for the fourth (`7fba161c`). Declare the minimum edges, and
never let two dependencies write the same name.

**And declare every file a node writes, because Silva copies the declaration and not the
directory.** 040's own instance, found on 2026-11-21: node 02 wrote `mono_*.fasta`,
`cplx_*.fasta`, `pairedmsa_*.a3m` and `prediction_inputs.json`, and its `job.toml`
declared the first and the last. Nothing complained. `silva validate` reported "6 job(s)
ok" — it checks that the declarations are well formed, not that they match what the code
writes, and nothing in the chain can check that. The node passed standing alone, because
standing alone it writes into its own `./outputs/` and everything is there. A hand smoke
test passed too, because it copied `n2/outputs/*` wholesale. On a real Silva run node 03
would have received the monomer input and nothing else, found no complex to predict, and
reported a clean monomer-only success for a run that had asked for interface scoring.

What caught it was the suite's harness reading those globs out of `job.toml` rather than
carrying its own copy. That choice was made for this reason and written down before it
paid off, and it generalises: **a harness that restates a contract cannot test it.** Any
harness copy of a port list, a parameter default or a filename convention goes on agreeing
with itself after the thing it describes has changed.

### 8.11 Guard before rewriting, and make it idempotent

029's `swap_binder_to_chain_a` flipped A and B unconditionally and was not idempotent, so
re-running the node over a non-empty output directory swapped already-swapped files back
and put the receptor on chain A. This is not hypothetical: it fired during a GPU smoke
test, on a directory left behind by an earlier run (`4d1a523e`). The guard now asserts the
chain letters and lengths *before* the file is rewritten, so a refusal leaves the input as
it was.

040 rewrites nothing upstream, but node 02 and node 03 both write per-design files into
directories that may hold output from an earlier run. Re-running must be safe or refused.

### 8.12 Do not trim a gapped target, and disclose the fusion

`8e4772a7` in full: trimming a gapped receptor to the single segment carrying the epitope
was argued for on the grounds that ColabFold cannot express a gap inside a chain, so
folding the fragments concatenated presents two lobes as bonded. The argument was never
measured against the alternative, and it was wrong — ~42 pLDDT trimmed versus 81 whole.

040 folds the target chain whole and **warns that each internal break is fused rather than
cutting around it**. The fused junction is a real defect, kept knowingly, and the README
says so. 037's targets come from RCSB, so disordered gaps are ordinary, not exotic.

### 8.13 A guard that cannot be shown refusing is not a guard

And one that refuses everything is not one either. 037's suite has a `rejections` section
asserting both the exit status and that the refusal gives the stated reason, plus one
entry proving a legitimate override is still accepted (`4b1a611a`, `b6b741e9`).

### 8.14 A bundled example must be what it says it is

029's README described its benchmark as IL-7Rα and cited hotspots to Watson et al. 2023.
PDB 2B5I is the quaternary IL-2 receptor complex; chain A is interleukin-2, and the string
"interleukin-7" does not appear in the file. The documented hotspots were residue numbers
from a different protein, and they "passed validation because they exist, not because they
meant anything" — one of them was not in the deposited coordinates at all (`11ddf044`).

040's positive controls carry more weight than a demo input: they are what calibrates the
thresholds. Verify by measurement which chain is which and what the binder actually is,
and record the measurement beside the fixture, as 037's `fixtures.json` does with its
`evidence` strings.

### 8.15 Documentation is part of the change

The repo's `CLAUDE.md` is explicit, and 037 has three commits whose entire content is
catching up (`b1456f2c`, `4757ebfe`, `b0baa35e`). `b1456f2c` is the instructive one: four
places in one README described the node 06 handoff, three correctly, and the wrong one was
the paragraph a reader meets first. Following it hands 026 every design at once and gets a
conflated report — the exact failure two earlier commits existed to prevent.

For every behaviour change in 040: the node README section, `tests/README.md` and its
known-gaps list, `tests/fixtures.json`, the node's `job.toml` inputs/outputs/hints, the
module docstring, and `workflows/CHANGELOG.md` + root `README.md` + `apps/applications.json`
when the workflow is registered. Same commit.

### 8.16 When a test fails, suspect the harness first

Building 037's downstream fixtures, the target was placed at a fixed 14 Å, which at
design length 30 left a 2.6 Å gap — so all three designs came out flagged as clashing and
the case appeared to show node 05 failing when node 05 was correct (`669f4ae9`). The
separation is now measured from the design's own extent.

040's synthetic predictions have the same shape of risk: a fixture that "proves" the
scorer wrong is more likely to be a fixture with the wrong geometry.

### 8.17 A control built on an unmeasured assumption tests the assumption

§8.1 says do not re-derive what is already known. The mirror of it is worse and harder to
see: do not *assert* what is not known and then build a gate on top of it.

`run_controls_phase2.sh` was built on the premise that **separation survives a depressed
baseline** — that if the positive and the negative are modelled under the same handicap,
the positive still comes out ahead by enough to read. Nobody measured that. It was measured
by running the control, and it is false: with the target floored at 38.28 pLDDT by an
uninformative 9-row alignment, `iptm` came out 0.0900 for the native complex and 0.1700 for
the shuffle. Both numbers are the floor, and which one is larger is noise.

The cost is not just a wasted run. For as long as the premise went unexamined, a NOT MET
from this control was going to be read as "040 cannot score an interface", which is a
different and much more expensive conclusion than the true one.

**The contradicting measurement was already in this document, in the section that
specified the control.** §11.1's own table, same a3m, same seed, both arms offline:
`iptm` 0.120 with the synthetic alignment against 0.270 without it. §11.1 wrote the
conclusion down too — *"a tiny, synthetic, heavily gapped MSA can be worse than none"* —
and then declined to draw it, on the correct narrow ground that the finding there was the
*difference* and not its sign. Narrowly right, and it left a measured warning sitting
unused two sections above a control that depended on the opposite being true.

§4 held the other half: a 38.4 receptor-side pLDDT at `single_sequence`, which is the
38.28 this run reproduced. And §9's Phase 1 finding 2 is the identical error about the
*binder* — native positives run at `single_sequence` could not work, and §4 had said why
in advance. The Phase 2 script was written **after** that finding was filed and repeated
it about the target. A lesson that only applies to the example it was learned on is not a
lesson.

So this was not a gap in the evidence. It was a gap in reading the evidence already
collected, which is §8.1's failure mode wearing the opposite coat: the premise felt like
background rather than a claim, so it was never looked up.

Two practical rules come out of it:

- **Write down what a control assumes about its own inputs, next to the control.** The
  premise here was never stated anywhere, which is why it was never checked.
- **A control needs an arm that distinguishes "the thing under test is broken" from "this
  control cannot tell".** Phase 1 had `C12` for exactly that and it was decisive. Phase 2
  has no equivalent, and until it does, a Phase 2 verdict is uninterpretable in the
  direction that matters.

### 8.18 Two specifications of one rule will disagree, and the one nothing executes loses in silence

`C13`/`C14` was pre-registered in `1a5eb76a` and the pre-registration said, in writing,
that a well-modelled negative is expected and that *"what matters is `iptm`, not the
negative's pLDDT."* The judge that grades the same control, committed earlier in
`a39468a7`, floored **both** chains of **both** roles, so it required exactly the thing the
pre-registration said was not required.

Both were in the repo at the same time. Both predate the run. Neither is wrong about its
own intent. `silva validate` cannot see a contradiction between prose and code, no test
failed, and nothing surfaced it until a run finally produced the case that distinguishes
them: a negative whose binder sat at 32.35 while everything else cleared the floor. The
executable specification won by default, because it was the only one that ran.

This is not a documentation lag. A pre-registration *is* a specification of the gate, with
the specific job of being written before the data so the gate cannot move afterwards. When
it and the judge disagree, the project has two gates and will silently apply whichever one
happens to be code.

Three rules:

- **A pre-registration and the check that grades it are one artifact with two halves. Write
  them in the same commit and read them against each other before the run, not after.** The
  reading takes a minute. Here it would have been the minute that mattered, because the
  contradiction was legible on the page the whole time.
- **State an output-shape convention as a biconditional.** This judge's rule was "every
  refusal prints as a `  - ` bullet", and `falsify_controls_phase2.sh` quotes the first such
  bullet as the reason a mutation was caught. Adding a `  - ` bullet for something that is
  *not* a refusal — a stated limit on the verdict — made the falsifier record all ten
  mutations of the `C13` run as caught because of the honest run's own floored negative.
  **The refusals were real and every reason on the record was fiction.** That is §8.4 moved
  into the reporting layer, where it is harder to see because nothing failed. Third time
  this seam has produced a wrong record; the first two were refusals that did not use the
  shape, this one was a non-refusal that did, and the fix both times was the writer, not
  another grep in the reader.
- **A post-hoc narrowing of a gate must be tested against the run that motivated the
  gate.** §8.17 warns against moving a goalpost after seeing the data, but it does not say
  how to tell a correction from a rescue. This does: if the narrowing would also rescue the
  earlier failure the gate was written for, it is the rescue. Run 2's floored chain is
  `C8`'s binder and `C8` is the **positive**, so narrowing the floor to exempt the
  *negative's* binder provably leaves run 2 `NOT INTERPRETABLE`. That is now a required
  regression with a mutation of its own, and it is the only reason the narrowing is
  defensible rather than convenient. Pair it with the inverse check: an exemption that
  nothing can be shown *granting* is not a decision, it is a gap, so
  `falsify_controls_phase2.sh` has a `permit()` arm that fails both if the judge refuses
  the exempt case and if it accepts it without disclosing the limit.

**Both rules were then followed, and the error landed again anyway.** The real-MSA run's
expectations were pre-registered with provenance, as the first rule asks. The primary claim
held exactly — `plddt_target` 38.28 → 85.42 against §4's predicted 83.7. `iptm` still did
not separate, because the **binder** was on the floor at 38.55, and the pre-registration
had required only the *target* to be modelled.

`8e4772a7`'s rule is **symmetric over the two chains**. The condition derived from it was
not. It was derived from the symptom in front of me — run 1's floored target — rather than
from the rule, so it could not tell "the scorer failed" from "the other chain is floored",
which was the only distinction it existed to make.

So a third rule, and it is the one with teeth:

- **Derive a control's conditions from the rule, not from the last failure.** Writing the
  premise down is necessary and does nothing to make it complete. If the governing finding
  is symmetric, the condition must be symmetric; if it quantifies over both chains, so must
  the check. The two weaker rules above are about recording assumptions. This one is about
  where they come from, and it is the only one that would have caught this.

Counted plainly: this is the same error three times, about a different chain each time —
Phase 1's native binder (§9 finding 2), Phase 2's synthetic target (above), Phase 2's
native binder (here). It is enforced now rather than remembered:
`report_controls_phase2.py` applies the modelled-chain floor to both chains of every
control and returns `NOT INTERPRETABLE` instead of a separation margin when either is
below it.

**A further instance of this section's defect class — not of the chain-symmetry error
above — found 2026-12-14, and this one was about a security property.** Node 01b's
`job.toml` comment once claimed that the inventory being its only input was "the structural
reason a designed sequence cannot leak from the only node that touches the network". That
is false — `design_inventory.json` carries `binder_sequence` for every design — and the
comment was corrected in place, deliberately rather than quietly, *because it was the
justification for the whole egress boundary*.

The correction stopped at the comment. **Four user-facing copies of the false version
survived it**: the same file's own `description` field, two passages in this document (§6's
`01b` entry and §12's), and the node table in `README.md`. For three weeks the manifest
contradicted itself in one file, and every page a reader would actually reach said the
boundary was structural when it is a runtime assertion.

Two things this adds to the rules above. First, **the executable half winning in silence is
the lucky case.** Here nothing executed either half: `assert_no_designed_sequence()` is the
real guard and is shown refusing by a fixture, so the behaviour was always right and only
the account of it was wrong. A reader auditing the egress boundary from the documentation
would have concluded it needed no check, and the §8.13 question — can this guard be shown
refusing? — is the only one that would have exposed the gap, because the answer is yes and
a structural impossibility has nothing to show.

Second, **a correction is not finished at the line that was wrong.** `grep` for the claim,
not for the file. The comment was rewritten by someone who knew precisely why it mattered
and still left four copies, which is why this is a rule and not an observation about
carelessness.

## 9. Test plan

**The suite itself is specified in `tests/README.md` and `tests/fixtures.json`, and it is
the merge gate.** 69 experiments across two tiers — a CI tier with no GPU, and a GPU tier
run by hand with its numbers recorded in the PR. This section is the summary; those files
are authoritative, and a disagreement between them is a bug in this one.

Mirrors 037's suite: real inputs, measured properties, assertions against the input
rather than against an exit code. Plus the thing 037's suite could never have.

### Positive control — measured, and the first version of it was wrong

**Amended after running it.** Revision 1 asked for a native complex as the positive
control. That has now been run on the GPU, and the native positives failed. The measured
result and what it means are in `tests/reference/tier2-phase1-controls.md`; the short
version is that the control was mis-specified, not the scorer.

The positive control must be a **designed** binder: an idealised backbone carrying a
designed sequence, scored against its own backbone.

- `C12` — `make_designs.py`'s 60-residue idealised helix carrying its `ALEKIAELKA` cycle.
  Measured: `sc_rmsd_A` **0.9272**, `plddt_binder` **95.05**, exported as the one passing
  design. A designed sequence recovers its own backbone to under 1 Å.

**If 040 scores a designed binder badly, 040 is wrong.** This is still the first test that
can falsify the scoring rather than the plumbing — it is only the choice of positive that
changed.

Why the native entries cannot do this job: §4 fixes `msa_mode = single_sequence`, on the
grounds that a de novo binder has no homologs and designed proteins are idealised. A
native immunoglobulin domain is the exact opposite — it depends on the alignment it is not
being given. So a native positive run at `single_sequence` measures AF2's single-sequence
weakness on natural proteins, not 040's scoring. Measured: 4ZQK PD-1 at 49.33 pLDDT,
1BRS barnase at 43.09. Both well-determined experimental structures; neither folds from
sequence alone.

This was predictable from §4 and was not predicted. It is a §8.4 defect in the shape the
class did not yet cover: **the control passed review for the wrong reason.** "Use a real
validated complex" sounds unimpeachable and is why nobody checked it against the
prediction mode two sections earlier. §8.4 is now amended to name it.

The native entries are kept as **diagnostics** (below), because the numbers they produce
are exactly what §4's Phase 2 MSA decision needs.

Verify each entry by measurement before trusting it, per §8.14, and record the
measurement. That mattered twice here: 1BRS holds three copies of the complex across six
chains — 037 lost five of six silently (`53d1d460`) — and **4ZQK chain B carries an
8-residue internal gap** (52→61), which would have been a positive control that failed for
a reason unrelated to the score. Chain A, 115 residues, no gaps, is the binder.

### Negative control — and the metric it disqualified

The same backbone with a scrambled or poly-alanine sequence. Must score badly. A filter
that passes everything is not a filter, and unlike the positive control this one catches a
scorer that is simply generous (§8.6).

This control did its job and then some. Measured:

| | `sc_rmsd_A` | `plddt_binder` | passes |
|---|---|---|---|
| `C12` designed positive | 0.9272 | 95.05 | yes |
| `C3` scrambled | 18.8308 | 44.94 | no |
| `C4` poly-alanine | 49.0800 | **95.81** | no |

**115 alanines score 95.81 pLDDT — above the real design, and past §7's 80.0 threshold.**
It is rejected only because `sc_rmsd_A` catches it, 49 Å from the backbone it is meant to
reproduce.

This is not a bug: poly-alanine makes an excellent helix and AF2 is right to be confident
it does. But confidence in *a* fold is not evidence of *the designed* fold. So
**`plddt_binder` must never gate alone.** It can reject a design the predictor is unsure
about; it cannot admit one. §7's threshold stands, read in that light, and §8.6 now carries
this as its measured example — the sharper form of the class, where the metric computable
on garbage does not look ordinary but **excellent**.

`C3` lands at 18.83 Å against the native's 16.51 Å. Those 2.3 Å are not a usable
separation; both are simply "did not refold". A margin between positives and negatives is
only meaningful once the positives are designs, which is the other half of why the control
set had to change.

### Diagnostic control — new, specific to §4, and now half-measured

Run one positive control through the complex path **three ways**: `single_sequence`,
target-only MSA, and full MSA. Read `iptm`, `pae_interaction` and **both** chains' pLDDT
each time.

This is the experiment that settles §4 empirically rather than by argument. It is one
structure and three predictions. It tells you whether the target-only alignment recovers
the full-MSA numbers, and `2359ffa4` exists precisely because the per-chain pLDDT needed
to interpret such a result was missing once before.

**The `single_sequence` arm has now been run**, as a side effect of the positive control
being mis-specified:

| | | `plddt_binder` | `ptm` |
|---|---|---|---|
| `C1` | 4ZQK PD-1, native, `single_sequence` | 49.33 | 0.40 |
| `C2` | 1BRS barnase, native, `single_sequence` | 43.09 | 0.36 |

So the baseline the other two arms must beat is in hand, and it is low. `C1` and `C2` are
kept in the control set for this and only this — they are diagnostics, not positives, and
`tests/report_controls.py` scores them that way. Phase 2 adds the target-only and full-MSA
arms against these numbers.

### Plumbing, no GPU

Reuse `workflow-037/tests/make_designs.py`. Its serpentine walk through a cubic lattice
puts every consecutive Cα exactly 3.8 Å from the last while staying globular, and it
already builds folded, extended, broken-backbone, interpenetrating and helical shapes —
so a synthetic prediction with a *known* RMSD against a known backbone is available
without a GPU.

Node 03 needs a `--dry-run` path so nodes 01, 02, 04 and 05 run in CI without one. Copy
026's (`026/02_predict/script.py:37`).

### Specific regressions to pin

Each of these is a defect that has actually occurred in this repo:

- A complex prediction returning one chain must fail, not score. (026's bug.)
- Metrics must never be matched across designs by position. (026's conflation bug.)
- A pLDDT slice must be rejected when the array length does not match the recorded chain
  lengths. (§8.1; 029 slices binder-first and 040 may not be.)
- Absent `design_metrics.json` must produce a stated fallback, not a silent guess. (#27.)
- `designed_chain_source == manifest-target-chains` on an ordinary input — i.e. the good
  path was taken, not merely available. (§8.2; this is the test `ef74646e` did not have.)
- `designed_chain_source == single-chain` must be refused on the complex path, not scored
  against an absent target. (§5.)
- A design whose prediction failed must appear in the report as failed, not vanish.
- A missing metric must be `null`, never 0.0 or `inf`. (§8.7.)
- `nan` and `inf` must be refused for every threshold parameter. (§8.8.)
- Re-running node 02 or 03 over a populated output directory must be safe or refused.
  (§8.11.)
- Numeric, not lexicographic, design ordering at twelve or more designs. (#51.)

## 10. Changes required in workflow-037

**Revision 1 asked for three. Two have since landed.** Verify before touching anything —
re-asking for a completed change is the same defect class as §8.15, pointed the other way.

1. ~~Node 05 must stop implying a ranking it cannot support.~~ **Done**, in `e8326b55`.
   Designs are listed by name, clashing ones sunk, geometry-flagged ones sunk into a
   separate bucket (`bf84359b`), and the report states that the order is not a ranking
   (`README.md:280`). Nothing left to do.
2. ~~Document the handoff as the CIFs, not the FASTA.~~ **Done**, in `252ee072` and
   `b1456f2c`. The README now says in four places that a validation step reads
   `*_generated.cif` and `design_metrics.json` rather than the exported FASTA
   (`README.md:58`, `:92`, `:259`, `:725`). The FASTA export stays, as it has other
   consumers.
3. **No changes to nodes 01–04.** Still true. The contract 040 needs is already there, and
   §5's three-value `designed_chain_source` vocabulary is what 037 already writes.

So 040 requires **no changes to 037 at all**. If a gap turns up during the build, it goes
in this section with its evidence rather than being fixed opportunistically across a
workflow boundary.

One thing worth adding to 037 only if Phase 2 proceeds: nothing in 037 records whether a
target chain carries internal gaps, and §8.12 makes that fact load-bearing for the complex
prediction. 040 node 01 can measure it from the CIF itself, so this is a preference, not a
dependency.

## 11. Open questions

Revision 1 listed five. Three are now closed by evidence already in the repo.

### 11.1 CLOSED — both halves, measured on the GPU host 2026-11-21

**Does the prediction run fully offline with baked weights? Yes.** `colabfold_batch` under
`docker run --network none` produced a 35-residue monomer prediction in 61 s, `rc=0`,
logging "Running on GPU", with jax 0.5.3 on `CudaDevice(id=0)`. The weights are baked by
026's Dockerfile (`python -m colabfold.download`), 5.3 GB in `/cache`. So the offline
default is not a lie, provided the node never passes `--host-url`.

**Does `colabfold_batch` accept a partially-aligned complex a3m? Yes.** A paired a3m with
the target aligned and the binder present only as its own query produced a genuine
two-chain prediction (34 A / 29 B, `iptm` 0.14), offline. **§4's decision stands and
Phase 2 is unblocked as designed.**

**One clause of that finding was wrong, and it was found while building Phase 2.** The
original wording added "`coverage.png` written, so an MSA was really consumed". It is not
sound. ColabFold writes `coverage.png` and re-saves the parsed a3m from
`unserialize_msa()`'s output, *before* `max_seq` is applied (`batch.py:284-287`) — so both
artifacts say the alignment was **parsed**, and neither says it reached the model.

And it did not. `batch.py:137-142`:

```
if msa_mode == "single_sequence":
    num_seqs = 1
    ...
    max_seq = min(num_seqs, max_seq)
```

while `batch.py:258-270` shows that when `a3m_lines is not None` the alignment is read by
`unserialize_msa()` and `msa_mode` is never consulted for MSA *generation* at all. So an
a3m handed in together with `--msa-mode single_sequence` is parsed, re-saved, plotted —
and the model is fed **one sequence**.

Measured, same a3m, same seed, both arms offline (`tests/probe_msa_clamp.sh`):

| `msa_mode` | `iptm` | `ptm` | `max_pae` | mean pLDDT |
|---|---|---|---|---|
| `single_sequence` | 0.270 | 0.510 | 23.27 | 75.3 |
| `mmseqs2_uniref_env` | 0.120 | 0.440 | 27.84 | 66.2 |

The numbers differ, so the clamp is real. **Which arm scores higher says nothing about
alignments**: that file's homologs are synthetic variants built to probe the format, and a
tiny, synthetic, heavily gapped MSA can be worse than none. The finding is the
*difference*, not its sign.

Consequence, now implemented in node 03: the complex path has its own `msa_mode`
(`PARAM_MSA_MODE_CPLX`, default `mmseqs2_uniref_env`) and **refuses `single_sequence` by
name**. Passing it would report interface numbers measured at effectively
`single_sequence` while `config.json`, the re-saved a3m and `coverage.png` all recorded
that an alignment was used — §4's exact failure, and invisible. `mmseqs2_uniref_env`
reaches no network when an a3m is the input, which is what makes it safe to pass, and node
03 guarantees the a3m *is* the input by refusing to fall back to the fasta.

The format had to be read out of `colabfold.batch.unserialize_msa()` rather than guessed:
two hand-rolled attempts were rejected with `ValueError: MSA 0 must contain at least one
sequence`. The rule both missed is that any row carrying residues in two or more chain
segments goes to the **paired** block for every chain, and only single-chain rows populate
`unpaired_chunks[j]` — so **every chain needs at least one single-chain row, including its
own query.** A concatenated query alone leaves every unpaired block empty. The exact
working shape, and the captured file, are in `tests/reference/`.

That is the second time on this branch that reading the installed source beat reasoning
about it, which is the same lesson as 037's `54dc7def`.

### 11.2 Closed, and now measured rather than inferred

Both scores files are captured in `tests/reference/` with their provenance. Measured keys:

| | monomer (`alphafold2_ptm`) | complex (`alphafold2_multimer_v3`) |
|---|---|---|
| `plddt` | `list[35]` | `list[63]`, spanning both chains |
| `pae` | `list[35][35]` | `list[63][63]` |
| `max_pae` | 21.15625 | 25.375 |
| `ptm` | 0.57 | 0.47 |
| `iptm` | **absent** | 0.2 |

**No chain boundary appears in either file**, which is why §6 makes the chain order an
explicit output of node 02 and an assertion in node 04.

The residual is closed too, and it matters more than it looked: `iptm` is absent from the
monomer file, so on Phase 1's monomer-only path 029's `scores.get('iptm', 0.0)` would
report a measured-looking 0.0 for *every design in every run*. 026's one-liner is the
correct form. §8.7.

One further trap, found while capturing: the raw ColabFold file and
`026/sample_outputs/confidence_summary.json` are **not the same shape**. The latter is
026's own post-processed summary, with `plddt_per_residue`, `plddt_mean` and
`interface_pae_mean`. A parser written against the summary's key names fails on the real
file. Node 04 reads the raw file.

### 11.3 Closed, and reframed: how much discrimination is lost without AF2 initial guess?

The mechanism is now known. The dominant term is not the initial guess but **how well the
target is modelled** (§4), and a badly-modelled target caps the interface metrics
regardless (`8e4772a7`). Supplying the target's coordinates as a template was measured not
to rescue a `single_sequence` run (`92cf05b5`), which rules out the cheap fix.

What remains is a measurement, not a question: §9's diagnostic control. If native
complexes do not separate from scrambled ones with a well-modelled target, vanilla
ColabFold is insufficient and initial-guess support becomes a prerequisite rather than a
refinement.

### 11.4 Open, and blocked on a column that does not exist: is a monomer prediction needed at all?

029 takes its Cα RMSD from the complex prediction alone, with no separate monomer run, so
this is possible in principle.

It does not change Phase 1, which has no complex path and therefore needs the monomer run
regardless. It is a Phase 2 question with a concrete test: compare `sc_rmsd_A` computed
from the monomer prediction against the same quantity read off the binder chain of the
complex prediction, on the positive controls. Expect them not to agree exactly — the
monomer number is the cleaner self-consistency signal, since the complex prediction has
the target to lean on.

**That test has never been run, and cannot be run from what 040 currently produces.** This
section was headed "Partly closed" on the strength of 029 having done it, which is a
statement about 029 and not about anything measured here. Node 04 computes `sc_rmsd_A`
from the monomer prediction only; there is no complex-path counterpart in `COLUMNS`, so
there is no second number to compare the first against. Closing this means first adding
that column — RMSD taken over the binder chain of the complex prediction, with its own
mapping assertion — and only then running the comparison. Until that exists the question
is open, not partly closed.

**The payoff was also overstated.** This section said dropping the monomer run would
"halve the GPU cost". The measured batch says otherwise: Phase 2 is ~9000 s for 48
predictions, and Phase 1 measured the monomer prediction at 81.0 s each, so the 24 monomer
runs are roughly 1950 s of that ~9000 — about **a fifth of Phase 2, not a half**. The
complex predictions are the larger and more expensive half, and they are the ones this
change would keep. A fifth is still worth having, but it does not justify the change
on cost alone — and the paragraph above already says the monomer number is the cleaner
self-consistency signal of the two, which is the stronger reason to keep it.

### 11.5 Open: GPU budget per design

029 measured roughly 2× wall clock for MSA mode versus single-sequence, but not absolute
cost per design at 5 models. 037 measured 35–50 s per replicate for generation, which is
the wrong unit here.

Measure before promising a batch size. It sets the per-design timeout of §6/node 03, and
037's experience says the default and the documented production setting must be checked
against each other — `b0baa35e` found 037's own documented production advice of "100+
replicates" landing on its own 3600 s default, killing the job hours in.

## 12. Phasing

**Status, 2026-11-25.** Phase 1 is built and is the merge gate it was specced to be:
Gate A met in `colabfold:2026_10_08`, Gate B Phase 1 met on the GPU with `C6`, only `C5`
outstanding. Phase 2 is built — `01b-align-target` and the `cplx_` path through nodes
02–05 — and is now validated **in CI**: all thirteen of its Tier 1 cases pass and are
falsifiable, where five of them had been gaps from the day they were written. Making
those five run found four defects, the worst of which would have degraded every complex
prediction to a monomer on a real Silva run while `silva validate` reported six jobs ok.

**Gate B Phase 2 is MET, on run 3, with `C13`/`C14`.** `iptm` separates **0.8400 against
0.2700**, margin **+0.5700**, with `pae_interaction` 9.8550 against 23.4140 as a
diagnostic. Ten falsifier mutations refused against the real measured tree and one
exemption granted and disclosed. Evidence in
`john@100.112.149.103:~/wf040-evidence/tier2-phase2-c13-met/` (the GPU host, not the
reader's own machine) and the full record in
`tests/reference/tier2-phase2-controls.md`.

What made it possible was fixing the **control**, not the workflow. `C13` is `7XYQ`'s
`DBL1_03`, a deposited de novo binder on human PD-L1, so both chains can be modelled under
§4's flags: the target from a 4374-sequence alignment, the binder from nothing. It is the
first Phase 2 control to have both chains above 70, at **90.30** and **88.92**, and the
88.92 is the measurement this repo had never made — that a designed sequence folds unaided
in a complex, against `C12`'s 95.05 for a monomer.

**The verdict carries two limits, both printed by the judge itself.** `C14` is an *easy*
negative: its binder is at 32.35, so its low interface numbers mean "does not bind" and
"does not fold" together, and part of the margin is a badly modelled chimera. The hard
negative, a design that models well and does not bind, still does not exist in this repo.
And the gate establishes **direction and dynamic range, not calibration** — see below,
because the same run says something sharper about the thresholds.

**Runs 1 and 2 remain `NOT INTERPRETABLE` and that is the correct verdict for them.** Run
1, offline, gave `iptm` 0.0900 for the native positive against `C9`'s 0.1700. Run 2 fetched
a real 3600-sequence target alignment from `api.colabfold.com` and gave 0.1900 against
0.2500. Twelve real multimer predictions across the three runs now.

**Run 2 settled the target half and exposed the other one.** `plddt_target` went 38.28 →
**85.42**, against §4's predicted 38.4 → 83.7 — the alignment did exactly what §4 said.
But `plddt_binder_in_complex` is **38.55**, and §4 gives the binder no alignment by design
because a de novo binder has no homologs. `C8`'s binder is native barnase, which Phase 1
already measured at 43.09 unaligned. So the control is mis-specified in the mirror image of
`C1`/`C2`, and 040's interface scoring is **unvalidated rather than disproven**: no Phase 2
control has yet had both chains modelled. See §8.17's third rule, and
`tests/reference/tier2-phase2-controls.md`.

**The verdict is on the control, not the scoring, and the workflow said so itself.** Node
04 warned in the run that both targets were modelled below 70 pLDDT (38.28 and 39.19).
38.28 is §4's recorded `single_sequence` receptor figure of 38.4 — reached while passing
`mmseqs2_uniref_env`, because the offline 9-row alignment differs from the query at exactly
one position per row and carries no covariation. Per `8e4772a7` the interface can be no
better than the worse-modelled chain, so both arms measured the same floor.

**The assumption that broke was mine and it was never measured:** that separation survives
a depressed baseline. `run_controls_phase2.sh` and its judge were built on it. §4 already
held the number that predicted otherwise, which makes this the same error as §9's Phase 1
finding 2 — made one phase later, about the target instead of the binder, in a script
written after that finding was filed. Recorded in
`tests/reference/tier2-phase2-controls.md` and as §8.17.

So: **separation is not measurable offline with a synthetic alignment**, and it is not
measurable at all against a positive whose binder cannot be modelled. `C13`/`C14` is the
control that can tell a broken scorer from a broken control, which is what Phase 2 lacked
and what `C12` gave Phase 1. It needs one fetch from `api.colabfold.com`, which is the
user's call and requires `--allow-egress`.

**`iptm` and `pae_interaction` still do not gate in the workflow, and run 3 is the first
measured argument that they should.** `C13` is a crystallised, deposited, published binder
and 040's two **gating** thresholds reject it:

```
C13   sc_rmsd_A 5.141 > 2.0;  plddt_binder 74.4 < 80.0        -> passes: false
```

while the two thresholds the workflow deliberately does **not** gate on, `min_iptm` 0.5 and
`max_pae_interaction` 10.0, classify both controls correctly. That is a measured **false
negative on a known-good binder**, and it is the first real content behind node 04's
`thresholds_are_calibrated = false`. Three qualifications that keep it honest: the scores
themselves are correct and `null_reasons` is empty, so this is not an §8.2 fallback; §7's
reason for not gating the interface still stands, since `C13`'s target at 90.30 pLDDT is
exactly the condition under which 10.0 Å is reachable and `C13` clears it by 0.145 Å; and
`plddt_binder` 74.40 is the **monomer** arm, where the same chain in complex is 88.92, so a
gate at 80 on the monomer rejects a chain that models at 88.92 with its partner present.

One deposited binder at 124 residues is one data point, so this does not say 2.0 Å and 80.0
are wrong in general. It says they are uncalibrated in a direction that is now measured
rather than declared, and that **Phase 3 has its first datum, which arrived out of Phase
2.** Phase 3 itself has not started.

**Phase 1 — self-consistency only. This is what gets built.**

Nodes 01, 02 (mono only), 03 (`alphafold2_ptm`, `single_sequence`, offline), 04
(`sc_rmsd_A`, `plddt_binder`, `plddt_target`), 05.

No complex prediction, no `iptm`, no `pae_interaction`, no MSA, no network. `single_sequence`
is the correct setting here rather than a compromise (§4). This alone turns 037's output
from unlisted into filterable, and it sidesteps every open question except §11.1's offline
half and §11.5.

Carry `plddt_target` from the start even though Phase 1 has no interface metric for it to
explain. It costs nothing, and it is the number that makes a Phase 2 result interpretable.

**Phase 2 — interface scoring. Built, and Gate B Phase 2 is MET** on `C13`/`C14`, run 3,
2026-11-25: `iptm` 0.8400 against 0.2700, `pae_interaction` 9.8550 against 23.4140, with
both chains above 70 for the first time. Runs 1 and 2, on `C8`/`C9`, returned
`NOT INTERPRETABLE`, and that remains the correct verdict for them — the control was
mis-specified, not the workflow. The gate shows direction and dynamic range; it does not
show calibration, and `C14` is an easy negative by the judge's own printout.

Adds `01b-align-target`, the `cplx_` path through nodes 02–05, and `iptm` +
`pae_interaction`. Target-only MSA per §4, which is a decision, not an option left open.

Gate: §11.1, and it passed — the a3m shape is accepted. But see §11.1's amendment: one
clause of that closure was wrong, and the correction is load-bearing. `--msa-mode
single_sequence` silently discards a precomputed alignment (`max_seq` clamps to 1), while
still re-saving the a3m and writing `coverage.png`. So the complex path has its own
`msa_mode` and refuses `single_sequence` by name.

What is built:

- `01b-align-target` aligns the target once per run. It is the only node permitted egress
  and it declares that in its `job.toml`. **The designed sequences ARE inputs to it** —
  `design_inventory.json` carries `binder_sequence` for every design — so what keeps them
  out of the outgoing payload is `assert_no_designed_sequence()` immediately before the
  POST, shown refusing by a fixture: **a promise about its code, enforced, rather than a
  fact about its inputs.** This sentence asserted the opposite until 2026-12-14; the
  node's own `job.toml` comment had already been corrected and three user-facing copies of
  the false version were left behind, which is §8.18 exactly. `PARAM_MSA_SOURCE` defaults
  to `file`, so egress has to be asked for.
- It **never falls back**. An alignment holding only its own query is `single_sequence`
  under another name and is refused by name, because §4's whole argument is that interface
  numbers measured that way are about the prediction mode rather than the design.
- Node 02 writes two files per design on the complex path: `cplx_<design>.fasta`
  (`TARGET:BINDER`, the declaration, where the `:` rule is enforceable) and
  `pairedmsa_<design>.a3m` (what the predictor consumes). Node 03 cross-checks them
  against each other before spending GPU time.
- Node 04 keeps `sc_rmsd_A` and `plddt_binder` from the **monomer** prediction and overlays
  `plddt_target`, `iptm`, `pae_interaction` and `plddt_binder_in_complex` from the
  complex. Phase 2 adds interface scoring; it does not replace self-consistency.
- Predictions are keyed by `(design, mode)`. Keyed by design alone, the two predictions per
  design would collapse to whichever came last — 026's conflation bug by a new route.

**Interface metrics do not gate by default**, and that is a decision rather than an
omission. §7 ships `pae_interaction` as a provisional band; and the Tier 2 controls
measured what an uncalibrated confidence threshold is worth, with a 115-residue
poly-alanine clearing `plddt_binder` ≥ 80 at 95.81 (§8.6). `iptm` and `pae_interaction`
have had no equivalent control run against them at all. They are reported with their
thresholds beside them, every row records whether they gated, and
`PARAM_GATE_ON_INTERFACE=true` turns gating on explicitly.

What is done since this paragraph was first written: `C10` and `C11` are **met**, `C8`/`C9`
are superseded as mis-specified, and `C13`/`C14` replaced them and met the gate. `C7` has
not been run. The CI cases establish the plumbing — that two inputs are written and
declared, that the multimer model is selected for the complex and only for the complex,
that a fused target is disclosed with its boundary residues, that a tampered input is
refused before the predictor starts, and that a monomer is refused on this path at all.
They establish nothing about the numbers, which is the §8.6 distinction: metrics
computable on garbage look ordinary. The README says so rather than implying a tested
path.

The interface metrics have since been measured on a real batch for the first time —
24 RFD4 designs, `tests/reference/real-batch-24design-5o45.md`. They behaved: neither
clashing design was admitted by either threshold, and `plddt_target` held between 86.66
and 96.57 across all 24, so the §4 failure condition did not apply. That is one batch
without ground truth, so it is evidence the metrics are not inert, not evidence they are
calibrated.

**Phase 3 — calibration. Not started, and its original definition has been refuted.**

As first written, Phase 3 was: run §9's controls, including the three-way diagnostic, set
thresholds from measurement, and write what was measured into the README beside each
number. That remains the shape of the work, but **the target has to move, and the reason
is measured rather than argued.**

`sc_rmsd_A` and `plddt_binder` cannot be calibrated to separate the classes. §7's
dominance result shows `design_6` — chains through the target — beating the deposited
`C13` on both gating metrics at once, so every gate monotone in the pair admits the one
whenever it admits the other. Six length normalisations were fitted and none closes the
gap. Continuing to tune those two numbers would be fitting a boundary through a set that
is not separable by them, and the suite would report a margin that means nothing.

The calibration target is therefore `iptm` and `pae_interaction`, which classify every
labelled point correctly and which caught, on the real batch, the clashing design the
gating pair ships.

**The blocker is labels, not compute.** `C13` is the suite's only positive and `C14` is an
easy negative. Fitting a threshold on one of each is §8.17 — a control built on an
unmeasured assumption tests the assumption, and it would produce a number with the
appearance of calibration and none of the content. Phase 3's first deliverable is
therefore a **hard negative and a second positive**, not a run of §9.

Until this phase lands, `pae_interaction` is a provisional band and not a gate (§7), and
node 04 continues to report `thresholds_are_calibrated = false` for all four numbers —
which is now a measured statement rather than a cautious default.

Phase 1 is the smallest thing that is genuinely useful, and it is the part that has been
validated. Phase 2 is built on top of it without changing it: a Phase 1 run reads the same
flags, writes the same columns and gates on the same two metrics as before Phase 2
existed, which is why Gate A still measures what it measured.
