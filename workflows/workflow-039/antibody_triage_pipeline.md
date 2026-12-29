# workflow-039 — Antibody Developability Triage (design doc)

Status: **implemented, never executed.** All seven nodes are written; the image has not been
built and no node has been run, because none of the dependencies are installed outside the
container. Every script compiles, and the pure-logic parts have unit tests (see
[Verification](#verification-plan)), but no number in this pipeline has been produced by running
it end to end. Treat the verification plan as outstanding work, not a record of results.

## Context

Nothing on `main` handles antibodies as antibodies. The repo can dock them
(workflow-016 DiffDock-PP, -017 LightDock), predict structures of them as generic proteins
(-012 Boltz-2, -026 ColabFold, -018 Boltz-2 vs Chai-1) and design binders de novo (-013, -033,
-037), but none of those knows what a CDR is, and none answers the question a biotech with a
panel in hand actually asks: **which of these clones do I express?**

There is one piece of prior art, off `main`: the unmerged `workflow-abodybuilder3` branch
(June 2026) rebuilds workflow-010 as an ABodyBuilder3 Fv structure predictor, with PLM embedding
and its own report. It overlaps squarely with node 02 here. It was not known to the author when
this workflow was designed; the overlap is recorded as open item 8 rather than quietly ignored.

That question is answered today by developability triage: number the sequences, model the Fv,
compute the handful of structure-derived risk metrics that correlate with the clinical-stage
distribution, scan for sequence liabilities, check humanness, and rank. It is the standard
first-pass filter in antibody discovery, it is cheap, and it is almost entirely CPU work.

## Corrections from the design recheck (2026-11-11)

The first draft of this document was written before the TAP paper's full text and the upstream
source were read closely. Five things were wrong, and all five are fixed in the implementation:

1. **TAP uses IMGT CDR definitions, not North.** The paper numbers with IMGT and splits by IMGT
   CDR definitions; North is used only for its canonical-form clustering. `cdr_definition`
   therefore defaults to `imgt`, and the CDR vicinity is built from IMGT CDRs plus anchors.
2. **TAP's absolute thresholds are published, in Table 2.** The first draft assumed only
   percentile language existed (Table 1) and left the thresholds untranscribed, defaulting
   `tap_threshold_set` to `none`. Table 2 gives numeric amber/red bounds over the full 242-CST
   set, so the thresholds are implemented with a citation and the default is now `clinical`.
3. **The metric formulas are fully specified in Methods** — PSH, PPC, PNC and SFvCSP, plus the
   surface-exposure, CDR-vicinity and salt-bridge definitions. Node 03 implements them as
   written rather than approximating.
4. **ImmuneBuilder's `save()` always refines.** There is no "skip refinement" flag, so
   `refine_structures = false` has to call `save_single_unrefined()` — which, unlike `save()`,
   does **not** write the error estimate into the B-factor column. Node 02 adds it explicitly on
   that path so the two paths produce comparable files.
5. **The exposure reference is a genuine deviation, not a detail.** TAP measures *side-chain*
   relative exposure against a Yang Zhu & Blundell reference we do not have. We use whole-residue
   relative ASA against Tien et al.'s theoretical Ala-X-Ala values. This shifts exposure calls,
   which shifts every metric built on them. See [the calibration
   problem](#the-calibration-problem).

## Scope decisions

| Decision | Choice | Consequence |
|---|---|---|
| Headline capability | **Panel triage, not single-antibody analysis** | Input is a panel of clones; every node is a loop; output is a ranked shortlist. A one-antibody run is just n=1. |
| Antigen | **Out of scope** | No epitope mapping, no paratope-from-complex analysis, no affinity prediction. Those need a complex predictor — point users at workflow-012/-016/-018. See [why the antigen is out of scope](#why-the-antigen-is-out-of-scope). |
| Compute | **CPU only** | No GPU node at all. The differentiator: a few hundred clones for the cost of a CPU job. |
| Structure model | **ImmuneBuilder (ABodyBuilder2 / NanoBodyBuilder2)** | Seconds per antibody vs minutes for a general folder. Nanobodies covered; TCRs deliberately not exposed although TCRBuilder2 ships in the same package. |
| Numbering | **Classic ANARCI, via conda** | Forced by ImmuneBuilder — see [the ANARCI / ANARCII split](#the-anarci--anarcii-split). |
| CDR definition | **IMGT by default**, matching TAP | Other definitions selectable, each with the numbering scheme it is defined on. |
| Developability metrics | **TAP's published formulas, reimplemented; thresholds from Table 2** | Still labelled "TAP-style", never "TAP" — see [TAP is a paper, not a package](#tap-is-a-paper-not-a-package). |
| Humanness | **promb (MIT), not BioPhi's OASis** | OASis needs a 22 GB database download; promb's `human-oas` DB is the >=10% prevalence peptide set, pip-installable. |
| Immunogenicity | **MHC-II prediction omitted entirely** | No open, commercially usable class-II predictor exists. See [the MHC-II hole](#the-mhc-ii-hole). Humanness is a proxy and is presented as one. |
| Liabilities and flags | **Reported, never enforced** | No clone is dropped, ever. Flags are columns; ranking is a sort. Mirrors workflow-038's treatment of physicality. |
| Mutation proposals | **AbLang2 probabilities, re-screened** | Proposals are hypotheses for the bench, explicitly not affinity predictions. |

## Upstream facts this design is built on

Every item was read from PyPI, the GitHub API, upstream source or the paper's full text on
**2026-11-11**, not recalled.

### Numbering

**ANARCI (classic)** — `oxpig/ANARCI`, BSD-3-Clause, 299 stars, last push **2024-05-21**. PyPI
`ANARCI` **2026.2.13.2** (2026-02-13), `requires-python >=3.8`, declares only `biopython`; the
HMMER binary and germline HMMs are not pip dependencies, which is why upstream recommends
conda/bioconda. Signature:

```python
anarci(sequences, scheme="imgt", database="ALL", output=False, outfile=None, csv=False,
       allow=set(["H","K","L","A","B","G","D"]), hmmerpath="", ncpu=None,
       assign_germline=False, allowed_species=['human','mouse'], bit_score_threshold=80)
```

Returns `(numbered, alignment_details, hit_tables)`. `numbered[i]` is a list of domains or
`None`; each domain is `(numbering, start_index, end_index)` where `numbering` is a list of
`((position, insertion), aa)` with `'-'` for gaps. `alignment_details[i][j]` carries `species`,
`chain_type`, `evalue`, `bitscore`, `scheme`, and — only when `assign_germline=True` —
`germlines`, as `{'v_gene': [[species, gene], identity], 'j_gene': [...]}`. Allowed species:
human, mouse, rat, rabbit, rhesus, pig, alpaca. Schemes: imgt, chothia, kabat, martin (aho via
the wrapper).

**ANARCII** — `oxpig/ANARCII`, BSD-3-Clause, last push **2026-11-09** (actively maintained),
PyPI `anarcii` **2.0.8** (2026-06-30), `requires-python >=3.11`. Language-model numbering, the
successor to ANARCI, no HMMER. `abnumber` 0.4.4 (MIT) has already migrated to it.

**CDR boundary tables** — from `prihoda/abnumber` (MIT), `abnumber/common.py`, as start
coordinates `[CDR1, FR2, CDR2, FR3, CDR3, FR4, end]`:

```text
imgt:      [27, 39, 56, 66, 105, 118, 129]
kabat_H:   [31, 36, 50, 66,  95, 103, 114]    kabat_K/L:   [24, 35, 50, 57, 89, 98, 108]
chothia_H: [26, 33, 52, 57,  95, 103, 114]    chothia_K/L: [24, 35, 50, 57, 89, 98, 108]
north_H:   [23, 36, 50, 59,  93, 103, 114]    north_K/L:   [24, 35, 49, 57, 89, 98, 108]
```

Each definition is expressed in its own numbering scheme — North is defined on Chothia
numbering, hence the `CDR_DEFINITION_SCHEME` map in node 01. Anchors are derived as the
positions immediately flanking each CDR, not hardcoded.

### Structure prediction

**ImmuneBuilder** — `brennanaba/ImmuneBuilder`, BSD-3-Clause, last push **2024-11-08**, PyPI
**1.2** (2024-06-25). `install_requires`: numpy, scipy>=1.6, einops>=0.3, torch>=1.8, requests.
Needs **OpenMM + pdbfixer** for refinement and ANARCI for trimming/numbering, both conda-first
per upstream. Weights **download at runtime** (`download_file`, `are_weights_ready` in
`util.py`), so they are baked at build time.

- `ABodyBuilder2(model_ids=[1,2,3,4], weights_dir=None, numbering_scheme='imgt')`,
  `.predict({'H': vh, 'L': vl})` → `Antibody`. `NanoBodyBuilder2` likewise with `{'H': vhh}`
  (it sets `L` to `""` internally).
- `sequence_checks.number_sequences` does `from anarci import validate_sequence, anarci,
  scheme_short_to_long`, asserts `len(sequence) > 70`, and defaults to
  `allowed_species=['human','mouse']` (ABodyBuilder2) or `None` (NanoBodyBuilder2).
- `Antibody.numbered_sequences[chain]` is a list of `((position, insertion), aa)` — the same
  shape ANARCI returns, in the predictor's own scheme, and exactly what `to_pdb` writes out. So
  PDB residue ids match node 01's numbering when both use the same scheme.
- `Antibody.error_estimates` is the squared deviation of the four-model ensemble about its mean;
  `error_estimates.mean(0).sqrt()` is the per-residue error, and `ranking` orders models by it.
- **`save()` always calls `refine()`** and then `add_errors_as_bfactors()`.
  `save_single_unrefined(filename, index)` skips refinement **and** the B-factor step.

### Language model

**AbLang2** — `oxpig/AbLang2`, PyPI `ablang2` **0.2.1** (2024-06-04), BSD-3-Clause. Deps:
torch>1.9, requests, einops, rotary-embedding-torch, numpy. Downloads weights on `pretrained()`.

```python
ablang = ablang2.pretrained(model_to_use='ablang2-paired', random_init=False, ncpu=1, device='cpu')
probs = ablang([f"{vh}|{vl}"], mode='probability')   # list of [len(seq), vocab] arrays
```

Valid modes: `rescoding`, `seqcoding`, `restore`, `likelihood`, `probability`,
`pseudo_log_likelihood`, `confidence`. `probability` is `logits.softmax(-1)`;
`stepwise_masking=True` masks each position in turn (one forward pass per position instead of
one per sequence). Output rows are trimmed by `res_to_list(logits, seq) = logits[:len(seq)]`, so
**row i is character i of the `"VH|VL"` input string**, with the separator occupying row
`len(vh)`. Vocabulary from `ablang.tokenizer.aa_to_token` (`ablang2/models/ablang2/vocab.py`):
`<`=0, `-`=21, `>`=22, `*`=23 (mask), `X`=24, `|`=25 (separator), and the 20 amino acids 1–20.
`align=True` is **paired-only** and asserts otherwise, so this workflow does not use it.

### Humanness

**promb** — `MSDLLCPapers/promb`, PyPI **1.0.2** (2025-05-17), MIT, `requires-python >=3.8`,
deps scipy/pandas/tqdm only. `init_db('human-oas')` is the antibody peptide set found in
**>=10% of human subjects**; also `human-reference` (UP000005640) and `human-swissprot` at a
chosen k. `db.compute_peptide_content(seq)` is the **OASis-like score**;
`db.chop_seq_peptides(seq)`, `db.contains(peptide)` and
`db.find_nearest_peptides(peptides, n)` (ranked by identity, ties by BLOSUM) are the rest of the
surface. Documented example: the VH in `input_files/README.md` scores
**0.7142857142857143**.

**BioPhi** — `Merck/BioPhi`, MIT, last push **2025-05-13**. **Not on PyPI**
(`pypi.org/simple/biophi/` → 404); bioconda only. Local OASis humanness requires the **22 GB
uncompressed** `OASis_9mers_v1.db` from Zenodo record 5164685. Upstream's own README points
users who only want the >=10% prevalence score at promb instead.

**mhcflurry** — PyPI **2.3.25** (2026-11-06), Apache-2.0. **MHC class I only.**

### TAP (Raybould et al., PNAS 2019, DOI `10.1073/pnas.1810576116`, CC BY)

Read from the Europe PMC full text (PMC6410772). Definitions, verbatim in substance:

- **Surface-exposed**: "≥ 7.5% relative exposure across side-chain atoms, compared with the
  open-chain form alanine-R-alanine, as calculated with the Shrake and Rupley algorithm".
- **CDR vicinity**: "every surface-exposed IMGT-defined CDR and anchor residue, and all other
  surface-exposed residues with a heavy atom within a 4-Å radius".
- **Salt bridges**: "pairs of lysines/arginines and aspartic acids/glutamic acids with a
  N⁺−O⁻ distance ≤ 3.2 Å".
- **PSH**: over pairs of surface-exposed residues with closest heavy-atom distance
  `r₁₂ < 7.5 Å`, `Σ H(R₁,S)·H(R₂,S) / r₁₂²`, where `H` is the hydrophobicity score normalized
  to **[1, 2]**. Kyte & Doolittle is the scale used for all reported values. **Salt-bridge
  residues take glycine's value.**
- **Charges**: D −1, E −1, K +1, R +1, H +0.1 (Henderson–Hasselbalch, pKa 6, pH 7.4). Tyrosine
  deprotonation not considered. **Salt-bridge residues take charge 0**, and buried side chains
  are ignored entirely.
- **PPC / PNC**: "analogous in form to PSH, with H(R,S) substituted for |Q(R)|" — PPC over
  positively charged residues, PNC over negatively charged ones.
- **SFvCSP**: `(Σ Q over surface-exposed V_H residues) × (Σ Q over surface-exposed V_L residues)`.
- **Total CDR length**: IMGT-numbered, IMGT CDR definitions, all six CDRs summed.
- **Thresholds, Table 2** ("as defined by the entire set of 242 CSTs"):

  | Metric | Amber | Red |
  |---|---|---|
  | Total CDR length | 54 ≤ L ≤ 60 | L > 60 |
  | PSH, CDR vicinity | 83.84 ≤ PSH ≤ 100.71 and 156.20 ≤ PSH ≤ 173.85 | PSH < 83.84 or PSH > 173.85 |
  | PPC, CDR vicinity | 1.25 ≤ PPC ≤ 3.16 | PPC > 3.16 |
  | PNC, CDR vicinity | 1.84 ≤ PNC ≤ 3.50 | PNC > 3.50 |
  | SFvCSP | −20.40 ≤ SFvCSP ≤ −6.30 | SFvCSP < −20.40 |

  Table 1 states the intent: amber means "within the extremes of the distribution", red means "a
  previously unobserved value".
- Reference CST distribution means, for sanity-checking our implementation: CDR vicinity PSH
  **123.30 ± 16.60** across 137 CST models; 88.32% of CSTs have PPC < 1 and 80.30% have PNC < 1;
  21.9% have negative SFvCSP.
- TAP's models were built with **ABodyBuilder v1**, and the paper notes modelling biases PSH
  **upward** relative to crystal structures.
- Distributed as a web application; a search on 2026-11-11 found **no public source repository**.

### Supporting data

**Tien et al. 2013**, *Maximum allowed solvent accessibilites of residues in proteins*
(PMC3836772), Table 1 — Ala-X-Ala theoretical **whole-residue** max ASA in Å², used as our
exposure denominator. These are whole-residue, not side-chain, values; that is the deviation in
[the calibration problem](#the-calibration-problem).

**Kyte & Doolittle scale** — taken from `Bio.SeqUtils.ProtParamData.kd` rather than transcribed,
so the numbers come from biopython.

**biotite** — `biotite.structure.sasa(array, probe_radius=1.4, atom_filter=None,
ignore_ions=True, point_number=1000, point_distr="Fibonacci", vdw_radii="ProtOr")` implements
Shrake-Rupley, which is the algorithm TAP specifies.

## Why the antigen is out of scope

Every antigen-dependent question — which epitope, how tight, which clones compete — needs an
antibody–antigen complex, and predicting one is a different workflow with a different image and
a GPU. Folding that in would make this a GPU workflow and destroy its one real advantage, which
is that a few hundred clones cost CPU-minutes.

The honest division: this workflow tells you which clones are *developable*, workflow-012/-016/
-018 tell you what they *bind*. The README says so plainly, because a user who expects affinity
ranking from a developability tool will read the output wrongly.

## The ANARCI / ANARCII split

ANARCII is the better tool on paper — maintained this month, no HMMER, pure Python, Python
>=3.11, and `abnumber` already uses it. ANARCI classic was last touched in May 2024.

We use **classic ANARCI anyway**, because ImmuneBuilder imports it by name
(`from anarci import validate_sequence, anarci, scheme_short_to_long`) in the code path that
runs before every structure prediction. Installing ANARCII instead would leave ImmuneBuilder
unable to number anything, and running both would mean two numbering engines that can disagree
on CDR boundaries — worse than one slightly stale engine.

So: node 01 and node 02 both number with classic ANARCI, and the CDR boundaries the whole
pipeline uses come from one engine. Open item 4 tracks revisiting this if ImmuneBuilder migrates.

## TAP is a paper, not a package

TAP's guidelines, formulas and thresholds are published under CC BY; the implementation is a web
service with no source release. Two consequences the implementation respects:

1. **Node 03 is a reimplementation from the paper**, not a wrapper. Every output column, the
   README and the report say "TAP-style". Claiming TAP output would be a correctness claim we
   cannot support and a provenance claim about someone else's tool.
2. **Our numbers will not match the web server's exactly**, for the reasons in the next section.
   The verification plan therefore checks *agreement in flag direction* on shared antibodies,
   not numerical identity.

Every implementation choice node 03 makes is recorded in `developability.json` under
`implementation`, so a disagreement can be attributed rather than argued about.

## The calibration problem

Node 03 applies thresholds calibrated on TAP's pipeline to values produced by ours. Three known
differences:

1. **Exposure reference.** TAP: side-chain relative exposure vs an Ala-R-Ala reference from Yang
   Zhu & Blundell (1996). Ours: whole-residue relative ASA vs Tien et al.'s theoretical
   Ala-X-Ala values. Including backbone area in both numerator and denominator makes small
   residues look relatively more exposed, so our exposed set is not identical to theirs, and
   every metric is built on that set.
2. **Structure source.** TAP's thresholds come from ABodyBuilder **v1** models, and the paper
   notes modelling biases PSH upward. We model with ABodyBuilder **2**, a different (better)
   predictor with its own bias.
3. **Numerical details.** SASA point density, van der Waals radii set, and the `[1,2]`
   normalization of the hydrophobicity scale are not pinned by the paper.

The implementation's response is not to hide this: `tap_threshold_set = clinical` is the default
because flags are what makes the output useful, but node 03 records a `calibration` block in
`developability.json`, the report carries the caveat beside the flag legend, and the summary
compares the panel's PSH mean against the published CST mean of 123.30 ± 16.60 so a gross offset
is visible rather than silent. Open item 2 tracks closing the gap properly.

**First measured, 2026-11-25, and it is a warning rather than a result.** The first run of all
seven nodes in the image put the bundled panel's mean CDR-vicinity PSH at **67.4 against the
published CST mean of 123.30 ± 16.60** — **−3.4 SD** — and node 03 emitted its calibration
warning as designed. Both clones flagged **red on PSH**, and both are ordinary human
antibodies: ImmuneBuilder's and AbLang2's own example sequences, the kind of molecule that
should sit *inside* that distribution rather than 3 SD below it. The direction is the one
difference 1 predicts — including backbone area in both numerator and denominator changes
which residues count as exposed, and PSH is a sum over that set — so this is consistent with
the exposure-reference deviation being real and material.

It is **not evidence of it.** n=2 cannot estimate a mean against a 137-model reference, and a
panel of two can be unusual for free. The pre-registered verdict for `D1` stands:
`NOT INTERPRETABLE — the control is too small`. What has changed is that it now has a measured
number attached instead of a hypothesis, and the number points the way the argument said it
would. Until `D1` runs on a real clinical-stage set, **no PSH flag this workflow emits should
be read as a developability judgement** — which is what the node, the report and the summary
all already say, and now they say it with a figure behind them.

## The MHC-II hole

T-cell epitope prediction is the scientifically right way to assess immunogenicity risk, and
this workflow does not do it. The reason is licensing, not difficulty:

- **NetMHCIIpan** — the field standard — is academic-use-only. It cannot ship in a commercial
  platform's container.
- **mhcflurry** is Apache-2.0 and would be fine, but it predicts **class I** binding, which is
  the wrong class for antibody immunogenicity.

Rather than ship a class-I predictor and let it be read as immunogenicity, or ship a licence
violation, node 04 reports **humanness** (promb peptide content + germline identity) and says in
as many words that humanness is a proxy and not a T-cell epitope prediction. Open item 3 tracks
a licensed NetMHCIIpan as an opt-in node for customers who hold their own licence.

This is a selling point worth stating: the whole image is BSD-3/MIT/Apache-2.0, with no
academic-only component and no 22 GB download.

## Node structure

```text
panel CSV / FASTA (VH + VL per clone)
   │
   ▼
[01-annotate]        ANARCI numbering, CDRs, germline, liability motifs
   │                 → annotations.json, annotations.csv, liabilities.csv, clones.fasta
   ├──────────────────────────────┬────────────────────────────┐
   ▼                              ▼                            │
[02-model-fv]                [04-humanness]                    │
 ABodyBuilder2 / NanoBody     promb + germline identity        │
 → models/*.pdb              → humanness.csv                   │
   │                              │                            │
   ▼                              │                            │
[03-developability]               │                            │
 TAP-style 5 metrics + SASA       │                            │
 → developability.csv, flags.csv  │                            │
   │                              │                            │
   ▼                              │                            │
[05-mutate-scan]  AbLang2 proposals, re-screened ◄─────────────┘
 → proposals.csv
   │
   ▼
[06-rank]  join, flag, sort → ranked_panel.csv, panel_summary.json
   │
   ▼
[07-report] → report.html
```

Nodes 02 and 04 are independent of each other; the `[dependencies]` table in
`.chiral/workflow.toml` expresses the real edges rather than a straight line, so Silva may
schedule them as it likes. Node 04 needs no structure, which is deliberate: it still produces
output if modelling fails for some clones.

The diagram shows where each measurement originates, not the full edge set: nodes 06 and 07 also
read upstream detail files directly (06 for model error and proposal counts, 07 for per-residue
exposure, the calibration block and the re-screen rules), so both list every upstream node whose
output they consume. A declared input that no dependency produces is a staging failure at run
time, so the two are checked against each other.

| Node | Cost driver | Scales as |
|---|---|---|
| 01-annotate | ANARCI HMM search | clones × chains, milliseconds each |
| 02-model-fv | ImmuneBuilder + OpenMM refinement | clones, ~seconds each; refinement dominates |
| 03-developability | SASA + pairwise distances per model | clones, fast |
| 04-humanness | exact 9-mer lookups | clones, very fast (nearest-peptide search is the slow path) |
| 05-mutate-scan | AbLang2 forward passes | clones (one pass), or clones × positions with stepwise masking |
| 06-rank / 07-report | table joins, HTML | negligible |

## Conventions followed

Taken from workflow-037 and -038, which are the current house style:

- **Every declared output is always written.** A declared-but-unwritten output is a silent
  failure in Silva. Node 05 with `mutate_scan = false` writes an empty `proposals.csv` and a
  manifest with `enabled: false`; nodes 06/07 read that flag and omit the section rather than
  presenting an empty table as a result.
- **A manifest per node that makes a decision**, recording resolved parameters, tool versions
  and anything skipped.
- **Weights and databases baked into the image**, every node offline.
- **`--dry-run` on the expensive nodes** (02 and 05): resolve and print every setting, touch no
  model.
- **Per-clone failures are recorded, not fatal.** One unnumberable sequence in a 500-clone panel
  must not kill the run; it gets a row with a reason and the panel continues. A node fails hard
  only when *every* clone fails, or when an input is missing.
- **Nothing is filtered.** Flags are columns.
- **The report leads with the caveats** rather than burying them.

## Open items

1. **Conda install resolvability (blocking the first build).** The image installs `anarci`,
   `hmmer`, `openmm` and `pdbfixer` from conda-forge/bioconda at python=3.11. Untested. If
   bioconda's `anarci` lags 3.11, pin python=3.10 and check promb still installs, or install
   ANARCI from the GitHub tarball over a conda HMMER.

   **Closed: it resolves, and it builds.** `antibody-triage:2026_11_11`, 4.59 GB, built
   2026-11-24. No pin to 3.10 was needed and no tarball fallback was used. The resolved
   versions are recorded in the README's *Resolved versions* table, measured out of the built
   image rather than read off the Dockerfile. One finding came out of it that this item did
   not anticipate: the `FROM continuumio/miniconda3` base is **unpinned and deprecated**
   upstream, so the build is reproducible today and not reproducible indefinitely. That is
   tracked separately and has not been fixed.
2. **Close the calibration gap.** Either obtain a side-chain Ala-R-Ala exposure reference and
   switch the numerator to side-chain atoms, or re-derive thresholds from a CST set modelled
   with ABodyBuilder2. Until then the flags carry a documented offset of unknown size. See
   [the calibration problem](#the-calibration-problem).

   **Still open, and no longer of unknown sign.** The first seven-node run measured the
   bundled panel's PSH mean at **67.4 against the published 123.30 ± 16.60, −3.4 SD**, with
   both clones — two ordinary human antibodies — flagging red on PSH. The offset is in the
   direction difference 1 predicts. With n=2 that is not a measurement of the offset, so the
   item stays open and `D1` stays pre-registered as `NOT INTERPRETABLE` until it runs on a
   real clinical-stage set; but the gap is now the highest-value thing left in this workflow,
   not a theoretical caveat.
3. **MHC-II as an opt-in node.** Design a node 08 that activates only when the operator mounts
   their own licensed NetMHCIIpan. Needs a story for how Silva passes a licensed binary in.
4. **ANARCII migration.** Revisit when ImmuneBuilder either migrates or gains a pluggable
   numbering backend.
5. **Aggregation propensity.** Deliberately absent. The credible open tools (Aggrescan3D,
   CamSol) are web services or licence-restricted; a hand-rolled hydrophobic-patch score called
   "aggregation propensity" would overclaim. PSH is the honest partial answer.
6. **Expression/titre prediction.** Out of scope, no credible open tool.
7. **scFv linker detection.** Node 01 rejects scFvs rather than splitting them. A linker
   detector is a plausible v2 convenience and a plausible source of silent mis-splits.
8. **Reconcile with `workflow-abodybuilder3`.** That unmerged branch predicts antibody Fv
   structures with ABodyBuilder3; node 02 here does the same with ABodyBuilder2. If it lands,
   decide which modeller this workflow consumes rather than shipping two. ABodyBuilder3 is the
   newer model; the reason to keep ImmuneBuilder is that it covers nanobodies in the same call
   and is already a dependency of the numbering path.
9. **Nanobody thresholds.** The TAP thresholds are derived from paired VH/VL therapeutics.
   Node 03 computes the metrics for nanobodies but SFvCSP is undefined (no light chain) and the
   remaining bounds are not calibrated for VHH. Nanobody rows are flagged
   `thresholds_not_calibrated` rather than silently compared.

10. **Rebuilt and re-gated, 2026-12-29.** `antibody-triage:2026_11_11` is now image
    `a57f51a39e32` (4.59 GB), built on the test server with the permission and `HOME` layers,
    and Gate A was re-run in it: **105 pass, 0 FAIL, 0 gap over 22 cases, 39 of 39 passing
    checks falsified, nothing `VACUOUS`, every node exercised** — the first met gate this
    workflow has had in an image a non-root UID can use. The tag is deliberately unchanged,
    following 038, so a host still holding the 2026-11-24 layer (`59117caca315`, kept on the
    server as `antibody-triage:2026_11_11-prechmod-backup`) has an image that will still fail
    under Silva until it pulls or rebuilds. Two things the rebuild cost, both now fixed and
    both the same lesson: the first build failed on a chmod against a path that does not
    exist, and the second failed *after* the non-root check printed `non-root check passed`,
    because `raise X if code else print(...)` binds as `raise (X if code else print(...))` and
    a passing check raised `None`. A guard nobody has watched accept is as unproven as a
    guard nobody has watched refuse (§D5); both branches are now exercised before each build.

11. **Seven `job.toml` files declare no `[resources]` block.** workflow-040 declares
    `gpu = "none"` on every CPU node and 038 declares its GPU requirement the same way. This
    workflow predates that convention and says nothing, so a CPU-only workflow never states
    that it is CPU-only where the scheduler reads it. The README and this document both say
    it; the job configs do not.

## Defect classes this workflow must not repeat

Numbered so `tests/fixtures.json` can `pin` a case to the class it exists for. Every one of
these is drawn from something that actually happened in this repo, or from a risk this
workflow carries that no other workflow here does. The test suite in `tests/` is derived
from this list, and `tests/README.md` is where it is enforced.

**§D1. An exit code sees nothing.** Every node here can exit 0 having written a number that
is wrong. 029 shipped this twice: a chain-order bug put every design at iPTM ~0.2
(`d5ba7487`), and a receptor trim moved the PAE floor out of reach so two runs scored 2/16
then 0/16 (`8e4772a7`). Neither moved an exit code; both looked like "the designs are bad."
Nothing in 039 is better protected — a wrong exposure reference produces flags that look
entirely ordinary.

**§D2. A reimplemented metric needs a calibration control, not a unit test.** TAP is a
paper, not a package, so node 03 is a reimplementation. A unit test can only show that the
code computes what we wrote down; it cannot show that what we wrote down is TAP. The
published CST mean (123.30 ± 16.60 PSH over 137 models) is the only external handle on that
question. See [the calibration problem](#the-calibration-problem).

**§D3. Don't re-derive an upstream fact.** Chain identity, residue numbering, CDR
boundaries and clone identity are each decided once and must be read, not recomputed.
`CLAUDE.md` names this as the recurring defect class in this repo. Where a fallback is
unavoidable, the node records which path it took.

**§D4. A check that passes for the wrong reason is worse than no check**, because it is
also evidence. 037 shipped four of them. This is why Gate A requires every check to be
shown failing under a corruption.

**§D5. A guard that cannot be shown refusing is not a guard.** These nodes call `fail()` on
46 distinct paths and **not one of them is asserted end to end today**. A refusal test needs
its counter-case too: a guard that refuses everything passes every refusal test.

**§D6. A metric that admits a degenerate input may reject, but never admit.** 040 measured
115 alanines scoring 95.81 on `plddt_binder`, past its 80.0 threshold and above the real
design. Any 039 metric that cannot tell a poly-alanine construct from an antibody is
reported and does not gate.

**§D7. A port the code writes and does not declare is silent data loss on Silva.** Silva
copies the declaration, not the directory, and matches an inputs entry by **basename**. 038
lost a whole alignment directory to `msa/*.a3m` this way and the run went green; 040's node
02 wrote two undeclared file families and `silva validate` reported "6 job(s) ok".

**§D8. A threshold whose provenance is not recorded is a number nobody can re-derive.**
Every bound in node 03 comes from Table 2 of one paper and must say so where it is used, not
only in the README.

**§D9. Documentation is part of the change, in the same commit** (`CLAUDE.md`). A README
describing the old behaviour is a bug, not a follow-up.

**§D10. Two names for one quantity.** `developability.csv` writes `flag_psh`, `flag_ppc`,
`flag_pnc`; `flags.csv`, node 06 and node 07 all write and read
`flag_psh_cdr_vicinity` and friends. Both files are internally consistent, nothing is
silently empty, and nothing reads the short names at all — which is the problem: a reader
comparing the two files has no way to know they are the same five flags.

**§D11. A measurement taken through the code's own parser shares the code's own bugs**, and
agrees with it for the wrong reason. The suite's probes parse their inputs by hand, with no
biotite, no Biopython and no ANARCI, for the same reason 038's `probe_entry.py` does.

**§D12. A per-clone failure must not become a silent omission.** Panels are the unit of
work here, and one unnumberable sequence must leave a recorded failed row rather than a
shorter table.

**§D13. When a test fails, suspect the harness first.** 038 found two defects in its own
suite — non-deterministic fixtures seeded from `hash()` of a `str`, and a judge that skipped
itself — and both had passed for a while. A suite is code and gets the same scrutiny.

**§D14. A fixture earns its place by measurement, never by reputation.** Every entry in
`fixtures.json` carries an `evidence` string recording what was measured and by what. Never
a recollection, never a citation standing in for a measurement.

## Verification plan

The acceptance criteria are [`tests/README.md`](tests/README.md) and
[`tests/fixtures.json`](tests/fixtures.json) beside it. This section is what they are
derived from, and the defect classes above are what *they* are derived from. There are two
gates and they answer different questions: Gate A asks whether the pipeline does what the
code says, and a machine decides it on every run; Gate B asks whether what the code says is
*right*, and only a measurement against something external can decide it.

Both must pass before this workflow merges as a **gate**. Failing Gate B and passing Gate A
is a coherent outcome — it means 039 merges as a **reporter**, with the red/amber bands
removed and the metrics shown as numbers rather than verdicts. That is a worse product and
an honest one. Shipping the bands on an uncalibrated metric is neither.

### Gate A — the suite, in the image

Mechanical, enforced by `tests/check_fixtures.py`, printed at the end of every run, and
behind its exit code:

1. **Zero `FAIL`.** Known gaps carry `"status": "open"`, report as `GAP`, and do not fail.
2. **Every `GAP` is listed under "Known gaps"** in `tests/README.md`, with what it is and
   why it is not fixed. An unlisted gap is a fail.
3. **Every check demonstrated non-vacuous, mechanically, every run** — the checker corrupts
   the tree it just judged and requires each passing check to fail under at least one
   corruption. A check no corruption breaks is `VACUOUS` and fails the gate (§D4).
4. **Every declared node actually exercised.** The judge reads the node list off the
   directory tree, not a list in its own source, and a declared node no case ran is a
   **fail** — deliberately not downgradeable to a gap. The first time this suite printed a
   met gate it had run two nodes of seven and satisfied every other item.
5. **Docs updated in the same commit** as the behaviour they describe (§D9).

A run on the host interpreter rather than in the image is a dry run and says so. The image
is the gate because the metrics depend on biotite's SASA, and a different biotite is a
different number.

### Gate B — the correctness gates, in increasing strength

Pre-registered here, before any of them has been run. Each gets its measured outcome
appended **in bold** underneath when it is; nothing here is deleted or reworded if the
answer is unwelcome, because the point of pre-registering is to make that impossible.

1. **`H1` — the one externally fixed number.** `compute_peptide_content` on promb's
   documented VH returns `0.7142857142857143` exactly. This is the only number in the whole
   workflow with a published expected value, and it is the only thing that can tell a
   correctly baked humanness database from a silently empty one.

2. **`H2`/`H3` — numbering, and the guards shown refusing.** Known VH/VL pairs get the chain
   types and IMGT CDR boundaries their literature entries state. A truncated Fv, a full IgG,
   an scFv and a nanobody presented with a light chain are each refused *naming the reason*,
   and at least two legitimate panels are still accepted, so no guard can pass by refusing
   everything (§D5).

3. **`M1` — the modeller bake.** CDR-H3 RMSD against solved structures lands near
   ImmuneBuilder's published 2.81 Å mean. This catches a broken weights bake or a wrong
   numbering handoff. It is **not** a validation of their model, and a pass here says nothing
   about whether any particular CDR-H3 is right.

4. **`D1` — the calibration control. The strongest gate here, and the one most likely to
   fail.** CDR-vicinity PSH over a panel of clinical-stage antibodies, compared against the
   published CST mean of **123.30 ± 16.60** (137 models). Node 03 already computes this
   offset and warns past 3 SD; this turns the warning into a recorded verdict. A large offset
   means the exposure reference is wrong — we normalise whole-residue relative ASA against
   Tien et al., TAP normalises side-chain relative ASA against Yang, Zhu and Blundell — and
   the thresholds then do not transfer. **If this gate is not met, the bands come out and 039
   merges as a reporter** (§D2). The verdict `NOT INTERPRETABLE` is available and expected on
   a first attempt: the bundled panel has two clones, and two antibodies cannot estimate a
   mean against that distribution. That is a verdict on the control, not on node 03.

5. **`D2`/`D3` — separation, and the degenerate negatives.** A clinical-stage therapeutic and
   a deliberately liability-loaded variant of it must separate on flag *direction*. Separately
   and more importantly: poly-alanine, poly-glutamate and scrambled-CDR constructs must come
   out green on **no** metric. Any metric that cannot tell those from an antibody is recorded
   as measured-but-not-gating, the way 040 had to do with `plddt_binder` (§D6). This is the
   one gate that can falsify the triage rather than the plumbing.

6. **`D4` — flag-direction agreement with the TAP web server.** On antibodies with published
   server output: green-versus-red disagreement is a bug in our reimplementation.
   Amber-band disagreement is **expected** and gets documented rather than fixed, because the
   amber bands are where a small calibration offset shows up first and where it matters least.

7. **`R1` — failure isolation.** One unnumberable sequence in a panel: the run completes, that
   clone carries a recorded failed row with its reason, and every declared output is still
   written (§D12).

**The judge must itself be shown refusing.** `tests/falsify_controls.sh` mutates one measured
number at a time and requires a `NOT MET` each time. 040 ran six mutations, got six refusals,
and that pass found two defects in the judge (§D13).

### Where this stands

**Nothing in Gate B has been run.** That is unchanged and it is the honest headline.

**Gate A is now met, in the image, on all seven nodes, with nothing blocked.** The image
builds, and the case
`the-bundled-panel-end-to-end-through-every-node` puts the bundled two-clone panel in at node
01 and lets every later node read whatever the node before it actually produced — real
ImmuneBuilder models, real biotite SASA, real AbLang2 probabilities — each node entered
through its own `run.sh` with `--network none`. The judged run is **22 cases, 105 checks, 0
FAIL, 0 gap, 39 of 39 passing checks falsified by one of 45 corruptions, nothing `VACUOUS`,
and 7 of 7 declared nodes exercised.** 45 of the 74 expectations in `fixtures.json` are now
enforced rather than open. Re-run on 2026-12-29 in the rebuilt image, which is the first time
these figures describe an image a non-root UID can use.

The gate now also carries a **non-root probe**: once per run, before any case, the image is
started as UID 65534 with nothing mounted and every weight and database is opened. It is
separate from the node runs for a mechanical reason, and the reason is worth writing down. A
node has to *write* its mounted job directory, and which UID can do that is a property of the
daemon rather than of the image: on the rootless daemon these runs use, container root maps to
the invoking host user, so passing `--user $(id -u)` -- the obvious way to mirror Silva -- maps
to a subordinate UID that owns nothing and cannot write the mount. That was tried here and
produced `PermissionError: './outputs/ranked_panel.csv'` from node 06 in 21 of 22 cases.
Whether a baked weight can be *read* by an arbitrary UID is a property of the image alone, so
the probe mounts nothing and the nodes keep the daemon's default user. Both facts are
recorded; neither is inferred.

**And node 03's arithmetic is checked against something other than itself.**
`tests/make_models.py` places atoms at coordinates it chooses and computes PSH, PPC, PNC, the
salt-bridge set, the CDR vicinity and SFvCSP from Kyte-Doolittle and Tien tables transcribed
from the papers rather than imported from the node or from biopython. Node 03 agrees to 1e-6
on every clone. Six cases that had been pre-registered and unimplementable now run:

- **PSH is four pair terms, each written out.** 0.5991935 over a five-residue heavy chain,
  with the 7.5 A cutoff excluding one pair and the 4 A vicinity rule including one framework
  residue. Drop the vicinity rule and the answer loses two terms; drop the cutoff and it
  gains one.
- **The salt-bridge substitution is visible from outside the node.** Two clones 0.3 A apart
  across the 3.2 A cutoff: PSH 0.7649 -> 0.3669 while PPC and PNC go 0.0 -> 0.04. The two
  move in opposite directions, because a bridged residue gains glycine's hydrophobicity and
  loses its charge, and a zero weight leaves the sum entirely.
- **A residue reported at exactly 0.075 relative exposure is counted as exposed.** The caged
  alanine measures 0.075457, which node 03 prints rounded to the threshold itself; the
  adjacent measurable value below it, one sphere point of area away at 0.074409, is excluded.
- **SFvCSP follows the chains and survives relabelling.** Four clones all built to |6| so
  magnitude cannot mask a sign error, including one pair that is the same molecule with H and
  L exchanged and must therefore report the same product.
- **A nanobody's SFvCSP is null, not 0.0.** Against a heavy chain carrying +3, so the 0.0 an
  absent chain would multiply to -- a value inside the green band -- is distinguishable.
- **Node 05's dry run resolves all nine real settings** including the installed ablang2
  version, honours the scan_region it is given, and writes nothing.

What this does not do is make node 03's numbers TAP's. Two independent readings of the same
formula can agree and both differ from the paper, and the three deviations in *The calibration
problem* are untouched by any of it.

A fifth Gate A item was added to make that claim mean something. The first time this suite
printed a met gate, it had run **two nodes of seven** and satisfied every other item —
because "zero FAIL" is trivially true over whichever part of a workflow happens to have
coverage. Item 5 reads the node list off the directory tree and **fails** on any declared
node no case ran; it is deliberately not downgradeable to a gap.

**What Gate A still does not establish** is that any number here is the number TAP defines.
It compares node 03 against constructions the suite built and against the chain's own
internal consistency, never against anything external. That is Gate B's job, and Gate B has
not been started.

The paragraphs below are the record of where Gate A stood **before** that run, kept in the
past tense because the argument for the whole exercise is in them. Nothing in them is a
current claim.

**Gate A had a suite, and it ran — over two of the seven nodes.** An AST pass over all
seven found that nodes 06 and 07 imported nothing third-party, not at module level and not
lazily, where the other five hid `anarci`, `ImmuneBuilder`, `Bio`, `biotite`, `promb` and
`ablang2`. So the harness drove those two on the host, over hand-built panels, judged from
the tree they left on disk: **15 cases, 69 checks, zero failures, zero gaps, and 24 of 24
passing checks broken on purpose by one of 28 corruptions with nothing `VACUOUS`** — 25 of
the 63 expectations in `fixtures.json` enforced at that point rather than open.

That was not Gate A and the judge said so on every run, in those words. Nodes 01-05 had
never run anywhere, so a green run then was a statement about a join and a report, not
about a measurement. What it settled was the part of the workflow a reader actually sees.

**Running it found six defects that reading had not**, which is the argument for the whole
exercise. The last two came only from putting all seven nodes in the image, and neither was
reachable by reading:

- **Node 05 failed on 100% of the clones it was ever given, and exited 0 doing it.** It
  handed AbLang2 a joined `"VH|VL"` string, where the paired model takes a `[heavy, light]`
  pair: AbLang2's `format_seq_input` wraps a bare string in a one-element list and
  `add_extra_tokens` then unpacks that into two names, so every clone raised `ValueError`.
  The node caught it per clone, recorded a reason, warned, wrote every declared output and
  returned 0 — which is the designed behaviour for a per-clone failure and exactly why
  nothing noticed. Output-existence checks could not see it; only asking whether the node
  did the thing it exists for could. Gate A item 5 did not catch this either: the node *was*
  exercised. The check that catches it now asserts the scan accounted for every clone **and**
  that at least one was scanned.
- **Fixing that exposed a second defect underneath it, of this repo's standing class.**
  AbLang2 scores the string it formats internally, `"<VH>|<VL>"` — four characters longer
  than `"VH|VL"` — so the node's hand-computed `{"VH": 0, "VL": len(VH) + 1}` offsets were
  wrong by one in VH and by three in VL. The guard meant to catch exactly this compared
  `len(probabilities) < len(query)`, and 234 rows against a 230-character query passes that.
  This defect could not have failed loudly: the rows exist, the probabilities are real, and
  it would have proposed mutations at the wrong residues indefinitely. §D3 again — a node
  re-deriving a fact its upstream owns. The offsets are now read off AbLang2's own
  `add_extra_tokens` and **verified** against each chain's annotated sequence before a single
  position is scored, the guard compares exactly, and a clone whose mapping cannot be verified
  is failed rather than guessed at. A check joins every proposal back to node 01's annotation
  on the IMGT number, sharing no arithmetic with the node it judges.

The first four, found by the host slice:

- Nodes 03 and 07 declared `models/*.pdb` as an input. Silva matches an inputs entry by
  **basename**, so a subdirectory glob stages nothing at all, and both nodes would have
  started with no `models/` directory on every real run. 038 lost a whole alignment
  directory to that exact declaration and the run went green. The fix is the bare directory
  name on both sides, and the suite now catches the class mechanically rather than by eye:
  `run_fixtures.py` stages by resolving each declared name, so a declaration that matches
  nothing is reported as `unstaged` instead of becoming an empty directory.
- Node 07's empty-viewer warning required the models glob to be **non-empty before
  warning**, so it could only fire in the harmless case — models present, none shortlisted —
  and stayed silent in the one that mattered, a models directory that never arrived. There
  are four causes of an empty viewer and they are not the same thing; there are now four
  states with four notes, exercised by four runs that differ only in what was staged.
- Node 06 preferred its own recount of `n_liabilities` over node 01's figure and said
  nothing. That is this repo's standing defect class verbatim — a node recomputing something
  an earlier node already decided (§D3).
- `flags.csv` describes a clone twice, as five colour columns and as an `n_red`/`n_amber`
  pair, and node 06 prefers the pair. The two can contradict each other, and the fixture
  that sets them in contradiction measured the consequence: **a clone whose
  `flag_psh_cdr_vicinity` reads `red` ranks first of eight**, because its `n_red` reads zero
  and it has the panel's highest humanness. Pre-registered before the run, confirmed by it.
  Both disagreements now emit a `WARNING` naming the clone and both figures.

Three more came out of a review of the finished branch, and all three are the same shape as
the four above — a value nothing measured presented as a measurement:

- **Node 06 read a blank as a zero, in one of the two places it reads it.** `main_sort_key`
  defaults a missing exposed-liability count to 99, so an unmeasured clone sinks to the
  bottom of the table; `clean_clones` defaulted the same blank to 0, so the same clone was
  simultaneously reported as carrying no flag and no exposed liability. The second is the one
  a user sees, because `panel_summary.json` is where the report's headline numbers come from.
  One clone failing in ImmuneBuilder is enough to reach it — node 03 writes that clone a
  failed row, node 06 reads blanks out of it, and the panel summary calls it clean. With
  `developability.csv` absent altogether every clone in the panel was reported clean. Fixed
  by `measured_zero`, by leaving the flag counts blank where nothing measured them, and by a
  `WARNING` naming the clones nothing judged. The fixture whose hand-written answer was "all
  three clones are clean" now reads "none of them is", which is what the defect looked like
  from outside.
- **Node 05's re-screen compared motif names, not positions.** The node exists to stop a
  language model proposing the asparagine that completes an N-glycosylation sequon, and
  `introduced_motifs` reduced both hit sets to bare names before comparing them — so once a
  chain carried one sequon anywhere, a substitution completing a second one was reported as
  introducing nothing and the proposal was kept. Most chains carry one: the default set also
  holds `M` and `N[SHAT]`. A point substitution preserves the sequence's length, so the
  offsets `find_motif_hits` already returned line up exactly and the comparison is now made
  on `(name, offset)` pairs.
- **Node 07 embedded its payload with `json.dumps`, which does not escape `<`.** A clone id
  holding `</script>` closed the data block and had the remainder of it parsed as markup.
  Node 01 takes `clone_id` verbatim from the user's panel CSV with no character validation,
  so this was reachable from an ordinary input file rather than only from a hostile one.
  `embed_json` now escapes the markup characters and the two JavaScript line terminators, and
  `escape` covers the apostrophe as well as the quote.

A second review pass took three more, two of them the same shape again and one in the image:

- **Node 04 averaged over the chains that scored.** Right for a nanobody, which has one chain
  and should not be penalised for it; wrong in silence for a paired clone whose light chain
  raised inside promb, which kept an `ok` row whose `mean_peptide_content` covered the heavy
  chain alone — and node 06 ranks on that column, as criterion 4 of the policy. Only
  `humanness.json` recorded the failure; `humanness.csv`, which nodes 06 and 07 read, said
  `ok`. Such a clone is now `partial` with the chain named, and node 06 reads `partial` as a
  degraded stage rather than ignoring any status that is not `failed`.
- **Node 06 classified none of its inputs.** Nodes 03 and 07 each carry a `classify_models`
  for their one optional input, and node 06, which has six, carried nothing: an absent
  `developability.csv` and a `developability.csv` that scored no clone produced the same
  table. `classify_input` now puts each one in `absent` / `empty` / `present`,
  `panel_summary.json` carries the map, and the pair that decides every threshold is named in
  a `WARNING` when it is missing.
- **The image could not be read by a non-root UID, and said nothing about where its weights
  were.** 038's issue #290 with a different mechanism. Silva runs containers as the invoking
  host's UID, which has no `/etc/passwd` entry, so `HOME` resolves to `/` and anything
  caching under `$HOME` dies on a read-only root; 039's Dockerfile had no `HOME` override.
  The weights were worse. The first fix written here chmod-ed `$HF_HOME`, on the assumption
  that AbLang2 fetches through huggingface_hub — and **the build failed on it**, because
  `/models/hf` does not exist and never did. Measuring the shipped image instead of reasoning
  about it: nothing in the installed `ImmuneBuilder`, `ablang2` or `promb` reads `HF_HOME`,
  `PROMB_CACHE` or `TORCH_HOME`, `/models` was absent altogether, and every weight lives in
  site-packages. AbLang2's `load_model.py` joins the folder onto its own `__file__`,
  downloads a tar.gz and extracts it with `tar -zxvf` as root, which restores the owner and
  mode stored in the archive: `model.pt` (179 MB) and `hparams.json` sat `-rwx------
  1000:1000`, readable by root through `DAC_OVERRIDE` and by nobody else. Node 05 would have
  failed on every Silva run. ImmuneBuilder's weights were already `0644` and promb ships its
  three databases inside the wheel, so neither needed anything — both measured, not assumed.
  The chmod now asks the package where its weights are, the three `/models` directories are
  created `1777` so the declared paths are true rather than decorative, and `HOME`,
  `XDG_CACHE_HOME`, `MPLCONFIGDIR` and `TMPDIR` point at `/tmp`.

A fifth finding was mine rather than the code's, and is recorded in `tests/README.md`
because a check that fails for the wrong reason is worth little more than one that passes
for the wrong reason (§D4): the caveat check first looked for node 06's wording from
`panel_summary.json`, which the report renders further down the page, and reported a defect
where the report's own "How to read this report" block was already correct.

**Done:** every script byte-compiles, and `tests/unit_checks.py` covers the dependency-free
logic — CDR/anchor derivation from the border tables, liability motif scanning (including the
unpaired-cysteine rule and position reporting), hydrophobicity normalization to [1,2], the
charge table, PSH/PPC/PNC summation on a hand-built synthetic geometry with a known answer,
salt-bridge detection, flag boundary conditions at every Table 2 threshold, and panel ranking
order. Run with `python3 -I tests/unit_checks.py`, which reports them as the eighteen units
`fixtures.json` names and reads that list out of the file rather than restating it.

Those 141 checks are necessary and they are **not a gate**, for a reason worth stating plainly:
they build residues in memory and call node 03's own functions on them, so they share every
assumption with the code under test (§D11). Not one of them would notice a wrong file format,
a mis-staged input, or a model whose residues were renumbered on the way in. Moving them under
the suite and giving the suite probes that parse their inputs by hand is what makes the
difference between a unit test and a gate.

**Outstanding — nothing below has been run.** Each item names the Gate B control that
enforces it, so the two lists cannot drift apart; items with no control are Gate A's work or
are prerequisites for the image.

1. **Image builds.** *(prerequisite)* `docker build` completes; the four bake steps print their ready messages,
   including the ANARCI numbering smoke test.

   **Closed, and it builds.** `antibody-triage:2026_11_11`, 4.59 GB, on 2026-11-24. The
   question this item existed to answer — whether bioconda's `anarci` co-solves with
   `openmm` and `pdbfixer` at python 3.11 — is answered **yes, with no conflicts**:
   `Solving environment: ...working... done` in 47.8 s. Every bake printed its message
   (`ImmuneBuilder weights ready`, `AbLang2 weights ready`, `promb human-oas database
   ready`) and the smoke test numbered a known VH under IMGT (`ANARCI ok`, 0.225 s).

   The ImmuneBuilder weight bake dominates at **2439 s of the build**, against 157 s for
   AbLang2 and 2.8 s for promb. Worth knowing before anyone treats a rebuild as cheap.

   Two findings came out of the build that this item was not looking for:

   - **The base image is deprecated.** `continuumio/miniconda3` prints `::warning::This
     image is deprecated. Updates ... will be discontinued after Miniconda version 26.7.x`
     and points at `anaconda/miniconda`. It prints this on **every container start**, not
     only at build, so the line will appear in all seven nodes' logs on Silva — which is
     how a real warning gets trained out of a reader.
   - **`FROM continuumio/miniconda3` is unpinned**, so the next build of this Dockerfile is
     not the image measured above. Every unpinned version in the README's table was chosen
     by the solver on one date. `biotite` matters most: it supplies the Shrake-Rupley SASA
     behind every developability metric, so a different `biotite` is a different PSH, and
     node 03's `implementation` block does not record which one it ran.
2. **Versions pinned.** *(prerequisite)* `pip list` shows ImmuneBuilder 1.2, ablang2 0.2.1, promb 1.0.2;
   `conda list` shows anarci, openmm, pdbfixer. Record resolved versions in the README.

   **Closed. Measured out of the built image rather than read off the Dockerfile**, and
   recorded in the README's *Resolved versions* table. The three pins held exactly
   (ImmuneBuilder 1.2, ablang2 0.2.1, promb 1.0.2); the solver chose python 3.11.18,
   anarci 2024.05.21, hmmer 3.4, openmm 8.6.1, pdbfixer 1.12, torch 2.15.0+cpu, biotite
   1.6.0, biopython 1.88, numpy 2.4.6, scipy 1.17.1, pandas 3.1.1.

   One wrinkle worth writing down because it will otherwise read as a contradiction:
   **`anarci` reports two versions.** conda calls the package `2024.05.21`; the Python
   distribution metadata calls it `1.3`. A provenance field recording either is correct,
   and the two are the same package.

   Getting here took a detour worth recording, because it is this workflow's own defect
   class in a tool rather than in a test. The build was blocked on the GPU box sitting at
   97% disk, and the clean-up I proposed was wrong twice over. I attributed ~26 GB of
   reclaimable space to dangling images, reading `docker system df -v`'s UNIQUE SIZE
   column; `docker image prune` then deleted 7 dangling images and reclaimed **0 B**,
   because those layers were pinned by build-cache records and not by the images. The
   space actually came from `builder prune`: **25.98 GB**, against the **366 kB** that
   `docker system df` reported for build cache. The estimate was right — ~37 GB predicted,
   35.6 GB returned — for entirely the wrong reason, which is a summary view agreeing with
   a conclusion it did not support (§D4).

   The box also appeared to be down for the better part of an hour, with no ping and no
   SSH, and it was not: it had been up 97 days. The Tailscale client had been
   re-authenticated onto the wrong tailnet, where it held zero peers and sat pending an
   admin approval that would never have helped. The symptom was read correctly and the
   cause wrongly.
3. **Node 04 against a published value.** *(`H1`)* `compute_peptide_content` on promb's documented VH
   returns 0.7142857142857143. The only check with an externally fixed expected number.
4. **Node 02 against the published benchmark.** *(`M1`)* Model antibodies with solved structures and
   confirm CDR-H3 RMSD lands near upstream's reported 2.81 Å average. Catches a broken weights
   bake rather than validating their model.
5. **Node 01 numbering sanity.** *(`H2`, `H3`)* Known VH/VL pairs get the expected chain types and CDR
   boundaries under IMGT; a truncated sequence and a full IgG are both rejected with a reason.
6. **Node 03 against the CST distribution.** *(`D1`)* Run the bundled panel and compare CDR-vicinity PSH
   against the published CST mean of 123.30 ± 16.60. A mean far outside that range means the
   exposure reference or the normalization is wrong, not that the antibodies are unusual.
7. **Node 03 flag agreement.** *(`D4`)* Pick antibodies with published TAP web-server output and compare
   **flag direction**, not values. Amber-band disagreement is expected and must be documented;
   green-vs-red disagreement is a bug.
8. **Liability scan against hand annotation.** *(Gate A, `fixtures` section)* A sequence with a planted N-glycosylation sequon,
   an NG and a free cysteine is flagged for exactly those and nothing else. (Covered
   synthetically in the unit tests; still worth doing against a real sequence.)
9. **Node 05 re-screening actually screens.** *(Gate A, `downstream` section)* Construct a case where the top proposal introduces
   an NG motif and confirm it is dropped with a recorded reason. (Unit-tested synthetically.)

   **Now closed, and it needed the defect fixed first.** Node 05 ran in the image and
   screened for real: over the bundled panel it kept 5 proposals and **dropped 3 by the
   re-screen**, so the screening path is exercised rather than inferred. Reaching that
   required fixing the two defects that had made the node fail on every clone it was ever
   given. Node 06's consumption of its output was already measured end to end: only
   `verdict=kept` rows count toward `n_proposals`, over clones carrying both kept and
   dropped proposals, and the corruption that inflates the count by one is caught
   (`proposals_counted_only_when_kept`). A node that counted every row would have inflated
   every clone, and nothing else in the suite would have noticed.
10. **Panel-scale run.** *(`R1` covers the failure half; the timing claim is its own measurement)* A few hundred clones end to end on CPU; record wall clock per node to
    substantiate the cost claim in the README. The claim must be deleted or corrected if the
    measurement disagrees.
11. **Failure isolation.** *(`R1`)* Inject one unnumberable sequence into a panel and confirm the run
    completes with that clone marked failed.

    **Partly measured, at the join rather than at the source.** Injecting an unnumberable
    sequence needs node 01 and therefore the image. What is measured is what happens to such
    a clone once it reaches node 06: it keeps its row, loses its rank, sorts last of eight,
    carries the reason string from whichever stage failed, and is excluded from the panel's
    humanness mean — and the corruption that moves it to the top with a rank is caught
    (`unscorable_clones_sort_last`). The failed clone is given a humanness score far from
    the rest on purpose, so a summary that averaged every row rather than the scorable ones
    moves detectably.

## Scientific caveats this workflow must not paper over

- **Developability flags are risk indicators, not predictions of clinical success.** The TAP
  thresholds describe where clinical-stage antibodies sit; sitting outside them is a reason to
  look, not a reason to kill a clone. Approved therapeutics violate these guidelines.
- **Our metrics are TAP-style, not TAP**, and carry a calibration offset of unknown size.
- **Humanness is not immunogenicity.** No T-cell epitope prediction is performed.
- **Predicted structures carry error**, and CDR-H3 — the loop that matters most and is modelled
  worst — carries the most. The per-residue error estimate is in the B-factors and the report
  shows it next to any structure-derived metric.
- **AbLang2 proposals are likelihood-based, not affinity-based.** A high-probability mutant is
  one that looks like a natural antibody, which is not the same as one that binds better. They
  are bench hypotheses.
- **No antigen is considered anywhere**, so nothing here speaks to potency, specificity or
  epitope coverage.
- **Germline bias.** Both the language model and the humanness reference are built from observed
  repertoires, so unusual-but-fine clones score worse than common-but-mediocre ones.
- **Nanobody metrics are uncalibrated** — see open item 9.

## References

- [Raybould et al., *Five computational developability guidelines for therapeutic antibody
  profiling*, PNAS 2019](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6410772/) — TAP's
  guidelines, formulas and Table 2 thresholds. CC BY. DOI `10.1073/pnas.1810576116`.
- [Tien et al., *Maximum allowed solvent accessibilites of residues in proteins*, PLoS ONE
  2013](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3836772/) — the Ala-X-Ala exposure
  reference.
- [brennanaba/ImmuneBuilder](https://github.com/brennanaba/ImmuneBuilder) — ABodyBuilder2 /
  NanoBodyBuilder2, BSD-3.
- [oxpig/ANARCI](https://github.com/oxpig/ANARCI) — numbering, BSD-3.
- [oxpig/ANARCII](https://github.com/oxpig/ANARCII) — the successor, BSD-3; see open item 4.
- [prihoda/abnumber](https://github.com/prihoda/abnumber) — the CDR border tables, MIT.
- [oxpig/AbLang2](https://github.com/oxpig/AbLang2) — paired antibody language model, BSD-3.
- [MSDLLCPapers/promb](https://github.com/MSDLLCPapers/promb) — human peptide prevalence, MIT.
- [Merck/BioPhi](https://github.com/Merck/BioPhi) — Sapiens humanization and OASis, MIT; not
  used here, see the scope table.
- [README.md](README.md) — the user-facing workflow documentation.
