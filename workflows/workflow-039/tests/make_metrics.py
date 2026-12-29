#!/usr/bin/env python3
"""Synthetic inputs for nodes 06 and 07, whose correct answer is known by construction.

Why this exists
---------------
Nodes 06 and 07 import nothing third-party -- not even lazily -- so they are the only part
of this workflow that runs end to end on a bare host, with no image and no scientific
stack. They are also where the workflow's output actually gets decided: node 06 turns five
tables into a rank, and node 07 is the only thing a user reads. A harness that could not
reach them would be checking the parts nobody sees.

They read structured output rather than a model, which is what makes a hand-built panel
exercise them exactly as a real one does, and deterministically -- the argument 040 used to
reach its scorer without a GPU.

How the expectation is established
----------------------------------
Not by sorting. This file does not reimplement `main_sort_key`; a generator that computed
the expected order the way the node computes it would agree with the node's bugs (D11 --
"a measurement taken through the code's own parser shares the code's own bugs"). Instead
the panel is a hand-written table whose intended rank is a literal column, and every
adjacent pair in it differs at EXACTLY ONE tier of the ranking policy while being equal at
every earlier tier. So each tier of the policy is the sole discriminator for exactly one
pair, and dropping any tier provably inverts that pair -- the panel is non-vacuous against
each tier separately, by construction, and `expected.json` records which pair pins which
tier so the judge can say what a failure means.

Three traps are built in deliberately, each one a defect class this repo has hit:

  * `n_liabilities` in annotations.csv disagrees with the number of rows in
    liabilities.csv for clone_01 (99 against 5). Node 01 already decided that count and
    node 06 recounts it, which is CLAUDE.md's "don't re-derive upstream facts" class. The
    expectation records which number reaches the output and that the disagreement is
    silent.
  * The ranking must NOT move with `n_liabilities`, so clone_01 -- rank 1 -- is given the
    MOST liabilities of any clone. A node that ranked on the wrong liability column sends
    it to the bottom.
  * clone_08's annotations row has no `receptor_type`, so the documented fallback to
    developability.csv is exercised rather than assumed.

Column lists are read out of the producing node's own source, never restated here. A
harness carrying its own copy of a field list keeps passing after the node changes, which
is the defect 040's run_fixtures.py avoids by reading globs out of job.toml.

The model PDBs this writes are deliberately NOT construction-known geometry: node 07 reads
a model as opaque text and embeds it, so three atoms are enough to exercise its four
staging states. Geometry whose TAP answer is known by construction is make_models.py's
job, for node 03, and that needs the image.

Usage:
  python3 -I tests/make_metrics.py <outdir> [--case NAME] [--models STATE] [--top-n N]
  python3 -I tests/make_metrics.py --list
"""
import ast
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
WF = os.path.dirname(HERE)
NODES = ["01-annotate", "02-model-fv", "03-developability", "04-humanness",
         "05-mutate-scan", "06-rank", "07-report"]

MODEL_STATES = ["staged", "absent", "empty", "none-shortlisted"]


# --------------------------------------------------------------------------- source of truth

def _string_lists(tree):
    """Every name assigned a list whose elements are all string literals."""
    found = {}
    for node in ast.walk(tree):
        if not isinstance(node, ast.Assign) or not isinstance(node.value, (ast.List, ast.Tuple)):
            continue
        items = [e.value for e in node.value.elts
                 if isinstance(e, ast.Constant) and isinstance(e.value, str)]
        if not node.value.elts or len(items) != len(node.value.elts):
            continue
        for target in node.targets:
            if isinstance(target, ast.Name):
                found[target.id] = items
    return found


def _writers(tree):
    """{basename of an ./outputs/ csv: the fieldnames variable its DictWriter was given}."""
    found = {}
    for node in ast.walk(tree):
        if not isinstance(node, ast.With):
            continue
        opened = []
        for item in node.items:
            call = item.context_expr
            if (isinstance(call, ast.Call) and isinstance(call.func, ast.Name)
                    and call.func.id == "open" and call.args
                    and isinstance(call.args[0], ast.Constant)
                    and isinstance(call.args[0].value, str)
                    and call.args[0].value.startswith("./outputs/")):
                opened.append(os.path.basename(call.args[0].value))
        if not opened:
            continue
        for inner in ast.walk(node):
            if (isinstance(inner, ast.Call) and isinstance(inner.func, ast.Attribute)
                    and inner.func.attr == "DictWriter"):
                for keyword in inner.keywords:
                    if keyword.arg == "fieldnames" and isinstance(keyword.value, ast.Name):
                        for name in opened:
                            found.setdefault(name, keyword.value.id)
    return found


_FIELDS = {}


def fields_for(filename):
    """The header of <filename>, read out of whichever node writes it.

    A loud failure here is the point: if a node renames its field list, this stops rather
    than generating a panel with yesterday's columns.
    """
    if filename in _FIELDS:
        return _FIELDS[filename]
    for node in NODES:
        path = os.path.join(WF, node, "script.py")
        tree = ast.parse(open(path).read())
        writers = _writers(tree)
        if filename not in writers:
            continue
        name = writers[filename]
        lists = _string_lists(tree)
        if name not in lists:
            raise SystemExit(
                f"make_metrics: {node} writes {filename} with fieldnames={name}, and that "
                f"name is not a module- or function-level list of string literals in its "
                f"source. Read it from the source of truth or this generator drifts."
            )
        _FIELDS[filename] = lists[name]
        return _FIELDS[filename]
    raise SystemExit(
        f"make_metrics: no node in {NODES} writes ./outputs/{filename}. Either the "
        f"producer was renamed or this generator is building an input nothing feeds."
    )


def cst_reference():
    """Node 03's CST_REFERENCE, so the published numbers live in exactly one place."""
    tree = ast.parse(open(os.path.join(WF, "03-developability", "script.py")).read())
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(
                isinstance(t, ast.Name) and t.id == "CST_REFERENCE" for t in node.targets):
            return ast.literal_eval(node.value)
    raise SystemExit("make_metrics: CST_REFERENCE not found in 03-developability/script.py")


# --------------------------------------------------------------------------- the panel

# clone_id, intended rank, red, exposed-high, amber, peptide content, v identity, status,
# rows in liabilities.csv, kept proposals, dropped proposals, the ONE tier that separates
# this clone from the one above it.
#
# Read the last column down the table: every tier of the ranking policy appears exactly
# once, so each one is pinned by a single adjacent pair and nothing is pinned twice.
PANEL = [
    ("clone_01", 1, 0, 0, 0, 0.9000, 0.88, "ok",     5, 0, 2, "first row"),
    ("clone_02", 2, 0, 0, 0, 0.8000, 0.86, "ok",     4, 3, 0, "mean_peptide_content"),
    ("clone_07", 3, 0, 0, 0, 0.1000, 0.50, "ok",     3, 1, 1, "mean_peptide_content"),
    ("clone_08", 4, 0, 0, 0, 0.1000, 0.50, "ok",     2, 0, 0, "clone_id"),
    ("clone_03", 5, 0, 0, 1, 0.9500, 0.91, "ok",     0, 2, 0, "n_amber_flags"),
    ("clone_04", 6, 0, 1, 0, 0.9900, 0.95, "ok",     0, 0, 0, "n_exposed_high_liabilities"),
    ("clone_05", 7, 1, 0, 0, 0.9900, 0.95, "ok",     0, 1, 0, "n_red_flags"),
    ("clone_06", "", 0, 0, 0, 0.0100, 0.10, "failed", 1, 0, 0, "status"),
]

# Hand-written, not sorted. In `disagree` mode flags.csv says n_red=0 for clone_05 while
# its flag column still reads "red"; the specification is that the explicit count wins, so
# clone_05 -- which has the panel's highest peptide content -- is expected to come FIRST.
# If node 06 counted the colours instead, it stays at rank 7.
EXPECTED_ORDER = {
    "explicit": ["clone_01", "clone_02", "clone_07", "clone_08",
                 "clone_03", "clone_04", "clone_05", "clone_06"],
    "derived":  ["clone_01", "clone_02", "clone_07", "clone_08",
                 "clone_03", "clone_04", "clone_05", "clone_06"],
    "disagree": ["clone_05", "clone_01", "clone_02", "clone_07", "clone_08",
                 "clone_03", "clone_04", "clone_06"],
}

FLAG_COLUMNS = ["flag_total_cdr_length", "flag_psh_cdr_vicinity", "flag_ppc_cdr_vicinity",
                "flag_pnc_cdr_vicinity", "flag_sfvcsp"]

# annotations.csv claims 99 liabilities for clone_01; liabilities.csv has 5 rows for it.
# Node 01 decided that number and node 06 recounts it. Which one reaches the output is an
# expectation, not a guess.
LIABILITY_COUNT_TRAP = ("clone_01", 99)

AMINO = "QVQLVQSGAEVKKPGASVKVSCKASGYTFTSYGISWVRQAPGQGLEWMGWISAYNGNTNYAQKLQG"


def _row(filename, values):
    """A row with exactly the producer's header, values filled in, everything else blank."""
    header = fields_for(filename)
    unknown = sorted(set(values) - set(header))
    if unknown:
        raise SystemExit(
            f"make_metrics: {filename} has no column(s) {unknown}. Its header is read from "
            f"the node that writes it, so this is a rename the generator must follow."
        )
    return {name: values.get(name, "") for name in header}


def _write_csv(path, filename, rows):
    header = fields_for(filename)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def build_panel(outdir, flags_mode, top_n):
    inputs = os.path.join(outdir, "inputs")
    os.makedirs(inputs, exist_ok=True)

    annotations, developability, flags, humanness, models = [], [], [], [], []
    liabilities, proposals = [], []

    for (clone, _rank, red, high, amber, content, identity, status,
         n_liab, kept, dropped, _sep) in PANEL:
        failed = status == "failed"
        reason = "annotation failed: no numberable heavy chain" if failed else ""
        n_liab_claim = LIABILITY_COUNT_TRAP[1] if clone == LIABILITY_COUNT_TRAP[0] else n_liab
        annotations.append(_row("annotations.csv", {
            "clone_id": clone,
            # clone_08 has none, so node 06's documented fallback to developability.csv is
            # exercised rather than assumed.
            "receptor_type": "" if clone == "clone_08" else "Fv",
            "vh_chain_type": "H", "vl_chain_type": "K",
            "vh_length": 120, "vl_length": 107,
            "total_cdr_length": 58 + len(clone), "cdrh3": "ARDYW" + clone[-2:],
            "cdrh3_length": 7, "vh_v_gene": "IGHV1-69", "vl_v_gene": "IGKV1-39",
            "vh_v_identity": identity, "vl_v_identity": identity,
            "n_liabilities": n_liab_claim, "n_cdr_liabilities": 0,
            "status": status, "reason": reason,
        }))
        for index in range(n_liab):
            liabilities.append(_row("liabilities.csv", {
                "clone_id": clone, "chain": "VH" if index % 2 == 0 else "VL",
                "motif": "NxS/T" if index % 2 == 0 else "DG",
                "severity": "high" if index % 3 == 0 else "medium",
                "residues": "NGS", "position": 55 + index, "region": "CDRH2",
                "in_cdr": "yes", "seq_index": 54 + index, "note": "synthetic",
            }))
        if failed:
            # A failed clone still gets rows from the later nodes saying so, which is what
            # a real run produces: nothing drops a clone, every stage records its verdict.
            developability.append(_row("developability.csv", {
                "clone_id": clone, "status": "failed",
                "reason": "no model from node 02 for this clone",
            }))
            humanness.append(_row("humanness.csv", {
                "clone_id": clone, "status": "failed",
                "reason": "no numberable chain", "mean_peptide_content": content,
                "mean_v_identity": identity, "germline_species": "",
            }))
            models.append(_row("model_summary.csv", {
                "clone_id": clone, "status": "failed", "reason": "annotation failed",
            }))
            flags.append(_row("flags.csv", {"clone_id": clone}))
            continue

        developability.append(_row("developability.csv", {
            "clone_id": clone, "receptor_type": "Fab",
            "total_cdr_length": 58 + len(clone),
            "psh_cdr_vicinity": round(110.0 + 10 * red + 5 * amber, 2),
            "ppc_cdr_vicinity": round(0.8 + 0.1 * high, 2),
            "pnc_cdr_vicinity": 1.4, "sfvcsp": round(12.5 - 3 * red, 2),
            "isoelectric_point": 8.21, "n_residues": 227, "n_exposed": 96,
            "n_cdr_vicinity": 44, "n_salt_bridges": 6,
            "n_exposed_liabilities": high + amber,
            "n_exposed_high_liabilities": high,
            "flag_total_cdr_length": "green", "flag_psh": "green",
            "flag_ppc": "green", "flag_pnc": "green", "flag_sfvcsp": "green",
            "thresholds_calibrated": "no", "status": "ok", "reason": "",
        }))
        humanness.append(_row("humanness.csv", {
            "clone_id": clone, "receptor_type": "Fv",
            "mean_peptide_content": content, "vh_peptide_content": content,
            "vl_peptide_content": content, "vh_v_gene": "IGHV1-69",
            "vh_v_identity": identity, "vl_v_gene": "IGKV1-39",
            "vl_v_identity": identity, "mean_v_identity": identity,
            "germline_species": "human", "n_non_human_peptides": 4,
            "status": "ok", "reason": "",
        }))
        models.append(_row("model_summary.csv", {
            "clone_id": clone, "receptor_type": "Fv",
            "model_file": f"models/{clone}.pdb", "refinement": "openmm",
            "n_residues_modelled": 227, "mean_error_angstrom": 1.02,
            "max_error_angstrom": 3.44, "cdrh3_mean_error_angstrom": 2.81,
            "seconds": 12.5, "status": "ok", "reason": "",
        }))

        colours = dict.fromkeys(FLAG_COLUMNS, "green")
        if red:
            colours["flag_psh_cdr_vicinity"] = "red"
        if amber:
            colours["flag_total_cdr_length"] = "amber"
        flag_row = {"clone_id": clone, **colours}
        if flags_mode == "explicit":
            flag_row["n_red"], flag_row["n_amber"] = red, amber
        elif flags_mode == "disagree":
            # The colour still says red; the count says none. The spec is that the count
            # wins, and nothing anywhere reports that the two disagreed.
            flag_row["n_red"], flag_row["n_amber"] = 0, amber
        flags.append(_row("flags.csv", flag_row))

        for index in range(kept + dropped):
            verdict = "kept" if index < kept else "dropped"
            proposals.append(_row("proposals.csv", {
                "clone_id": clone, "chain": "VH", "position": 60 + index,
                "region": "CDRH2", "wild_type": "N", "mutant": "Q",
                "wt_probability": 0.11, "mutant_probability": 0.42,
                "probability_gain": 0.31, "rank": index + 1, "verdict": verdict,
                "reason": "" if verdict == "kept" else "introduces a new DG motif",
            }))

    _write_csv(os.path.join(inputs, "annotations.csv"), "annotations.csv", annotations)
    _write_csv(os.path.join(inputs, "liabilities.csv"), "liabilities.csv", liabilities)
    _write_csv(os.path.join(inputs, "developability.csv"), "developability.csv", developability)
    _write_csv(os.path.join(inputs, "flags.csv"), "flags.csv", flags)
    _write_csv(os.path.join(inputs, "humanness.csv"), "humanness.csv", humanness)
    _write_csv(os.path.join(inputs, "proposals.csv"), "proposals.csv", proposals)
    _write_csv(os.path.join(inputs, "model_summary.csv"), "model_summary.csv", models)
    return expectation(flags_mode, top_n)


def expectation(flags_mode, top_n):
    """What the panel is, by construction. Hand-written throughout; nothing is sorted here."""
    spec = {clone: row for row in PANEL for clone in (row[0],)}
    order = EXPECTED_ORDER[flags_mode]
    effective_red = {clone: (0 if flags_mode == "disagree" else spec[clone][2])
                     for clone in spec}

    ranks, shortlist, position = {}, [], 0
    for clone in order:
        position += 1
        if spec[clone][7] == "failed":
            ranks[clone] = ""
        else:
            ranks[clone] = position
            if position <= top_n:
                shortlist.append(clone)

    scorable = [c for c in order if spec[c][7] != "failed"]
    contents = [spec[c][5] for c in scorable]
    clean = [c for c in scorable
             if effective_red[c] == 0 and spec[c][4] == 0 and spec[c][3] == 0]

    return {
        "case": f"rank_order_{flags_mode}",
        "flags_mode": flags_mode,
        "top_n": top_n,
        "how_the_expectation_was_made": (
            "Hand-written. The order is a literal column of the PANEL table in "
            "make_metrics.py, not the output of a sort, so it cannot agree with a bug in "
            "main_sort_key (D11)."
        ),
        "rank_order": order,
        "ranks": ranks,
        "shortlist": shortlist,
        "n_clones": len(order),
        "n_scorable": len(scorable),
        "n_failed": sum(1 for c in order if spec[c][7] == "failed"),
        "n_partial": 0,
        "clean_clones": clean,
        "peptide_content_mean": sum(contents) / len(contents),
        "peptide_content_min": min(contents),
        "peptide_content_max": max(contents),
        "n_red_total": sum(effective_red[c] for c in scorable),
        "n_amber_total": sum(spec[c][4] for c in scorable),
        # From liabilities.csv rows, NOT from annotations.csv's own n_liabilities column.
        "n_liabilities": {c: spec[c][8] for c in order},
        "n_proposals": {c: spec[c][9] for c in order},
        "n_proposals_total": sum(spec[c][9] for c in order),
        "receptor_type": {c: ("Fab" if c == "clone_08" else "Fv") for c in order},
        "traps": {
            "liability_count_disagreement": {
                "clone": LIABILITY_COUNT_TRAP[0],
                "annotations_csv_claims": LIABILITY_COUNT_TRAP[1],
                "liabilities_csv_rows": spec[LIABILITY_COUNT_TRAP[0]][8],
                "expected_in_output": spec[LIABILITY_COUNT_TRAP[0]][8],
                "why": (
                    "Node 01 decided this count and node 06 recounts it from the hit rows. "
                    "The recount is the one that reaches the user and nothing reports that "
                    "the two disagreed -- CLAUDE.md's re-derived-upstream-fact class."
                ),
            },
            "ranking_must_ignore_n_liabilities": {
                "clone": "clone_01",
                "rank": 1,
                "liabilities": spec["clone_01"][8],
                "why": ("Rank 1 carries the most liabilities in the panel, so a node that "
                        "ranked on the wrong liability column sends it to the bottom."),
            },
            "receptor_type_fallback": {
                "clone": "clone_08",
                "annotations_csv": "",
                "developability_csv": "Fab",
                "expected_in_output": "Fab",
            },
        },
        "tier_discriminators": [
            {"below": row[0], "above": PANEL[index - 1][0], "tier": row[11]}
            for index, row in enumerate(PANEL) if index > 0
        ],
    }


# --------------------------------------------------------------------------- node 07 extras

def build_report_inputs(outdir, models_state, shortlist):
    """The four JSONs and the models/ directory node 07 reads, beside node 06's output."""
    inputs = os.path.join(outdir, "inputs")
    os.makedirs(inputs, exist_ok=True)
    cst = cst_reference()

    clones = {}
    for row in PANEL:
        clone = row[0]
        clones[clone] = {
            "per_residue": [
                {"chain": "H", "position": 55, "region": "CDRH2", "relative_asa": 0.31},
                {"chain": "H", "position": 99, "region": "CDRH3", "relative_asa": 0.44},
                {"chain": "L", "position": 50, "region": "FR2", "relative_asa": 0.12},
            ],
            "exposed_liabilities": [
                {"chain": "VH", "position": 55, "motif": "NxS/T", "exposed": True},
                {"chain": "VL", "position": 31, "motif": "DG", "exposed": False},
            ],
        }

    with open(os.path.join(inputs, "developability.json"), "w") as handle:
        json.dump({
            "models_state": "staged",
            "implementation": {
                "asa_reference": "Tien et al. 2013 whole-residue maxima",
                "exposure_threshold_relative_asa": 0.075,
            },
            "calibration": {
                "cst_reference": cst,
                "panel_psh_offset": "synthetic panel; no calibration claim is made",
                "known_deviations": [
                    "whole-residue relative ASA where TAP uses side-chain relative ASA",
                ],
                "interpretation": "Synthetic fixture panel. These numbers rank nothing real.",
                "threshold_source": "Raybould et al. 2019 Table 2",
            },
            "clones": clones,
        }, handle, indent=2)

    with open(os.path.join(inputs, "humanness.json"), "w") as handle:
        json.dump({
            "score_definition": "Fraction of 9-mers observed in >=10% of human subjects.",
            "caveat": "Humanness is not immunogenicity.",
            "settings": {"peptide_length": 9, "subject_fraction": 0.1},
            "n_scored": len([r for r in PANEL if r[7] != "failed"]),
        }, handle, indent=2)

    with open(os.path.join(inputs, "scan_manifest.json"), "w") as handle:
        json.dump({
            "enabled": True,
            "screen_rules": ["drop a proposal that introduces a new liability motif"],
        }, handle, indent=2)

    models_dir = os.path.join(inputs, "models")
    if models_state == "absent":
        return models_state
    os.makedirs(models_dir, exist_ok=True)
    if models_state == "empty":
        return models_state
    if models_state == "none-shortlisted":
        # Present, and for a clone no shortlist can contain, so staged > 0 and embedded 0.
        _write_pdb(os.path.join(models_dir, "clone_absent_from_the_panel.pdb"), "X")
        return models_state
    for clone in shortlist:
        _write_pdb(os.path.join(models_dir, f"{clone}.pdb"), clone[-1])
    return models_state


def _write_pdb(path, tag):
    """Three atoms. Node 07 embeds a model as opaque text and parses none of it."""
    with open(path, "w") as handle:
        handle.write(
            "REMARK  synthetic fixture model, not a prediction; see tests/make_metrics.py\n"
            "ATOM      1  N   GLN H   1      10.000  10.000  10.000  1.00 50.00           N\n"
            "ATOM      2  CA  GLN H   1      11.458  10.000  10.000  1.00 50.00           C\n"
            "ATOM      3  C   GLN H   1      12.000  11.420  10.000  1.00 50.00           C\n"
            "TER\nEND\n"
        )


# --------------------------------------------------------------------------- cases

def case_rank_order(outdir, flags_mode, models_state, top_n):
    expected = build_panel(outdir, flags_mode, top_n)
    expected["models_state_requested"] = build_report_inputs(
        outdir, models_state, expected["shortlist"])
    expected["expected_structures_state"] = {
        "staged": "ok",
        "absent": "not-staged",
        "empty": "staged-empty",
        "none-shortlisted": "none-shortlisted",
    }[models_state]
    return expected


def case_only_annotations(outdir, models_state, top_n):
    """Every optional input missing. Node 06 must warn and still write a full table."""
    inputs = os.path.join(outdir, "inputs")
    os.makedirs(inputs, exist_ok=True)
    clones = ["clone_a", "clone_b", "clone_c"]
    _write_csv(os.path.join(inputs, "annotations.csv"), "annotations.csv", [
        _row("annotations.csv", {"clone_id": clone, "receptor_type": "Fv",
                                 "total_cdr_length": 58, "cdrh3": "ARDYW",
                                 "cdrh3_length": 5, "status": "ok", "reason": ""})
        for clone in clones
    ])
    return {
        "case": "only_annotations",
        "top_n": top_n,
        "how_the_expectation_was_made": (
            "Hand-written. With no metric file present every clone is equal at every tier "
            "of the policy, so the order is the clone_id tiebreak and nothing else. "
            "clean_clones is empty for the same reason: with no flags.csv and no "
            "developability.csv, nothing measured these clones, and an unmeasured clone "
            "is neither flagged nor clean. This expectation used to be all three clones, "
            "which is what the defect looked like from the outside -- node 06 summed five "
            "absent colour columns to 0 and reported a clean bill of health for a panel "
            "nothing had scored."
        ),
        "rank_order": clones,
        "ranks": {clone: index + 1 for index, clone in enumerate(clones)},
        "shortlist": clones[:top_n],
        "n_clones": 3, "n_scorable": 3, "n_failed": 0, "n_partial": 0,
        "clean_clones": [],
        "peptide_content_is_null": True,
        "n_red_total": 0, "n_amber_total": 0,
        "n_liabilities": {clone: 0 for clone in clones},
        "n_proposals": {clone: 0 for clone in clones},
        "n_proposals_total": 0,
        "must_warn_about": ["developability.csv", "flags.csv", "humanness.csv",
                            "proposals.csv", "model_summary.csv", "liabilities.csv"],
    }


def case_empty_annotations(outdir, models_state, top_n):
    """A header and no rows. Node 06 must stop and say so, not write an empty panel."""
    inputs = os.path.join(outdir, "inputs")
    os.makedirs(inputs, exist_ok=True)
    _write_csv(os.path.join(inputs, "annotations.csv"), "annotations.csv", [])
    return {
        "case": "empty_annotations",
        "top_n": top_n,
        "expect_error": "annotations.csv contains no rows",
        "how_the_expectation_was_made": (
            "Hand-written. The file is well formed and empty, which is the case a node "
            "that only checked os.path.exists would walk straight past."
        ),
    }


CASES = {
    "rank_order_explicit": lambda d, m, n: case_rank_order(d, "explicit", m, n),
    "rank_order_derived": lambda d, m, n: case_rank_order(d, "derived", m, n),
    "rank_order_disagree": lambda d, m, n: case_rank_order(d, "disagree", m, n),
    "only_annotations": case_only_annotations,
    "empty_annotations": case_empty_annotations,
}


def main(argv):
    if "--list" in argv:
        for name in CASES:
            print(name)
        return 0
    positional = [a for a in argv[1:] if not a.startswith("--")]
    if not positional:
        print(__doc__.strip().splitlines()[-3], file=sys.stderr)
        print("make_metrics: an output directory is required", file=sys.stderr)
        return 2
    outdir = positional[0]

    case = "rank_order_explicit"
    models_state = "staged"
    top_n = 10
    for index, argument in enumerate(argv):
        if argument == "--case" and index + 1 < len(argv):
            case = argv[index + 1]
        if argument == "--models" and index + 1 < len(argv):
            models_state = argv[index + 1]
        if argument == "--top-n" and index + 1 < len(argv):
            top_n = int(argv[index + 1])
    if case not in CASES:
        print(f"make_metrics: unknown case {case!r}; known: {', '.join(CASES)}",
              file=sys.stderr)
        return 2
    if models_state not in MODEL_STATES:
        print(f"make_metrics: unknown models state {models_state!r}; "
              f"known: {', '.join(MODEL_STATES)}", file=sys.stderr)
        return 2

    os.makedirs(outdir, exist_ok=True)
    expected = CASES[case](outdir, models_state, top_n)
    with open(os.path.join(outdir, "expected.json"), "w") as handle:
        json.dump(expected, handle, indent=2)
    print(f"{case}: wrote {outdir}/inputs and expected.json "
          f"(top_n={top_n}, models={models_state})")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
