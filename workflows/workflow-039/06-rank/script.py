#!/usr/bin/env python3
"""Node 06 — Rank Panel.

Join every per-clone measurement into one table and sort it, so the output of this workflow is
a decision — which clones to express — rather than five CSVs the user has to reconcile.

Ranking policy, in order:

  1. **Red flags, ascending.** A clone with a value never observed among clinical-stage
     therapeutics sorts below one without.
  2. **Exposed high-severity liabilities, ascending.** An exposed N-glycosylation sequon or free
     cysteine counts; a buried one does not (node 03 supplies the exposure).
  3. **Amber flags, ascending.**
  4. **Peptide content, descending.** More human first.
  5. **Clone id**, so the order is deterministic.

Two columns in this join have a second name upstream, and this node prefers one of each:
`n_liabilities`, which node 01 decided and this node recounts from the rows of
liabilities.csv, and the red/amber totals, where flags.csv carries both five colour columns
and an explicit `n_red`/`n_amber` pair and the pair wins. Both choices are deliberate --
the hit rows and the explicit counts are the more precise of each pair -- and both are now
reported in a WARNING line when the two sources disagree, because the figure a reader sees
should never be the one they had no way of knowing was chosen. The flag case matters most:
the colours are what a reader looks at, so a clone whose `flag_psh_cdr_vicinity` reads
`red` can sit at the top of the shortlist if `n_red` says zero.

Which inputs arrived is recorded, not inferred: `classify_input` puts each one in `absent`,
`empty` or `present`, `panel_summary.json` carries the three-state map, and an absent
`developability.csv` or `flags.csv` -- the pair that decides every threshold -- is called out
by name, because surviving a missing input is this node's job while surviving it silently is
how a staging failure reads as a clean panel.

A blank is not a zero. Where nothing measured a clone -- no flags.csv row, or a row left
blank because the clone was never scored -- the flag counts stay empty rather than summing
five absent colour columns to 0, `clean_clones` lists only clones whose three risk counts
are present and zero, and a WARNING names the clones nothing judged. The node used to hold
two defaults for the same blank: 99 in the sort key, so an unmeasured clone sank, and 0 in
`clean_clones`, so the same clone was also reported as carrying no risk at all.

Nothing is filtered. Every clone that entered the panel leaves it, including the ones that
failed annotation or modelling, with a status column saying so. The ranking is a sort over
columns that are all present in the output, so a user who disagrees with this weighting can
re-sort the CSV on their own terms — which is why there is no single opaque composite score.

`top_n` marks a shortlist; it does not truncate the table.
"""
import csv
import json
import os
import sys

FLAG_COLUMNS = [
    "flag_total_cdr_length",
    "flag_psh_cdr_vicinity",
    "flag_ppc_cdr_vicinity",
    "flag_pnc_cdr_vicinity",
    "flag_sfvcsp",
]


def fail(message):
    print(f"ERROR: {message}", flush=True)
    sys.exit(1)


def warn(message):
    print(f"WARNING: {message}", flush=True)


def classify_input(path):
    """Which of three states an optional input is in, recorded rather than inferred.

    Nodes 03 and 07 each carry a `classify_models` for exactly this and node 06 carried
    nothing: an absent developability.csv and a developability.csv that scored no clone
    produced the same table, and that table asserted zero flags for every clone. Surviving
    a missing input is this node's documented job -- every clone that entered the panel
    leaves it -- but surviving it silently is how a staging failure reads as a clean panel.
    The state is returned and written into panel_summary.json so the report can say which
    of the three happened (CLAUDE.md: record which path was taken).
    """
    if not os.path.exists(path):
        return "absent"
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    return "present" if rows else "empty"


def read_csv(path, label, required=True, states=None):
    state = classify_input(path)
    if states is not None:
        states[label] = state
    if state == "absent":
        if required:
            fail(f"{label} not found: {path}. The upstream node must run first.")
        warn(
            f"{label} not found ({path}); continuing without it. Every column it would have "
            "supplied stays blank rather than zero."
        )
        return []
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def read_json(path, label, required=False):
    if not os.path.exists(path):
        if required:
            fail(f"{label} not found: {path}.")
        return {}
    try:
        with open(path) as handle:
            return json.load(handle)
    except Exception as exc:
        warn(f"Could not read {label} ('{path}'): {exc}")
        return {}


def index_by_clone(rows):
    return {row["clone_id"]: row for row in rows if row.get("clone_id")}


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def to_int(value, default=0):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def measured_zero(value):
    """True only when a measurement is present and zero. A blank is not a zero.

    This node held two different defaults for the same missing number: `main_sort_key`
    reads a missing exposed-liability count as 99, so an unmeasured clone sinks, while
    `clean_clones` read the same blank as 0 and so reported that clone as carrying no
    risk at all. One of the two had to be wrong, and it was the second: a clone nothing
    scored is not a clean clone, and panel_summary.json is what the report's headline
    numbers are drawn from (CLAUDE.md: an assumed answer must never look like a resolved
    one).
    """
    return to_int(value, None) == 0


def clone_status(statuses):
    """'failed', 'partial' or 'ok' from each upstream stage's own status.

    At module level so the unit tests exercise this and not a restatement of it. A stage that
    half-ran is not a stage that ran: node 04 reports `partial` for a clone whose means cover
    fewer chains than the clone has, and reading only `failed` here turned that into an `ok`
    row carrying a number that covered half the clone.
    """
    degraded = [stage for stage, state in statuses.items() if state in ("failed", "partial")]
    if statuses.get("annotate") == "failed":
        return "failed", degraded
    return ("partial" if degraded else "ok"), degraded


def main_sort_key(row):
    """The ranking policy, at module level so the unit tests can exercise it directly.

    Failed clones sort last but are never dropped. Within the scorable ones the order is red
    flags, then exposed high-severity liabilities, then amber flags, then human peptide content
    descending, then clone id for determinism.
    """
    scorable = row.get("status") != "failed"
    return (
        0 if scorable else 1,
        to_int(row.get("n_red_flags"), 99),
        to_int(row.get("n_exposed_high_liabilities"), 99),
        to_int(row.get("n_amber_flags"), 99),
        -(to_float(row.get("mean_peptide_content")) or 0.0),
        row.get("clone_id", ""),
    )


OUTPUT_FIELDS = [
    "rank",
    "shortlist",
    "clone_id",
    "receptor_type",
    "status",
    "n_red_flags",
    "n_amber_flags",
    "n_exposed_high_liabilities",
    "n_exposed_liabilities",
    "n_liabilities",
    "mean_peptide_content",
    "mean_v_identity",
    "total_cdr_length",
    "cdrh3",
    "cdrh3_length",
    "psh_cdr_vicinity",
    "ppc_cdr_vicinity",
    "pnc_cdr_vicinity",
    "sfvcsp",
    "isoelectric_point",
    "flag_total_cdr_length",
    "flag_psh_cdr_vicinity",
    "flag_ppc_cdr_vicinity",
    "flag_pnc_cdr_vicinity",
    "flag_sfvcsp",
    "thresholds_calibrated",
    "n_proposals",
    "model_file",
    "refinement",
    "mean_error_angstrom",
    "cdrh3_mean_error_angstrom",
    "vh_v_gene",
    "vl_v_gene",
    "germline_species",
    "reason",
]


def main():
    os.makedirs("./outputs", exist_ok=True)
    top_n = int(os.environ.get("PARAM_TOP_N", "10"))
    if top_n < 1:
        fail(f"top_n must be at least 1, got {top_n}")

    states = {}
    annotations = index_by_clone(
        read_csv("./inputs/annotations.csv", "annotations.csv", states=states)
    )
    developability = index_by_clone(
        read_csv("./inputs/developability.csv", "developability.csv", required=False,
                 states=states)
    )
    flags = index_by_clone(
        read_csv("./inputs/flags.csv", "flags.csv", required=False, states=states)
    )
    humanness = index_by_clone(
        read_csv("./inputs/humanness.csv", "humanness.csv", required=False, states=states)
    )
    models = index_by_clone(
        read_csv("./inputs/model_summary.csv", "model_summary.csv", required=False,
                 states=states)
    )
    liabilities = read_csv("./inputs/liabilities.csv", "liabilities.csv", required=False,
                           states=states)
    proposals = read_csv("./inputs/proposals.csv", "proposals.csv", required=False,
                         states=states)

    # Said once, in one place, rather than left to be inferred from a table of blanks.
    print(
        "Inputs: "
        + ", ".join(f"{name} {state}" for name, state in sorted(states.items())),
        flush=True,
    )
    scoring_absent = [
        name
        for name in ("developability.csv", "flags.csv")
        if states.get(name) == "absent"
    ]
    if scoring_absent:
        warn(
            f"{' and '.join(scoring_absent)} never reached this node, so no clone in this "
            "panel has been judged against any threshold. The flag columns and the "
            "clean-clone list are empty for that reason and not because the panel is clean. "
            "Node 02 declares 'models' and node 03 declares these two as outputs; if node 03 "
            "ran, this is a staging failure rather than an absence of metrics."
        )

    if not annotations:
        fail("annotations.csv contains no rows; node 01 must run first.")

    liability_counts = {}
    for hit in liabilities:
        clone_id = hit.get("clone_id")
        if clone_id:
            liability_counts[clone_id] = liability_counts.get(clone_id, 0) + 1

    proposal_counts = {}
    for row in proposals:
        if row.get("verdict") == "kept" and row.get("clone_id"):
            proposal_counts[row["clone_id"]] = proposal_counts.get(row["clone_id"], 0) + 1

    # Two quantities in this join have a second name, and in both cases node 06 silently
    # prefers one. Preferring it is defensible; preferring it in silence is not, because an
    # assumed answer then looks like a resolved one. Both disagreements are collected and
    # reported, per CLAUDE.md's rule on re-derived upstream facts.
    liability_disagreements = []
    flag_disagreements = []

    rows = []
    for clone_id, annotation in annotations.items():
        metrics = developability.get(clone_id, {})
        flag_row = flags.get(clone_id, {})
        human = humanness.get(clone_id, {})
        model = models.get(clone_id, {})

        statuses = {
            "annotate": annotation.get("status", ""),
            "model": model.get("status", ""),
            "developability": metrics.get("status", ""),
            "humanness": human.get("status", ""),
        }
        status, failed_stages = clone_status(statuses)
        reasons = [
            f"{stage}: {source.get('reason')}"
            for stage, source in (
                ("annotate", annotation),
                ("model", model),
                ("developability", metrics),
                ("humanness", human),
            )
            if source.get("status") in ("failed", "partial") and source.get("reason")
        ]

        flag_values = [flag_row.get(column, "") for column in FLAG_COLUMNS]
        colour_red = sum(1 for value in flag_values if value == "red")
        colour_amber = sum(1 for value in flag_values if value == "amber")
        # flags.csv describes a clone twice: five colour columns, and an n_red/n_amber
        # pair. The pair wins when it is present, and the pair is the one a reader is less
        # likely to open the file for -- so a clone whose flag column reads red can sit at
        # the top of the shortlist. If the two disagree, say so.
        explicit_red = flag_row.get("n_red") not in (None, "")
        explicit_amber = flag_row.get("n_amber") not in (None, "")
        # Five absent colour columns are not five green ones. With no flags.csv row at all,
        # or a row whose colours are blank because the clone was never scored, summing the
        # colours gives 0 -- which then reads in the output as "measured, and carries no
        # flag". The count stays blank unless something actually measured it.
        has_colours = any(value for value in flag_values)
        n_red = (
            to_int(flag_row.get("n_red"), 0)
            if explicit_red
            else (colour_red if has_colours else None)
        )
        n_amber = (
            to_int(flag_row.get("n_amber"), 0)
            if explicit_amber
            else (colour_amber if has_colours else None)
        )
        if explicit_red and n_red != colour_red:
            flag_disagreements.append(
                f"{clone_id}: flags.csv gives n_red={n_red} and its colour columns read "
                f"{colour_red} red ({', '.join(f'{c}={flag_row.get(c, chr(63))}' for c in FLAG_COLUMNS)})"
            )
        if explicit_amber and n_amber != colour_amber:
            flag_disagreements.append(
                f"{clone_id}: flags.csv gives n_amber={n_amber} and its colour columns "
                f"read {colour_amber} amber"
            )

        # n_liabilities has the same problem. Node 01 decided it and wrote it into
        # annotations.csv; the line below fills the same column name by recounting the hit
        # rows. The recount is what reaches the user, so the disagreement has to be said
        # out loud rather than resolved quietly (CLAUDE.md: don't re-derive upstream facts).
        claimed_liabilities = annotation.get("n_liabilities")
        counted_liabilities = liability_counts.get(clone_id, 0)
        if claimed_liabilities not in (None, "") and \
                to_int(claimed_liabilities, -1) != counted_liabilities:
            liability_disagreements.append(
                f"{clone_id}: node 01 reported n_liabilities={claimed_liabilities} and "
                f"liabilities.csv holds {counted_liabilities} hit row(s) for it"
            )

        rows.append(
            {
                "clone_id": clone_id,
                "receptor_type": annotation.get("receptor_type") or metrics.get("receptor_type", ""),
                "status": status,
                "n_red_flags": "" if n_red is None or status == "failed" else n_red,
                "n_amber_flags": "" if n_amber is None or status == "failed" else n_amber,
                "n_exposed_high_liabilities": metrics.get("n_exposed_high_liabilities", ""),
                "n_exposed_liabilities": metrics.get("n_exposed_liabilities", ""),
                "n_liabilities": liability_counts.get(clone_id, 0),
                "mean_peptide_content": human.get("mean_peptide_content", ""),
                "mean_v_identity": human.get("mean_v_identity", ""),
                "total_cdr_length": annotation.get("total_cdr_length", ""),
                "cdrh3": annotation.get("cdrh3", ""),
                "cdrh3_length": annotation.get("cdrh3_length", ""),
                "psh_cdr_vicinity": metrics.get("psh_cdr_vicinity", ""),
                "ppc_cdr_vicinity": metrics.get("ppc_cdr_vicinity", ""),
                "pnc_cdr_vicinity": metrics.get("pnc_cdr_vicinity", ""),
                "sfvcsp": metrics.get("sfvcsp", ""),
                "isoelectric_point": metrics.get("isoelectric_point", ""),
                "flag_total_cdr_length": flag_row.get("flag_total_cdr_length", ""),
                "flag_psh_cdr_vicinity": flag_row.get("flag_psh_cdr_vicinity", ""),
                "flag_ppc_cdr_vicinity": flag_row.get("flag_ppc_cdr_vicinity", ""),
                "flag_pnc_cdr_vicinity": flag_row.get("flag_pnc_cdr_vicinity", ""),
                "flag_sfvcsp": flag_row.get("flag_sfvcsp", ""),
                "thresholds_calibrated": metrics.get("thresholds_calibrated", ""),
                "n_proposals": proposal_counts.get(clone_id, 0),
                "model_file": model.get("model_file", ""),
                "refinement": model.get("refinement", ""),
                "mean_error_angstrom": model.get("mean_error_angstrom", ""),
                "cdrh3_mean_error_angstrom": model.get("cdrh3_mean_error_angstrom", ""),
                "vh_v_gene": annotation.get("vh_v_gene", ""),
                "vl_v_gene": annotation.get("vl_v_gene", ""),
                "germline_species": human.get("germline_species", ""),
                "reason": "; ".join(reasons),
                # Carried-through extra columns from the input panel.
                **{
                    key: value
                    for key, value in annotation.items()
                    if key not in set(OUTPUT_FIELDS) and key not in {"status", "reason"}
                },
            }
        )

    if liability_disagreements:
        warn(
            f"n_liabilities disagrees with the hit rows for "
            f"{len(liability_disagreements)} clone(s). The count in ranked_panel.csv is "
            f"this node's recount of liabilities.csv, not node 01's figure: "
            + "; ".join(liability_disagreements[:8])
            + (" ..." if len(liability_disagreements) > 8 else "")
        )
    if flag_disagreements:
        warn(
            f"flags.csv contradicts itself for {len(flag_disagreements)} clone(s). The "
            f"explicit n_red/n_amber columns are what this node ranks on, so a clone whose "
            f"colour column reads red can rank above one whose does not: "
            + "; ".join(flag_disagreements[:8])
            + (" ..." if len(flag_disagreements) > 8 else "")
        )

    rows.sort(key=main_sort_key)
    for position, row in enumerate(rows, start=1):
        if row["status"] == "failed":
            row["rank"] = ""
            row["shortlist"] = ""
        else:
            row["rank"] = position
            row["shortlist"] = "yes" if position <= top_n else ""

    extra_fields = [
        key for row in rows for key in row if key not in set(OUTPUT_FIELDS)
    ]
    ordered_extras = sorted(set(extra_fields))
    fields = OUTPUT_FIELDS + ordered_extras

    with open("./outputs/ranked_panel.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    scorable = [row for row in rows if row["status"] != "failed"]
    shortlist = [row for row in rows if row["shortlist"] == "yes"]
    contents = [
        value
        for value in (to_float(row["mean_peptide_content"]) for row in scorable)
        if value is not None
    ]

    summary = {
        "top_n": top_n,
        "inputs_state": states,
        "n_clones": len(rows),
        "n_scorable": len(scorable),
        "n_failed": sum(1 for row in rows if row["status"] == "failed"),
        "n_partial": sum(1 for row in rows if row["status"] == "partial"),
        "n_shortlisted": len(shortlist),
        "shortlist": [row["clone_id"] for row in shortlist],
        # Measured zeros only. A clone whose structure failed has no flag counts and no
        # exposed-liability count, and reporting it here as carrying no flag and no
        # liability is a claim nothing measured.
        "clean_clones": [
            row["clone_id"]
            for row in scorable
            if measured_zero(row["n_red_flags"])
            and measured_zero(row["n_amber_flags"])
            and measured_zero(row["n_exposed_high_liabilities"])
        ],
        "flag_totals": {
            column: {
                state: sum(1 for row in scorable if row.get(column) == state)
                for state in ("green", "amber", "red")
            }
            for column in FLAG_COLUMNS
        },
        "n_red_total": sum(to_int(row["n_red_flags"], 0) for row in scorable),
        "n_amber_total": sum(to_int(row["n_amber_flags"], 0) for row in scorable),
        "peptide_content": (
            {
                "mean": round(sum(contents) / len(contents), 4),
                "min": round(min(contents), 4),
                "max": round(max(contents), 4),
            }
            if contents
            else None
        ),
        "n_proposals_total": sum(to_int(row["n_proposals"], 0) for row in rows),
        "ranking_policy": [
            "fewest red flags",
            "fewest exposed high-severity liabilities",
            "fewest amber flags",
            "highest human peptide content",
            "clone id, for determinism",
        ],
        "caveat": (
            "Nothing is filtered: every clone that entered the panel is in this table. The rank "
            "is a sort over columns that are all present here, so it can be recomputed or "
            "disagreed with. Flags are TAP-style risk indicators carrying a documented "
            "calibration offset, not predictions of clinical success."
        ),
    }
    with open("./outputs/panel_summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)

    print(
        f"Ranked {len(scorable)} scorable clone(s) of {len(rows)}; "
        f"{summary['n_failed']} failed, {summary['n_partial']} partial",
        flush=True,
    )
    print(f"Shortlist (top {top_n}): {', '.join(summary['shortlist']) or 'none'}", flush=True)
    unmeasured = [row["clone_id"] for row in scorable if row["n_red_flags"] == ""]
    if unmeasured:
        warn(
            f"{len(unmeasured)} scorable clone(s) carry no flag measurement at all, so "
            "they are neither flagged nor clean: "
            + ", ".join(unmeasured[:8])
            + (" ..." if len(unmeasured) > 8 else "")
            + ". A blank flag column means nothing scored the clone; check that node 03 "
            "ran and that developability.csv and flags.csv reached this node."
        )
    if summary["clean_clones"]:
        print(
            f"{len(summary['clean_clones'])} clone(s) carry no flag and no exposed "
            "high-severity liability",
            flush=True,
        )
    else:
        print(
            "No clone is completely clean. That is common and is not a reason to stop: read "
            "which flag each clone carries rather than treating the panel as failed.",
            flush=True,
        )


if __name__ == "__main__":
    main()
