#!/usr/bin/env python3
"""Node 07 — Rank and Export.

Order the clonotypes on the evidence that exists, and write the shortlist in the panel format
workflow-039 reads, so the hand-off is data rather than retyping.

**Ranking policy**, in order. It is a sort over columns that are all present in the output, so a
user who disagrees with the weighting can re-sort the table on their own terms — which is why
there is no single opaque composite score:

  1. **Above the count floor, first.** A clonotype node 06 refused to rank keeps its row and
     sorts to the bottom, with the reason in `not_ranked_reason`.
  2. **Significant against the control arm, first** — only where a control arm exists. This is
     the sole criterion in the list that speaks to target specificity, so it outranks the rest.
  3. **Reproducible across replicates, first.** A clonotype that enriched in a majority of the
     final-round replicates sorts above one that did not. Without UMIs a PCR-duplicate burst in
     a single replicate is indistinguishable from enrichment on pooled counts, and this is the
     only defence the pipeline has against it.
  4. **Control-contrast q ascending**, where tested.
  5. **Enrichment descending.**
  6. **Replicate concordance descending**, treating an untested single replicate as neutral
     rather than as agreement.
  7. **Final-round count descending.**
  8. **Clonotype id**, so the order is deterministic across runs.

**Panel schema.** Read from `workflow-039/input_files/README.md`: the panel is
`clone_id,vh,vl`, a nanobody fills `vh` and leaves `vl` empty, and unknown extra columns are
carried through to 039's ranked output untouched. The evidence columns therefore ride along and
reach 039's report without either workflow knowing the other's internals. `specificity_evidence`
is on every row, so a panel built with no control arm cannot be mistaken downstream for one that
had one.

**Single-chain rows, always, in v1.** A VHH clonotype is one chain and needs no partner. For an
scFv or Fab library the chains are clonotyped per locus, and this node exports them as
single-chain rows: heavy-chain clonotypes with `vh` filled, light-chain clonotypes with `vl`
filled, and never a row that pairs one with the other. Node 02 measures whether merged reads
spanned the VH-linker-VL construct and records it, but **v1 does not use that to recover a
partner chain** — doing so needs a second, locus-restricted annotation pass over the remainder
of each read, which is deferred. Where node 02 found the linker spanned, the report says the
pairing is recoverable and that this workflow did not recover it. The pipeline does not invent
a partner, and it does not claim to have found one.

**In `cdr3` mode no panel rows are exported at all.** The panel is a list of clones to express,
and nothing in that mode is expressible: a CDR3 segment has no framework, no variable domain and
no V gene behind it. `panel.csv` is written with its header and no rows, and
`panel_withheld_reason` says why, in the summary and in the report. The ranked table is
unaffected and carries every CDR3 with its enrichment, its q value and its `cdr3_anchor` — which
is the deliverable in that mode: a shortlist of CDR3s to go and find in the library, rather than
a shortlist of constructs to order.
"""
import csv
import json
import os
import sys

csv.field_size_limit(10_000_000)

PANEL_FIELDS = [
    "clone_id",
    "vh",
    "vl",
    "chain",
    "cdr3_aa",
    "v_gene",
    "j_gene",
    "baseline_freq",
    "final_freq",
    "enrichment",
    "enrichment_basis",
    "control_contrast_q",
    "control_significant",
    "replicate_concordance",
    "reproducible",
    "final_count",
    "specificity_evidence",
]

HEAVY_LOCI = {"IGH"}
LIGHT_LOCI = {"IGK", "IGL"}


def fail(message):
    print(f"ERROR: {message}", flush=True)
    sys.exit(1)


def warn(message):
    print(f"WARNING: {message}", flush=True)


def read_json(path, label, required=True):
    if not os.path.exists(path):
        if required:
            fail(f"{label} not found at {path}. The upstream node must run first.")
        return {}
    with open(path) as handle:
        return json.load(handle)


def read_tsv(path, label):
    if not os.path.exists(path):
        fail(f"{label} not found at {path}. The upstream node must run first.")
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def to_float(value, default=0.0):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def to_int(value, default=0):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def is_true(value):
    return str(value).strip().lower() in ("true", "1", "yes")


def is_reproducible(row):
    """Did this clonotype enrich in a majority of the final-round replicates?

    A majority, strictly: with two replicates that means both, and a concordance of exactly 0.5
    is one replicate out of two, which is the signature of a PCR-duplicate burst rather than of
    a clone that was really selected. Returns True where there is only one replicate, because an
    untested quantity is not evidence against a clone — but `replicate_concordance` is empty on
    those rows, so the distinction stays visible.

    This exists because pooled counts cannot tell a duplicate burst from real enrichment, and
    without UMIs the pipeline has no other defence. The fixture campaign plants exactly that
    case; see tests/README.md.
    """
    raw = str(row.get("replicate_concordance", "")).strip()
    if raw == "":
        return True
    return to_float(raw, 0.0) > 0.5


def rank_key(row, has_control):
    """The ranking policy, at module level so the tests can exercise it directly."""
    ranked = is_true(row.get("ranked"))
    significant = is_true(row.get("control_significant"))
    qvalue = to_float(row.get("control_contrast_q"), 1.0) if has_control else 1.0
    concordance = row.get("replicate_concordance")
    # An untested single replicate is neutral, not agreement.
    concordance_value = to_float(concordance, 0.5) if str(concordance).strip() != "" else 0.5
    return (
        0 if ranked else 1,
        0 if (has_control and significant) else 1,
        0 if is_reproducible(row) else 1,
        qvalue,
        -to_float(row.get("enrichment"), 0.0),
        -concordance_value,
        -to_int(row.get("final_target_count")),
        row.get("clonotype_id", ""),
    )


def chain_for_locus(locus):
    """heavy, light, or unknown — never a guess.

    This used to return "light" for anything that was not IGH, which made an empty locus into a
    light-chain claim. cdr3 mode leaves `locus` empty whenever the campaign declared more than
    one, because a CDR3 cut out by its FR4 motif does not say which locus it came from, and an
    unrecognised locus in vdj mode is a reason to say so rather than to pick the other branch.
    """
    value = (locus or "").upper()
    if value in HEAVY_LOCI:
        return "heavy"
    if value in LIGHT_LOCI:
        return "light"
    return "unknown"


def panel_row(row, clonotype, top_rank):
    """One 039-format panel row. Heavy chains fill vh, light chains fill vl; never both."""
    chain = chain_for_locus(clonotype.get("locus"))
    sequence = clonotype.get("representative_vdj_aa", "")
    return {
        "clone_id": row["clonotype_id"],
        "vh": sequence if chain == "heavy" else "",
        "vl": sequence if chain == "light" else "",
        "chain": chain,
        "cdr3_aa": row.get("cdr3_aa", ""),
        "v_gene": row.get("v_gene", ""),
        "j_gene": row.get("j_gene", ""),
        # Named for what it holds, not for round 0: node 06 falls back to the first selected
        # round where a campaign has no naive library, and `enrichment_basis` says which.
        "baseline_freq": row.get("baseline_freq", ""),
        "final_freq": row.get("final_freq", ""),
        "enrichment": row.get("enrichment", ""),
        "enrichment_basis": row.get("enrichment_basis", ""),
        "control_contrast_q": row.get("control_contrast_q", ""),
        "control_significant": row.get("control_significant", ""),
        "replicate_concordance": row.get("replicate_concordance", ""),
        "reproducible": is_reproducible(row),
        "final_count": row.get("final_target_count", ""),
        "specificity_evidence": row.get("specificity_evidence", ""),
        "_rank": top_rank,
    }


def main():
    os.makedirs("./outputs", exist_ok=True)

    campaign = read_json("./inputs/campaign.json", "campaign.json")
    qc = read_json("./inputs/qc.json", "qc.json", required=False)
    top_n = int(os.environ.get("PARAM_TOP_N", "50"))
    if top_n < 1:
        fail(f"top_n must be at least 1, got {top_n}")

    enrichment_rows = read_tsv("./inputs/enrichment.tsv", "enrichment.tsv")
    clonotype_rows = read_tsv("./inputs/clonotypes.tsv", "clonotypes.tsv")
    if not enrichment_rows:
        fail("enrichment.tsv is empty. Node 06 produced nothing.")

    clonotypes = {c["clonotype_id"]: c for c in clonotype_rows}
    missing = [r["clonotype_id"] for r in enrichment_rows if r["clonotype_id"] not in clonotypes]
    if missing:
        fail(
            f"{len(missing)} clonotypes in enrichment.tsv are absent from clonotypes.tsv "
            f"(first: {missing[0]}). Nodes 05 and 06 disagree."
        )

    has_control = bool(campaign.get("has_control_arm"))
    specificity_evidence = campaign.get("specificity_evidence", "none")
    library_format = campaign.get("library_format", "vhh")
    annotation_mode = campaign.get("annotation_mode", "vdj")

    ordered = sorted(enrichment_rows, key=lambda r: rank_key(r, has_control))

    full_fields = ["rank", "shortlist"] + list(ordered[0].keys()) + [
        "locus", "chain", "cdr3_anchor", "reproducible", "representative_vdj_aa",
        "n_sequences", "total_count",
    ]
    with open("./outputs/ranked_clonotypes.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=full_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for position, row in enumerate(ordered, start=1):
            clonotype = clonotypes[row["clonotype_id"]]
            merged = dict(row)
            merged.update(
                {
                    "rank": position,
                    "shortlist": position <= top_n and is_true(row.get("ranked")),
                    "locus": clonotype.get("locus", ""),
                    "chain": chain_for_locus(clonotype.get("locus")),
                    "cdr3_anchor": clonotype.get("cdr3_anchor", ""),
                    "reproducible": is_reproducible(row),
                    "representative_vdj_aa": clonotype.get("representative_vdj_aa", ""),
                    "n_sequences": clonotype.get("n_sequences", ""),
                    "total_count": clonotype.get("total_count", ""),
                }
            )
            writer.writerow(merged)

    shortlist = [r for r in ordered if is_true(r.get("ranked"))][:top_n]
    if not shortlist:
        warn(
            "no clonotype passed the count floor, so the exported panel is empty. The ranked "
            "table still lists every clonotype with its reason."
        )

    panel_rows = []
    panel_withheld_reason = ""
    if annotation_mode == "cdr3":
        # The panel's whole purpose is a shortlist of clones to express, and a CDR3 segment is
        # not something anyone can express: there is no variable domain, no framework and no
        # V gene behind it. Emitting rows with empty vh and vl would put this workflow's name on
        # a panel that workflow-039 cannot build from, so the file is written with its header
        # and no rows, and the reason is stated here, in panel_summary.json and in the report.
        panel_withheld_reason = (
            "annotation_mode=cdr3: a CDR3 segment is not an expressible construct, so no panel "
            "rows are exported. The ranked table lists every CDR3 with its enrichment."
        )
        warn(panel_withheld_reason)
    else:
        for position, row in enumerate(shortlist, start=1):
            panel_rows.append(panel_row(row, clonotypes[row["clonotype_id"]], position))

    with open("./outputs/panel.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PANEL_FIELDS, extrasaction="ignore")
        writer.writeheader()
        for row in panel_rows:
            writer.writerow(row)

    empty_sequences = [r["clone_id"] for r in panel_rows if not (r["vh"] or r["vl"])]
    if empty_sequences:
        warn(
            f"{len(empty_sequences)} shortlisted clonotypes have no amino-acid sequence to "
            f"export (first: {empty_sequences[0]}). They are in the panel with empty vh and vl "
            "rather than being dropped."
        )

    pairing_recoverable = qc.get("pairing_recoverable", campaign.get("pairing_recoverable", "no"))
    pairing_note = "single-domain library: one chain is the clone"
    if annotation_mode == "cdr3":
        pairing_note = (
            "annotation_mode=cdr3: there is no chain to pair — a CDR3 segment is not a variable "
            "domain, whatever the declared library_format"
        )
    elif library_format in ("scfv", "fab"):
        pairing_note = (
            "chains are exported as single-chain rows; v1 does not recover a partner chain even "
            f"where node 02 found the linker spanned (pairing_recoverable={pairing_recoverable})"
        )

    summary = {
        "top_n": top_n,
        "annotation_mode": annotation_mode,
        "panel_withheld_reason": panel_withheld_reason,
        "n_clonotypes": len(ordered),
        "n_shortlisted": len(panel_rows),
        "n_below_count_floor": sum(1 for r in ordered if not is_true(r.get("ranked"))),
        "specificity_evidence": specificity_evidence,
        "has_control_arm": has_control,
        "library_format": library_format,
        "pairing_recoverable": pairing_recoverable,
        "pairing_note": pairing_note,
        "panel_schema": (
            "" if annotation_mode == "cdr3"
            else "workflow-039 (clone_id,vh,vl + carried-through evidence columns)"
        ),
        "chains_exported": sorted({r["chain"] for r in panel_rows}) if panel_rows else [],
    }
    with open("./outputs/panel_summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)

    print(
        f"ranked {len(ordered)} clonotypes; exported {len(panel_rows)} to panel.csv "
        f"(specificity_evidence={specificity_evidence})",
        flush=True,
    )
    if specificity_evidence != "control_arm":
        print(
            "NOTE: every exported row carries specificity_evidence="
            f"'{specificity_evidence}'. Downstream consumers, workflow-039 included, will see "
            "that this panel has no target-specificity contrast behind it.",
            flush=True,
        )


if __name__ == "__main__":
    main()
