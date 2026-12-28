#!/usr/bin/env python3
"""Node 05 — Clonotype.

Group annotated unique sequences into clonotypes and carry the per-sample counts up with them,
so that from here on the unit of analysis is a clone rather than a read.

The grouping rule is **read from `campaign.json`, never decided here**. Node 01 fixed it for the
whole campaign as one of:

  * `cdr3_aa_vj` — identical CDR3 amino acid sequence *and* the same V and J gene. The default,
    and the stricter of the two: two clones that happen to share a CDR3 but descend from
    different V genes are different clones.
  * `cdr3_aa` — identical CDR3 amino acid sequence alone. Node 01 narrows the definition to
    this one whenever `annotation_mode` is `cdr3`, since that mode assigns no V or J gene; this
    node fails rather than proceeds if the two ever disagree.

In `cdr3` mode each clonotype also carries `cdr3_anchor`, which says how its CDR3's 5' boundary
was established. Only `cys_trp` segments are IMGT CDR3s; `frame_start` ones are bounded by the
amplification primer and are comparable within this campaign but nowhere else. The field travels
to the ranked table and the report so that distinction is never lost in transit.

This node is also where node 03's deliberate over-splitting is undone. Dereplication worked on
exact nucleotide strings, so one clone can arrive as many records — sequencing errors, or reads
merged in opposite orientations. Grouping on the translated CDR3 re-joins them. The
representative sequence for a clonotype is its most abundant member, with the sequence id used
to break ties so the choice is deterministic across runs.

Diversity is computed per sample here rather than in the report, because it is a measurement and
the report is a rendering. A selection that is working shows diversity collapsing round over
round; one that is not shows a flat curve, and that is worth seeing before any enrichment number
is read.
"""
import csv
import json
import math
import os
import sys

csv.field_size_limit(10_000_000)


def fail(message):
    print(f"ERROR: {message}", flush=True)
    sys.exit(1)


def warn(message):
    print(f"WARNING: {message}", flush=True)


def read_json(path, label):
    if not os.path.exists(path):
        fail(f"{label} not found at {path}. The upstream node must run first.")
    with open(path) as handle:
        return json.load(handle)


def read_tsv(path, label):
    if not os.path.exists(path):
        fail(f"{label} not found at {path}. The upstream node must run first.")
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def clonotype_key(row, definition):
    """The grouping key. Pure, so the tests can pin both definitions directly."""
    cdr3 = (row.get("cdr3_aa") or "").strip().upper()
    if not cdr3:
        return None
    if definition == "cdr3_aa":
        return (cdr3,)
    return (cdr3, (row.get("v_gene") or "").strip(), (row.get("j_gene") or "").strip())


def shannon_entropy(counts):
    """Natural-log Shannon entropy of a count vector. Zero for an empty or single-clone sample."""
    total = sum(counts)
    if total <= 0:
        return 0.0
    entropy = 0.0
    for count in counts:
        if count > 0:
            p = count / total
            entropy -= p * math.log(p)
    return entropy


def evenness(counts):
    """Shannon evenness: entropy over its maximum. 1.0 is perfectly flat, 0.0 is one clone."""
    richness = sum(1 for c in counts if c > 0)
    if richness <= 1:
        return 0.0
    return shannon_entropy(counts) / math.log(richness)


def top_fraction(counts, n):
    total = sum(counts)
    if total <= 0:
        return 0.0
    return sum(sorted(counts, reverse=True)[:n]) / total


def build_clonotypes(annotations, counts_by_sequence, definition):
    """Group annotations into clonotypes and sum their per-sample counts.

    Returns (clonotypes, skipped) where each clonotype is a dict and `skipped` counts
    annotations that carried no CDR3 and so could not be grouped.
    """
    groups = {}
    skipped = 0

    for row in annotations:
        key = clonotype_key(row, definition)
        if key is None:
            skipped += 1
            continue
        sequence_id = row.get("sequence_id") or ""
        per_sample = counts_by_sequence.get(sequence_id, {})
        total = sum(per_sample.values())

        group = groups.get(key)
        if group is None:
            group = {
                "key": key,
                "cdr3_aa": key[0],
                "v_gene": row.get("v_gene") or "",
                "j_gene": row.get("j_gene") or "",
                "locus": row.get("locus") or "",
                "members": [],
                "counts": {},
                "total_count": 0,
            }
            groups[key] = group

        group["members"].append(
            {
                "sequence_id": sequence_id,
                "count": total,
                "sequence_vdj_aa": row.get("sequence_vdj_aa") or "",
                "sequence_vdj": row.get("sequence_vdj") or "",
                "productive": (row.get("productive") or "").strip().lower() in ("true", "1"),
                "cdr3_anchor": (row.get("cdr3_anchor") or "").strip(),
                "v_call": row.get("v_call") or "",
                "j_call": row.get("j_call") or "",
                "v_call_ties": row.get("v_call_ties") or "",
                "j_call_ties": row.get("j_call_ties") or "",
                "v_identity": row.get("v_identity") or "",
            }
        )
        group["total_count"] += total
        for sample_id, count in per_sample.items():
            group["counts"][sample_id] = group["counts"].get(sample_id, 0) + count

    clonotypes = []
    for index, key in enumerate(sorted(groups, key=lambda k: (-groups[k]["total_count"], k)), start=1):
        group = groups[key]
        # Most abundant member, sequence id breaking ties, so the representative is stable.
        representative = sorted(group["members"], key=lambda m: (-m["count"], m["sequence_id"]))[0]
        group["clonotype_id"] = f"clone{index:06d}"
        group["representative"] = representative
        group["n_sequences"] = len(group["members"])
        group["n_productive_sequences"] = sum(1 for m in group["members"] if m["productive"])
        group["cdr3_anchor"] = resolve_anchor(group["members"])
        clonotypes.append(group)

    return clonotypes, skipped


def resolve_anchor(members):
    """How this clonotype's CDR3 was bounded at its 5' end, across its members.

    Empty in vdj mode, where the boundary came from a germline V call and the column does not
    exist. In cdr3 mode it is 'cys_trp' or 'frame_start'; 'mixed' means members disagree, which
    can happen when the same CDR3 string is reached with and without a cysteine anchor, and
    matters because only a cys_trp segment is an IMGT CDR3. It is never collapsed to the
    majority: a reader deciding whether to trust the boundary needs to know they disagreed.
    """
    anchors = {m.get("cdr3_anchor", "") for m in members}
    anchors.discard("")
    if not anchors:
        return ""
    if len(anchors) == 1:
        return next(iter(anchors))
    return "mixed"


def per_sample_diversity(clonotypes, sample_ids):
    diversity = {}
    for sample_id in sample_ids:
        counts = [c["counts"].get(sample_id, 0) for c in clonotypes]
        counts = [c for c in counts if c > 0]
        diversity[sample_id] = {
            "reads": sum(counts),
            "n_clonotypes": len(counts),
            "shannon": shannon_entropy(counts),
            "evenness": evenness(counts),
            "top1_fraction": top_fraction(counts, 1),
            "top10_fraction": top_fraction(counts, 10),
        }
    return diversity


def main():
    os.makedirs("./outputs", exist_ok=True)

    campaign = read_json("./inputs/campaign.json", "campaign.json")
    definition = campaign.get("clonotype_definition", "cdr3_aa_vj")
    annotation_mode = campaign.get("annotation_mode", "vdj")
    sample_ids = [s["sample_id"] for s in campaign["samples"]]
    print(f"clonotype definition: {definition} (fixed by node 01)", flush=True)

    # Node 01 narrows the definition to cdr3_aa whenever the mode is cdr3, because no V or J
    # gene is assigned in that mode. If the two disagree here, campaign.json did not come from
    # node 01 as it stands, and grouping on a key whose V and J components are always empty
    # would silently behave as cdr3_aa while reporting that it had done something stricter.
    if annotation_mode == "cdr3" and definition != "cdr3_aa":
        fail(
            f"annotation_mode is 'cdr3' but clonotype_definition is {definition!r}. Node 01 "
            "narrows the definition to 'cdr3_aa' in that mode because no V or J gene exists to "
            "group on; campaign.json disagrees with the node that wrote it."
        )

    annotations = read_tsv("./inputs/annotations.tsv", "annotations.tsv")
    if not annotations:
        fail("annotations.tsv is empty. Node 04 produced nothing to group.")

    counts_rows = read_tsv("./inputs/counts.tsv", "counts.tsv")
    counts_by_sequence = {}
    for row in counts_rows:
        sequence_id = row["sequence_id"]
        counts_by_sequence.setdefault(sequence_id, {})[row["sample_id"]] = int(row["count"])

    orphans = [r for r in annotations if (r.get("sequence_id") or "") not in counts_by_sequence]
    if orphans:
        warn(
            f"{len(orphans)} annotated sequences have no counts in counts.tsv and contribute "
            "nothing. Nodes 03 and 04 disagree about the sequence set."
        )

    clonotypes, skipped = build_clonotypes(annotations, counts_by_sequence, definition)
    if not clonotypes:
        fail("no clonotypes could be formed. Every annotation lacked a CDR3.")
    if skipped:
        warn(f"{skipped} annotations had no CDR3 amino acid sequence and were not grouped.")

    diversity = per_sample_diversity(clonotypes, sample_ids)

    fields = [
        "clonotype_id", "cdr3_aa", "cdr3_length", "cdr3_anchor", "v_gene", "j_gene", "locus",
        "n_sequences", "n_productive_sequences", "total_count",
        "representative_sequence_id", "representative_vdj_aa", "representative_vdj_nt",
        "v_call", "j_call", "v_call_ties", "j_call_ties", "v_identity",
    ]
    with open("./outputs/clonotypes.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for clonotype in clonotypes:
            representative = clonotype["representative"]
            writer.writerow(
                {
                    "clonotype_id": clonotype["clonotype_id"],
                    "cdr3_aa": clonotype["cdr3_aa"],
                    "cdr3_length": len(clonotype["cdr3_aa"]),
                    "cdr3_anchor": clonotype["cdr3_anchor"],
                    "v_gene": clonotype["v_gene"],
                    "j_gene": clonotype["j_gene"],
                    "locus": clonotype["locus"],
                    "n_sequences": clonotype["n_sequences"],
                    "n_productive_sequences": clonotype["n_productive_sequences"],
                    "total_count": clonotype["total_count"],
                    "representative_sequence_id": representative["sequence_id"],
                    "representative_vdj_aa": representative["sequence_vdj_aa"],
                    "representative_vdj_nt": representative["sequence_vdj"],
                    "v_call": representative["v_call"],
                    "j_call": representative["j_call"],
                    "v_call_ties": representative["v_call_ties"],
                    "j_call_ties": representative["j_call_ties"],
                    "v_identity": representative["v_identity"],
                }
            )

    with open("./outputs/clonotype_counts.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["clonotype_id", "sample_id", "count"])
        for clonotype in clonotypes:
            for sample_id in sorted(clonotype["counts"]):
                writer.writerow([clonotype["clonotype_id"], sample_id, clonotype["counts"][sample_id]])

    anchor_counts = {}
    for clonotype in clonotypes:
        anchor = clonotype["cdr3_anchor"]
        if anchor:
            anchor_counts[anchor] = anchor_counts.get(anchor, 0) + 1
    if anchor_counts.get("mixed"):
        warn(
            f"{anchor_counts['mixed']} clonotypes have members whose CDR3 5' boundary was "
            "established differently; their cdr3_anchor is 'mixed' and only the cys_trp members "
            "carry a germline-defined boundary."
        )

    summary = {
        "clonotype_definition": definition,
        "annotation_mode": annotation_mode,
        "cdr3_anchor_counts": anchor_counts,
        "n_clonotypes": len(clonotypes),
        "n_annotations_grouped": len(annotations) - skipped,
        "n_annotations_without_cdr3": skipped,
        "n_annotations_without_counts": len(orphans),
        "total_count": sum(c["total_count"] for c in clonotypes),
        "diversity": diversity,
    }
    with open("./outputs/clonotype_summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)

    with open("./outputs/diversity.csv", "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample_id", "reads", "n_clonotypes", "shannon", "evenness", "top1_fraction", "top10_fraction"])
        for sample_id in sample_ids:
            d = diversity[sample_id]
            writer.writerow(
                [sample_id, d["reads"], d["n_clonotypes"], f"{d['shannon']:.4f}",
                 f"{d['evenness']:.4f}", f"{d['top1_fraction']:.4f}", f"{d['top10_fraction']:.4f}"]
            )

    print(f"{len(clonotypes)} clonotypes from {len(annotations)} annotated sequences", flush=True)
    for sample_id in sample_ids:
        d = diversity[sample_id]
        print(
            f"[{sample_id}] {d['n_clonotypes']} clonotypes, evenness {d['evenness']:.3f}, "
            f"top clone {d['top1_fraction']:.1%}",
            flush=True,
        )


if __name__ == "__main__":
    main()
