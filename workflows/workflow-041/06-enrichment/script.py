#!/usr/bin/env python3
"""Node 06 — Enrichment.

Turn per-sample clonotype counts into the evidence a ranking can be built on, and record
honestly which kinds of evidence this particular campaign can actually supply.

**Enrichment is a ranking signal, never evidence of target binding.** A clone's frequency rises
across rounds for reasons that have nothing to do with the target: binding to the plastic, the
blocking agent, the capture reagent or the streptavidin; faster phage propagation; amplification
bias; and founder effects in a bottlenecked population. Three separate quantities are therefore
computed, and the one that speaks to specificity is the only one that is about the target:

  * **Enrichment** — a smoothed frequency ratio, final selected round over round 0 where a naive
    library exists and over the first selected round where it does not. Which denominator was
    used is written into `enrichment_basis` on every row, because an enrichment "of 40" means
    different things against the two.
  * **Specificity contrast** — Fisher's exact test, one-sided, on the 2x2 of (this clonotype,
    every other clonotype) x (target arm, control arm) at the final round, with
    Benjamini-Hochberg correction across every tested clonotype. Only computed where a control
    arm exists. Replicates are pooled within arm for this test, because a per-replicate test
    would multiply the comparisons without adding counts; replicates are used separately, below,
    for concordance.
  * **Replicate concordance** — the fraction of independent replicates in which the clonotype
    enriched at all. A clone that rose in one replicate of three is a different proposition from
    one that rose in all three, and rank alone hides that. Null where there is only one
    replicate.

The statistics were chosen to have no tuning knobs. Frequencies are smoothed as
`(count + 1) / (total + 1)`, which is monotone in the count and defined when either is zero. A
beta-binomial or a shrinkage estimator would be defensible and is deliberately not used: both
introduce a fitted prior that would itself need validating, and the suite has no way to check
one yet.

The **count floor** is the other guard. A clonotype whose largest count in any single sample is
below `min_count` is written to the table with `ranked = False` and is never given a position,
because a ratio built on single-digit counts is noise wearing a number's clothes. Nothing is
dropped: the row is there, with the reason.
"""
import csv
import json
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


def smoothed_frequency(count, total):
    """(count + 1) / (total + 1). Monotone in count, defined at zero, and has no parameter."""
    return (count + 1.0) / (total + 1.0)


def benjamini_hochberg(pvalues):
    """BH step-up adjusted p-values, order preserved. Pure, so the tests can pin it."""
    n = len(pvalues)
    if n == 0:
        return []
    indexed = sorted(range(n), key=lambda i: pvalues[i])
    adjusted = [0.0] * n
    previous = 1.0
    for rank, index in enumerate(reversed(indexed), start=1):
        position = n - rank + 1
        value = min(previous, pvalues[index] * n / position)
        adjusted[index] = value
        previous = value
    return adjusted


def fisher_greater(a, b, c, d):
    """One-sided Fisher exact p-value for enrichment of a 2x2 [[a, b], [c, d]].

    scipy is used rather than a hand-rolled hypergeometric tail: a wrong implementation here
    would be invisible in the output and would silently mis-rank every campaign.
    """
    from scipy.stats import fisher_exact

    _, pvalue = fisher_exact([[a, b], [c, d]], alternative="greater")
    return float(pvalue)


def samples_for(campaign, round_number=None, arm=None):
    result = []
    for sample in campaign["samples"]:
        if round_number is not None and sample["round"] != round_number:
            continue
        if arm is not None and sample["arm"] != arm:
            continue
        result.append(sample)
    return result


def pooled_count(counts, clonotype_id, samples):
    return sum(counts.get(clonotype_id, {}).get(s["sample_id"], 0) for s in samples)


def pooled_total(totals, samples):
    return sum(totals.get(s["sample_id"], 0) for s in samples)


def choose_enrichment_basis(campaign):
    """Decide the denominator round once, and say which it is.

    Round 0 is the honest baseline. Where a campaign has none, the first selected round stands
    in, and `enrichment_basis` records that so nobody reads the two as the same quantity.
    """
    if campaign.get("has_round0"):
        return 0, "vs_round0"
    first_selected = min(campaign["selected_rounds"])
    return first_selected, f"vs_round{first_selected}"


# A replicate counts as enriched only if its smoothed frequency at least doubles over the
# baseline. A bare "greater than" is far too permissive: a clonotype going from one read to two
# is an increase, and counting it as enrichment would let a clone that moved only in noise score
# full concordance — hiding exactly the single-replicate duplicate burst this measure exists to
# catch. A doubling is the conventional fold-change line and needs no tuning.
CONCORDANCE_MIN_FOLD = 2.0


def replicate_concordance(counts, totals, clonotype_id, baseline_samples, final_samples):
    """Fraction of final-round replicates in which this clonotype enriched over the baseline.

    "Enriched" means the smoothed frequency rose by at least `CONCORDANCE_MIN_FOLD`, not merely
    that it rose. None where there is only one replicate — a single observation has no
    concordance, and reporting 1.0 for it would read as agreement that was never tested.
    """
    # A replicate that contributed no assigned reads cannot support enrichment. Its smoothed
    # frequency is (0+1)/(0+1) = 1.0, which beats any realistic baseline by more than the fold
    # threshold, so leaving it in made a dead replicate vote "enriched" for *every* clonotype --
    # inflating concordance and flipping `reproducible` to True for exactly the single-replicate
    # bursts this measure exists to catch. Such replicates leave both numerator and denominator.
    usable = [s for s in final_samples if totals.get(s["sample_id"], 0) > 0]
    if len(usable) < len(final_samples):
        dead = [s["sample_id"] for s in final_samples if totals.get(s["sample_id"], 0) == 0]
        warn(
            f"final-round replicates with no assigned reads are excluded from concordance: "
            f"{dead}. Concordance is over {len(usable)} of {len(final_samples)} replicates."
        )
    final_samples = usable
    if len(final_samples) < 2:
        return None
    baseline_count = pooled_count(counts, clonotype_id, baseline_samples)
    baseline_total = pooled_total(totals, baseline_samples)
    baseline_frequency = smoothed_frequency(baseline_count, baseline_total)

    enriched = 0
    for sample in final_samples:
        count = counts.get(clonotype_id, {}).get(sample["sample_id"], 0)
        total = totals.get(sample["sample_id"], 0)
        if smoothed_frequency(count, total) >= baseline_frequency * CONCORDANCE_MIN_FOLD:
            enriched += 1
    return enriched / len(final_samples)


def main():
    os.makedirs("./outputs", exist_ok=True)

    campaign = read_json("./inputs/campaign.json", "campaign.json")
    min_count = int(os.environ.get("PARAM_MIN_COUNT", "5"))
    fdr_alpha = float(os.environ.get("PARAM_FDR_ALPHA", "0.05"))

    clonotypes = read_tsv("./inputs/clonotypes.tsv", "clonotypes.tsv")
    count_rows = read_tsv("./inputs/clonotype_counts.tsv", "clonotype_counts.tsv")
    if not clonotypes:
        fail("clonotypes.tsv is empty. Node 05 produced nothing.")

    counts = {}
    totals = {}
    for row in count_rows:
        clonotype_id = row["clonotype_id"]
        sample_id = row["sample_id"]
        count = int(row["count"])
        counts.setdefault(clonotype_id, {})[sample_id] = count
        totals[sample_id] = totals.get(sample_id, 0) + count

    specificity_evidence = campaign.get("specificity_evidence", "none")
    final_round = campaign["final_round"]
    baseline_round, enrichment_basis = choose_enrichment_basis(campaign)

    baseline_samples = samples_for(campaign, round_number=baseline_round)
    if baseline_round > 0:
        baseline_samples = [s for s in baseline_samples if s["arm"] == "target"] or baseline_samples
    final_target_samples = samples_for(campaign, round_number=final_round, arm="target")
    final_control_samples = samples_for(campaign, round_number=final_round, arm="control")

    if not final_target_samples:
        fail(
            f"no target-arm sample at the final round ({final_round}). Enrichment has nothing to "
            "measure."
        )
    if not baseline_samples:
        fail(f"no sample at the baseline round ({baseline_round}).")

    print(
        f"baseline round {baseline_round} ({enrichment_basis}), final round {final_round}, "
        f"specificity_evidence={specificity_evidence}",
        flush=True,
    )

    baseline_total = pooled_total(totals, baseline_samples)
    target_total = pooled_total(totals, final_target_samples)
    control_total = pooled_total(totals, final_control_samples)

    rows = []
    tested_indices = []
    pvalues = []

    for clonotype in clonotypes:
        clonotype_id = clonotype["clonotype_id"]
        per_sample = counts.get(clonotype_id, {})
        max_count = max(per_sample.values()) if per_sample else 0

        baseline_count = pooled_count(counts, clonotype_id, baseline_samples)
        target_count = pooled_count(counts, clonotype_id, final_target_samples)
        control_count = pooled_count(counts, clonotype_id, final_control_samples)

        baseline_frequency = smoothed_frequency(baseline_count, baseline_total)
        target_frequency = smoothed_frequency(target_count, target_total)
        control_frequency = (
            smoothed_frequency(control_count, control_total) if final_control_samples else None
        )
        enrichment = target_frequency / baseline_frequency

        ranked = max_count >= min_count
        row = {
            "clonotype_id": clonotype_id,
            "cdr3_aa": clonotype.get("cdr3_aa", ""),
            "v_gene": clonotype.get("v_gene", ""),
            "j_gene": clonotype.get("j_gene", ""),
            "baseline_round": baseline_round,
            "enrichment_basis": enrichment_basis,
            "baseline_count": baseline_count,
            "final_target_count": target_count,
            "final_control_count": control_count if final_control_samples else "",
            "max_sample_count": max_count,
            "baseline_freq": round(baseline_frequency, 10),
            "final_freq": round(target_frequency, 10),
            "control_freq": round(control_frequency, 10) if control_frequency is not None else "",
            "enrichment": round(enrichment, 6),
            "ranked": ranked,
            "not_ranked_reason": "" if ranked else f"max sample count {max_count} < min_count {min_count}",
            "specificity_evidence": specificity_evidence,
            "replicate_concordance": "",
            "n_final_replicates": len(final_target_samples),
            "control_contrast_p": "",
            "control_contrast_q": "",
            "control_significant": "",
        }

        concordance = replicate_concordance(
            counts, totals, clonotype_id, baseline_samples, final_target_samples
        )
        if concordance is not None:
            row["replicate_concordance"] = round(concordance, 4)

        if final_control_samples and ranked:
            other_target = max(target_total - target_count, 0)
            other_control = max(control_total - control_count, 0)
            tested_indices.append(len(rows))
            pvalues.append(
                fisher_greater(target_count, other_target, control_count, other_control)
            )

        rows.append(row)

    if pvalues:
        qvalues = benjamini_hochberg(pvalues)
        for position, index in enumerate(tested_indices):
            rows[index]["control_contrast_p"] = f"{pvalues[position]:.6g}"
            rows[index]["control_contrast_q"] = f"{qvalues[position]:.6g}"
            rows[index]["control_significant"] = qvalues[position] <= fdr_alpha
        n_significant = sum(1 for q in qvalues if q <= fdr_alpha)
        print(
            f"specificity contrast: {len(pvalues)} clonotypes tested, {n_significant} significant "
            f"at FDR {fdr_alpha}",
            flush=True,
        )
    elif final_control_samples:
        warn("a control arm exists but no clonotype passed the count floor, so none was tested.")
    else:
        print(
            "no control arm: no specificity contrast computed. Enrichment is a ranking signal "
            "only, and every row says so.",
            flush=True,
        )

    n_ranked = sum(1 for r in rows if r["ranked"])
    if n_ranked == 0:
        warn(
            f"no clonotype reached the count floor of {min_count}. Nothing will be ranked. Either "
            "the campaign is too shallow or min_count is too high."
        )

    fields = list(rows[0].keys())
    with open("./outputs/enrichment.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "specificity_evidence": specificity_evidence,
        "enrichment_basis": enrichment_basis,
        "baseline_round": baseline_round,
        "final_round": final_round,
        "min_count": min_count,
        "fdr_alpha": fdr_alpha,
        "n_clonotypes": len(rows),
        "n_ranked": n_ranked,
        "n_below_count_floor": len(rows) - n_ranked,
        "n_tested_against_control": len(pvalues),
        "n_significant": sum(1 for r in rows if r["control_significant"] is True),
        "has_control_arm": bool(final_control_samples),
        "n_final_target_replicates": len(final_target_samples),
        "n_final_control_replicates": len(final_control_samples),
        "pooled_totals": {
            "baseline": baseline_total,
            "final_target": target_total,
            "final_control": control_total,
        },
    }
    with open("./outputs/enrichment_summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)

    print(
        f"{len(rows)} clonotypes, {n_ranked} above the count floor of {min_count}",
        flush=True,
    )
    if specificity_evidence != "control_arm":
        print(
            "NOTE: specificity_evidence is "
            f"'{specificity_evidence}'. These numbers rank clones; they do not show that any of "
            "them binds the target.",
            flush=True,
        )


if __name__ == "__main__":
    main()
