#!/usr/bin/env python3
"""Node 08 — Report.

Render one self-contained HTML page: what the campaign was, what QC cost it, how diversity
collapsed round over round, how the leading clonotypes moved, what the control arm said, and
the shortlist.

The page is built from plain string assembly and inline SVG rather than a template engine or a
plotting library. It has no external assets, so it opens from a file:// URL with no network,
which is what a user actually does with it.

The one thing this node insists on: **the specificity declaration is the first thing on the
page, not a footnote.** Where `specificity_evidence` is anything other than `control_arm`, a
banner says so above the shortlist, in the same words that ride on every exported panel row.
A reader who skims one element of this report should not be able to come away believing the
ranking demonstrates target binding when it does not.

Charts are drawn only where the data supports them. A campaign with one replicate gets no
concordance column; a campaign with no control arm gets no contrast column and an explanation
in its place, rather than a column of blanks that looks like a measurement returning nothing.
For the same reason a `cdr3`-mode run gets no V-gene and J-gene columns — nothing assigned them
— and a second banner beside the specificity one, saying that no germline was consulted, how
many CDR3s carry a germline-defined 5' boundary, and why no panel was exported.
"""
import csv
import html
import json
import os
import sys
from datetime import datetime, timezone

csv.field_size_limit(10_000_000)

EVIDENCE_TEXT = {
    "control_arm": (
        "ok",
        "A control arm was panned alongside the target, so the ranking below includes a "
        "target-versus-control specificity contrast.",
    ),
    "round0_only": (
        "warn",
        "No control arm. Enrichment is measured against the naive library, which shows that a "
        "clone rose during selection but not that it rose because of the target. Binding to the "
        "plastic, the blocking agent or the capture reagent produces the same signal.",
    ),
    "none": (
        "warn",
        "No control arm and no naive round. The ranking is round-over-round frequency and "
        "nothing more. It cannot distinguish a target binder from a fast propagator.",
    ),
}


def fail(message):
    print(f"ERROR: {message}", flush=True)
    sys.exit(1)


def read_json(path, label, required=True):
    if not os.path.exists(path):
        if required:
            fail(f"{label} not found at {path}. The upstream node must run first.")
        return {}
    with open(path) as handle:
        return json.load(handle)


def read_tsv(path, label, required=True):
    if not os.path.exists(path):
        if required:
            fail(f"{label} not found at {path}. The upstream node must run first.")
        return []
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_csv(path, label, required=True):
    if not os.path.exists(path):
        if required:
            fail(f"{label} not found at {path}.")
        return []
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def esc(value):
    return html.escape(str(value if value is not None else ""))


def to_float(value, default=0.0):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def is_true(value):
    return str(value).strip().lower() in ("true", "1", "yes")


def line_chart(series, width=640, height=240, x_labels=None, y_label="", log_y=False):
    """A minimal multi-series SVG line chart.

    `series` is a list of (name, [(x, y), ...]). Returns an SVG string. Deliberately plain:
    no library, no external assets, and nothing that needs a browser to fetch anything.
    """
    import math

    pad_left, pad_right, pad_top, pad_bottom = 52, 120, 16, 34
    plot_w = width - pad_left - pad_right
    plot_h = height - pad_top - pad_bottom

    points = [p for _, pts in series for p in pts]
    if not points:
        return '<p class="muted">No data to plot.</p>'

    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    if log_y:
        ys = [math.log10(max(y, 1e-9)) for y in ys]
    x_min, x_max = min(xs), max(xs)
    y_min, y_max = min(ys), max(ys)
    if x_max == x_min:
        x_max = x_min + 1
    if y_max == y_min:
        y_max = y_min + (abs(y_min) or 1) * 0.1

    def sx(x):
        return pad_left + (x - x_min) / (x_max - x_min) * plot_w

    def sy(y):
        value = math.log10(max(y, 1e-9)) if log_y else y
        return pad_top + plot_h - (value - y_min) / (y_max - y_min) * plot_h

    palette = ["#2f6fb5", "#c2562c", "#3f8f52", "#8a4fa8", "#b5932f", "#4aa6a6", "#a3496b", "#6b7280"]
    parts = [f'<svg viewBox="0 0 {width} {height}" width="100%" role="img">']
    parts.append(
        f'<rect x="{pad_left}" y="{pad_top}" width="{plot_w}" height="{plot_h}" '
        'fill="#fbfbfd" stroke="#dcdfe5"/>'
    )
    for fraction in (0.0, 0.5, 1.0):
        y = pad_top + plot_h * fraction
        value = y_max - (y_max - y_min) * fraction
        shown = f"1e{value:.1f}" if log_y else f"{value:.3g}"
        parts.append(f'<line x1="{pad_left}" y1="{y:.1f}" x2="{pad_left + plot_w}" y2="{y:.1f}" stroke="#e8eaef"/>')
        parts.append(
            f'<text x="{pad_left - 6}" y="{y + 4:.1f}" text-anchor="end" font-size="10" fill="#6b7280">{esc(shown)}</text>'
        )
    for index, x in enumerate(sorted(set(xs))):
        label = x_labels[index] if x_labels and index < len(x_labels) else str(x)
        parts.append(
            f'<text x="{sx(x):.1f}" y="{height - 12}" text-anchor="middle" font-size="10" fill="#6b7280">{esc(label)}</text>'
        )
    if y_label:
        parts.append(
            f'<text x="12" y="{pad_top + plot_h / 2:.1f}" font-size="10" fill="#6b7280" '
            f'transform="rotate(-90 12 {pad_top + plot_h / 2:.1f})" text-anchor="middle">{esc(y_label)}</text>'
        )
    for index, (name, pts) in enumerate(series):
        colour = palette[index % len(palette)]
        ordered = sorted(pts)
        path = " ".join(f"{sx(x):.1f},{sy(y):.1f}" for x, y in ordered)
        parts.append(f'<polyline points="{path}" fill="none" stroke="{colour}" stroke-width="1.8"/>')
        for x, y in ordered:
            parts.append(f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="2.5" fill="{colour}"/>')
        legend_y = pad_top + 12 + index * 15
        parts.append(f'<rect x="{pad_left + plot_w + 12}" y="{legend_y - 7}" width="9" height="9" fill="{colour}"/>')
        parts.append(
            f'<text x="{pad_left + plot_w + 26}" y="{legend_y + 1}" font-size="10" fill="#374151">{esc(name[:18])}</text>'
        )
    parts.append("</svg>")
    return "".join(parts)


def table(headers, rows, classes=""):
    head = "".join(f"<th>{esc(h)}</th>" for h in headers)
    body = []
    for row in rows:
        body.append("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in row) + "</tr>")
    return f'<table class="{classes}"><thead><tr>{head}</tr></thead><tbody>{"".join(body)}</tbody></table>'


def build_diversity_series(diversity, samples):
    by_round = {}
    for sample in samples:
        entry = diversity.get(sample["sample_id"])
        if not entry:
            continue
        by_round.setdefault(sample["arm"], []).append((sample["round"], entry))
    evenness = []
    richness = []
    for arm, entries in sorted(by_round.items()):
        collapsed = {}
        for round_number, entry in entries:
            collapsed.setdefault(round_number, []).append(entry)
        evenness.append(
            (
                f"{arm} evenness",
                [
                    (r, sum(e["evenness"] for e in es) / len(es))
                    for r, es in sorted(collapsed.items())
                ],
            )
        )
        richness.append(
            (
                f"{arm} clonotypes",
                [
                    (r, sum(e["n_clonotypes"] for e in es) / len(es))
                    for r, es in sorted(collapsed.items())
                ],
            )
        )
    return evenness, richness


def build_trajectories(counts_rows, samples, clonotype_ids, arm="target"):
    totals = {}
    counts = {}
    for row in counts_rows:
        sample_id = row["sample_id"]
        count = int(row["count"])
        totals[sample_id] = totals.get(sample_id, 0) + count
        counts.setdefault(row["clonotype_id"], {})[sample_id] = count

    relevant = [s for s in samples if s["arm"] in (arm, "naive")]
    series = []
    for clonotype_id in clonotype_ids:
        by_round = {}
        for sample in relevant:
            sid = sample["sample_id"]
            total = totals.get(sid, 0)
            if not total:
                continue
            frequency = counts.get(clonotype_id, {}).get(sid, 0) / total
            by_round.setdefault(sample["round"], []).append(frequency)
        points = [(r, sum(v) / len(v)) for r, v in sorted(by_round.items())]
        if points:
            series.append((clonotype_id, points))
    return series


def main():
    os.makedirs("./outputs", exist_ok=True)

    campaign = read_json("./inputs/campaign.json", "campaign.json", required=False)
    qc = read_json("./inputs/qc.json", "qc.json", required=False)
    clonotype_summary = read_json("./inputs/clonotype_summary.json", "clonotype_summary.json", required=False)
    enrichment_summary = read_json("./inputs/enrichment_summary.json", "enrichment_summary.json", required=False)
    panel_summary = read_json("./inputs/panel_summary.json", "panel_summary.json", required=False)

    ranked = read_tsv("./inputs/ranked_clonotypes.tsv", "ranked_clonotypes.tsv")
    counts_rows = read_tsv("./inputs/clonotype_counts.tsv", "clonotype_counts.tsv", required=False)
    qc_rows = read_csv("./inputs/qc_summary.csv", "qc_summary.csv", required=False)

    if not ranked:
        fail("ranked_clonotypes.tsv is empty. Node 07 produced nothing to report.")

    samples = campaign.get("samples", [])
    evidence = campaign.get("specificity_evidence", enrichment_summary.get("specificity_evidence", "none"))
    level, evidence_message = EVIDENCE_TEXT.get(evidence, EVIDENCE_TEXT["none"])
    has_control = bool(campaign.get("has_control_arm"))
    annotation_mode = campaign.get("annotation_mode", "vdj")

    shortlist = [r for r in ranked if is_true(r.get("shortlist"))]
    top_ids = [r["clonotype_id"] for r in shortlist[:8]]

    evenness_series, richness_series = build_diversity_series(
        clonotype_summary.get("diversity", {}), samples
    )
    trajectories = build_trajectories(counts_rows, samples, top_ids) if counts_rows else []

    generated = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    if annotation_mode == "cdr3":
        shortlist_headers = ["Rank", "Clonotype", "CDR3 (aa)", "5' anchor", "Baseline freq", "Final freq", "Enrichment"]
    else:
        shortlist_headers = ["Rank", "Clonotype", "CDR3 (aa)", "V gene", "J gene", "Baseline freq", "Final freq", "Enrichment"]
    if has_control:
        shortlist_headers += ["Control q", "Significant"]
    if any(str(r.get("replicate_concordance", "")).strip() for r in ranked):
        shortlist_headers.append("Replicate concordance")

    shortlist_rows = []
    for row in shortlist:
        cells = [
            row.get("rank", ""),
            row.get("clonotype_id", ""),
            row.get("cdr3_aa", ""),
        ]
        if annotation_mode == "cdr3":
            cells.append(row.get("cdr3_anchor", "—"))
        else:
            cells += [row.get("v_gene", ""), row.get("j_gene", "")]
        cells += [
            f"{to_float(row.get('baseline_freq')):.3e}",
            f"{to_float(row.get('final_freq')):.3e}",
            f"{to_float(row.get('enrichment')):.2f}",
        ]
        if has_control:
            cells += [row.get("control_contrast_q", "—"), "yes" if is_true(row.get("control_significant")) else "no"]
        if "Replicate concordance" in shortlist_headers:
            cells.append(row.get("replicate_concordance", "—"))
        shortlist_rows.append(cells)

    qc_headers = ["Sample", "Round", "Arm", "Rep", "Reads in", "Reads out", "Merge rate", "Mean length"]
    qc_table_rows = [
        [
            r.get("sample_id", ""), r.get("round", ""), r.get("arm", ""), r.get("replicate", ""),
            r.get("reads_in", ""), r.get("reads_out", ""),
            (f"{to_float(r.get('merge_rate')):.3f}" if str(r.get("merge_rate", "")).strip() else "—"),
            f"{to_float(r.get('mean_length')):.0f}",
        ]
        for r in qc_rows
    ]

    contrast_section = (
        f"<p>{esc(enrichment_summary.get('n_tested_against_control', 0))} clonotypes were tested "
        f"against the control arm; "
        f"{esc(enrichment_summary.get('n_significant', 0))} are significant at FDR "
        f"{esc(enrichment_summary.get('fdr_alpha', ''))} (Fisher exact, one-sided, "
        f"Benjamini-Hochberg corrected). Replicates were pooled within arm for the test.</p>"
        if has_control
        else f'<p class="muted">{esc(evidence_message)}</p>'
    )

    pairing_note = panel_summary.get("pairing_note", "")

    withheld = panel_summary.get("panel_withheld_reason", "")
    anchor_counts = clonotype_summary.get("cdr3_anchor_counts", {})
    if annotation_mode == "cdr3":
        unanchored = int(anchor_counts.get("frame_start", 0)) + int(anchor_counts.get("mixed", 0))
        anchor_sentence = (
            f" {int(anchor_counts.get('cys_trp', 0))} of {sum(int(v) for v in anchor_counts.values())} "
            f"clonotypes have a cysteine-anchored 5' boundary and are IMGT CDR3s; the other "
            f"{unanchored} are bounded by the amplification primer and are comparable within "
            "this campaign only."
            if anchor_counts else ""
        )
        mode_banner = (
            '<div class="banner warn"><strong>CDR3-only mode.</strong> No germline database was '
            "consulted, so there is no V gene, no J gene, no productivity call and no variable "
            "domain in this report. Clonotypes are CDR3 amino acid sequences cut out of the "
            f"reads by their FR4 motif.{esc(anchor_sentence)} "
            f"{esc(withheld)}</div>"
        )
        germline_caveat = (
            "No germline was consulted at all, so nothing here is a V or J assignment, and two "
            "clones sharing a CDR3 but descending from different V genes are reported as one."
        )
    else:
        mode_banner = ""
        germline_caveat = (
            "Germline assignment uses OGRDB IG V/D/J alleles only. Constant-region calling is off."
        )

    document = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Display Campaign Repertoire Analysis</title>
<style>
 :root {{ color-scheme: light; }}
 body {{ font: 15px/1.55 -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
        margin: 0; padding: 32px; color: #1f2430; background: #fff; max-width: 1100px; }}
 h1 {{ font-size: 24px; margin: 0 0 4px; }}
 h2 {{ font-size: 17px; margin: 32px 0 10px; padding-bottom: 6px; border-bottom: 1px solid #e5e7eb; }}
 .sub {{ color: #6b7280; font-size: 13px; margin-bottom: 20px; }}
 .banner {{ padding: 12px 14px; border-radius: 6px; margin: 16px 0; font-size: 14px; }}
 .banner.ok {{ background: #eef7f0; border: 1px solid #bcdcc6; }}
 .banner.warn {{ background: #fdf4e7; border: 1px solid #f0d6a8; }}
 .banner strong {{ display: block; margin-bottom: 3px; }}
 table {{ border-collapse: collapse; width: 100%; font-size: 13px; margin: 10px 0; }}
 th, td {{ text-align: left; padding: 6px 9px; border-bottom: 1px solid #eceef2; }}
 th {{ background: #f7f8fa; font-weight: 600; }}
 td {{ font-variant-numeric: tabular-nums; }}
 .cards {{ display: flex; flex-wrap: wrap; gap: 10px; margin: 14px 0; }}
 .card {{ border: 1px solid #e5e7eb; border-radius: 6px; padding: 10px 14px; min-width: 130px; }}
 .card .k {{ font-size: 11px; color: #6b7280; text-transform: uppercase; letter-spacing: .03em; }}
 .card .v {{ font-size: 19px; font-variant-numeric: tabular-nums; }}
 .muted {{ color: #6b7280; }}
 code {{ background: #f3f4f6; padding: 1px 4px; border-radius: 3px; font-size: 12px; }}
 footer {{ margin-top: 36px; padding-top: 12px; border-top: 1px solid #e5e7eb; color: #6b7280; font-size: 12px; }}
</style></head><body>

<h1>Display Campaign Repertoire Analysis</h1>
<div class="sub">workflow-041 &middot; generated {esc(generated)}</div>

<div class="banner {level}">
  <strong>Specificity evidence: {esc(evidence)}</strong>
  {esc(evidence_message)}
</div>
{mode_banner}

<div class="cards">
  <div class="card"><div class="k">Samples</div><div class="v">{esc(campaign.get('n_samples', len(samples)))}</div></div>
  <div class="card"><div class="k">Rounds</div><div class="v">{esc(", ".join(str(r) for r in campaign.get('rounds', [])))}</div></div>
  <div class="card"><div class="k">Reads in</div><div class="v">{esc(qc.get('total_reads_in', '—'))}</div></div>
  <div class="card"><div class="k">Unique seqs</div><div class="v">{esc(clonotype_summary.get('n_annotations_grouped', '—'))}</div></div>
  <div class="card"><div class="k">Clonotypes</div><div class="v">{esc(clonotype_summary.get('n_clonotypes', '—'))}</div></div>
  <div class="card"><div class="k">Above floor</div><div class="v">{esc(enrichment_summary.get('n_ranked', '—'))}</div></div>
  <div class="card"><div class="k">Shortlisted</div><div class="v">{esc(len(shortlist))}</div></div>
</div>

<h2>Shortlist</h2>
<p class="muted">Ranked on the evidence available: above the count floor first, then control-arm
significance where a control exists, then enrichment, then replicate concordance, then final-round
count. Every row carries <code>specificity_evidence = {esc(evidence)}</code> into the exported panel.</p>
{table(shortlist_headers, shortlist_rows) if shortlist_rows else '<p class="muted">No clonotype passed the count floor, so nothing was shortlisted. The ranked table lists every clonotype with its reason.</p>'}

<h2>Target versus control</h2>
{contrast_section}

<h2>Enrichment trajectories</h2>
<p class="muted">Frequency of the leading shortlisted clonotypes in the target arm, by round.
Log scale. Round 0 is the naive library where one exists.</p>
{line_chart(trajectories, y_label="frequency", log_y=True) if trajectories else '<p class="muted">Not enough rounds to plot a trajectory.</p>'}

<h2>Diversity collapse</h2>
<p class="muted">A selection that is working loses diversity round over round. A flat curve means
the selection did not bite, and no enrichment number below should be read as a binder.</p>
{line_chart(evenness_series, y_label="Shannon evenness") if evenness_series else '<p class="muted">No diversity data.</p>'}
{line_chart(richness_series, y_label="clonotypes") if richness_series else ''}

<h2>Read QC</h2>
{table(qc_headers, qc_table_rows) if qc_table_rows else '<p class="muted">No QC summary available.</p>'}

<h2>What this report does not say</h2>
<ul>
  <li>Enrichment is a ranking signal. Neither it nor the control contrast is a binding assay.</li>
  <li>UMIs are not used, so PCR duplicates inflate counts; a clone amplified efficiently can look enriched.</li>
  <li>{esc(pairing_note)}</li>
  <li>{esc(germline_caveat)}</li>
</ul>

<footer>
 Clonotype definition: <code>{esc(campaign.get('clonotype_definition', ''))}</code> &middot;
 enrichment basis: <code>{esc(enrichment_summary.get('enrichment_basis', ''))}</code> &middot;
 count floor: <code>{esc(enrichment_summary.get('min_count', ''))}</code> &middot;
 library format: <code>{esc(campaign.get('library_format', ''))}</code> &middot;
 annotation mode: <code>{esc(annotation_mode)}</code>
</footer>
</body></html>
"""

    with open("./outputs/report.html", "w") as handle:
        handle.write(document)

    report_summary = {
        "specificity_evidence": evidence,
        "annotation_mode": annotation_mode,
        "cdr3_anchor_counts": anchor_counts,
        "panel_withheld_reason": withheld,
        "n_shortlisted": len(shortlist),
        "n_clonotypes": len(ranked),
        "has_control_arm": has_control,
        "charts": {
            "trajectories": len(trajectories),
            "diversity_series": len(evenness_series),
        },
        "generated": generated,
    }
    with open("./outputs/report_summary.json", "w") as handle:
        json.dump(report_summary, handle, indent=2)

    print(f"wrote report.html ({len(document)} bytes), {len(shortlist)} shortlisted", flush=True)


if __name__ == "__main__":
    main()
