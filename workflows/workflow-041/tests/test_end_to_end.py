#!/usr/bin/env python3
"""Run the whole pipeline on synthetic campaigns and assert the planted answers.

Needs abstar and fastp, so this is the test that proves the nodes work against the real tools
rather than against each other's assumptions. `test_logic.py` covers the reasoning without them.

Two scenarios run:

  **A — full campaign.** Rounds 0-3, target and control arms, two replicates. The planted
  clones must come out where the fixture says they should: TARGET first and significant, STICKY
  enriched but *not* significant, ABUNDANT0 not treated as a binder, DUPBURST not reproducible.
  The assertion that matters most is the pair: STICKY's enrichment must be high enough that a
  pipeline ranking on enrichment alone would promote it, *and* it must still fail the control
  contrast. That is the whole argument for the control arm, and if it ever stops holding the
  pipeline has quietly become one that cannot tell a binder from a plastic-sticker.

  **B — no control arm.** The same campaign with the control dropped. Every artifact must
  declare `specificity_evidence = round0_only`, including every exported panel row, so the
  absence cannot be lost on the way to workflow-039.

Usage:  python3 tests/test_end_to_end.py [--work <dir>] [--keep]
"""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TESTS = os.path.join(ROOT, "tests")

PASSED = 0
FAILED = []


def check(label, condition, detail=""):
    global PASSED
    if condition:
        PASSED += 1
        print(f"  ok   {label}")
    else:
        FAILED.append(f"{label}{(' — ' + detail) if detail else ''}")
        print(f"  FAIL {label}{(' — ' + detail) if detail else ''}")


def run(cmd, label):
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print((result.stdout or "")[-3000:])
        print((result.stderr or "")[-3000:])
        raise SystemExit(f"{label} failed with exit {result.returncode}")
    return result


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_csv_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def build_and_run(work, extra_fixture_args, params=None):
    campaign = os.path.join(work, "campaign")
    pipeline = os.path.join(work, "run")
    os.makedirs(campaign, exist_ok=True)
    run(
        [sys.executable, os.path.join(TESTS, "make_campaign.py"), campaign, "--small", *extra_fixture_args],
        "make_campaign",
    )
    cmd = [
        sys.executable, os.path.join(TESTS, "run_pipeline.py"),
        "--campaign", campaign, "--work", pipeline, "--quiet",
    ]
    if params:
        cmd += ["--params", *params]
    run(cmd, "run_pipeline")
    with open(os.path.join(campaign, "truth.json")) as handle:
        truth = json.load(handle)
    return campaign, pipeline, truth


def artifact(pipeline, node, name):
    return os.path.join(pipeline, node, "outputs", name)


def scenario_a(work):
    print("\nScenario A — full campaign with a control arm")
    campaign, pipeline, truth = build_and_run(work, [])

    with open(artifact(pipeline, "01-ingest-campaign", "campaign.json")) as handle:
        manifest = json.load(handle)
    check("A campaign declares a control arm", manifest["specificity_evidence"] == "control_arm")
    check("A round 0 is present", manifest["has_round0"] is True)
    check("A every round is ingested", manifest["rounds"] == [0, 1, 2, 3])
    check("A VHH pairing needs no measurement", manifest["pairing_recoverable"] == "yes")

    with open(artifact(pipeline, "04-annotate", "annotation_summary.json")) as handle:
        annotation = json.load(handle)
    check("A no read matched a constant-region allele", annotation["constant_region_matches"] == 0)
    check("A only IGH was annotated", list(annotation["by_locus"]) == ["IGH"])
    check("A most sequences annotated", annotation["annotated"] > 0.9 * annotation["input_sequences"])

    header = read_tsv(artifact(pipeline, "04-annotate", "annotations.tsv"))[0].keys()
    check("A annotations carry no c_call", "c_call" not in header)
    check("A annotations carry no c_gene", "c_gene" not in header)
    check("A annotations carry V-call ties", "v_call_ties" in header)

    ranked = read_tsv(artifact(pipeline, "07-rank-and-export", "ranked_clonotypes.tsv"))
    by_cdr3 = {r["cdr3_aa"]: r for r in ranked}
    planted = {name: truth["clones"][name]["cdr3_aa"] for name in ("TARGET", "STICKY", "ABUNDANT0", "DUPBURST")}
    for name, cdr3 in planted.items():
        check(f"A {name} survived to the ranked table", cdr3 in by_cdr3)
    if not all(cdr3 in by_cdr3 for cdr3 in planted.values()):
        return

    target = by_cdr3[planted["TARGET"]]
    sticky = by_cdr3[planted["STICKY"]]
    abundant = by_cdr3[planted["ABUNDANT0"]]
    burst = by_cdr3[planted["DUPBURST"]]

    check("A TARGET ranks first", int(target["rank"]) == 1, f"rank {target['rank']}")
    check("A TARGET is significant against the control", target["control_significant"] == "True")
    check("A TARGET is reproducible across replicates", target["reproducible"] == "True")
    check("A TARGET is shortlisted", target["shortlist"] == "True")

    # The control arm's whole reason for existing, asserted as a pair.
    check(
        "A STICKY enriched enough that enrichment alone would promote it",
        float(sticky["enrichment"]) > 5.0,
        f"enrichment {sticky['enrichment']}",
    )
    check(
        "A STICKY is NOT significant — the control arm demoted it",
        sticky["control_significant"] != "True",
        f"q {sticky['control_contrast_q']}",
    )
    check(
        "A TARGET outranks STICKY",
        int(target["rank"]) < int(sticky["rank"]),
        f"{target['rank']} vs {sticky['rank']}",
    )

    check(
        "A ABUNDANT0 did not enrich",
        float(abundant["enrichment"]) < 1.0,
        f"enrichment {abundant['enrichment']}",
    )
    check(
        "A ABUNDANT0's round-0 dominance is visible",
        float(abundant["baseline_freq"]) > 0.3,
        f"round0 freq {abundant['baseline_freq']}",
    )

    check(
        "A DUPBURST is not reproducible",
        burst["reproducible"] == "False",
        f"concordance {burst['replicate_concordance']}",
    )
    check(
        "A DUPBURST's concordance shows the single-replicate burst",
        float(burst["replicate_concordance"]) <= 0.5,
        f"concordance {burst['replicate_concordance']}",
    )

    panel = read_csv_rows(artifact(pipeline, "07-rank-and-export", "panel.csv"))
    check("A the panel is not empty", len(panel) > 0)
    check("A the panel leads with 039's columns", list(panel[0])[:3] == ["clone_id", "vh", "vl"])
    check("A every panel row has a heavy chain", all(r["vh"] for r in panel))
    check("A no panel row invents a light chain", all(not r["vl"] for r in panel))
    check(
        "A every panel row carries the specificity declaration",
        all(r["specificity_evidence"] == "control_arm" for r in panel),
    )

    report = artifact(pipeline, "08-report", "report.html")
    check("A the report was written", os.path.exists(report))
    with open(report) as handle:
        html = handle.read()
    check("A the report states the specificity evidence", "Specificity evidence: control_arm" in html)
    check("A the report names the UMI limitation", "UMIs are not used" in html)
    check("A the report is self-contained", "http://" not in html.replace("http://www.w3.org", ""))
    # The column holds `baseline_freq`, which node 06 falls back to the first selected round for
    # when a campaign has no naive library -- the exact case the field was renamed for. Heading it
    # "Round-0 freq" promised a round the number need not come from.
    check(
        "A the baseline column is headed for what it holds, not for round 0",
        "<th>Baseline freq</th>" in html and "Round-0 freq" not in html,
    )


def scenario_b(work):
    print("\nScenario B — no control arm; the absence must survive to every artifact")
    campaign, pipeline, truth = build_and_run(work, ["--no-control"])

    with open(artifact(pipeline, "01-ingest-campaign", "campaign.json")) as handle:
        manifest = json.load(handle)
    check("B the campaign declares round0_only", manifest["specificity_evidence"] == "round0_only")
    check("B no control arm is recorded", manifest["has_control_arm"] is False)

    with open(artifact(pipeline, "06-enrichment", "enrichment_summary.json")) as handle:
        enrichment = json.load(handle)
    check("B nothing was tested against a control", enrichment["n_tested_against_control"] == 0)
    check("B nothing was called significant", enrichment["n_significant"] == 0)

    rows = read_tsv(artifact(pipeline, "06-enrichment", "enrichment.tsv"))
    check(
        "B every enrichment row declares round0_only",
        all(r["specificity_evidence"] == "round0_only" for r in rows),
    )
    check("B no row carries a contrast q", all(r["control_contrast_q"] == "" for r in rows))

    panel = read_csv_rows(artifact(pipeline, "07-rank-and-export", "panel.csv"))
    check("B the panel is still produced", len(panel) > 0)
    check(
        "B every panel row declares round0_only",
        all(r["specificity_evidence"] == "round0_only" for r in panel),
        "a downstream consumer must not mistake this for a controlled campaign",
    )

    with open(artifact(pipeline, "08-report", "report.html")) as handle:
        html = handle.read()
    check("B the report states round0_only", "Specificity evidence: round0_only" in html)
    check("B the report explains what is missing", "No control arm" in html)

    # Enrichment must still be computed — the point is that it is declared, not withheld.
    check("B enrichment was still computed", any(float(r["enrichment"]) > 2 for r in rows))


def scenario_c():
    """The licensing guard must fail loudly, never report a clean zero it did not measure.

    Node 04's constant-region check is what enforces this workflow's germline licensing
    boundary. It decided *whether* constant columns exist from CONSTANT_COLUMNS but built its
    detection from `c_call`/`c_gene` only, so an abstar column rename would have made it report
    0 matches and pass silently -- indistinguishable from a genuinely constant-free library.
    Needs polars, so it lives here rather than in test_logic.py.
    """
    print("\nScenario C — the constant-region guard cannot silently no-op")
    import importlib.util

    import polars as pl

    spec = importlib.util.spec_from_file_location(
        "n04_guard", os.path.join(ROOT, "04-annotate", "script.py")
    )
    n04 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(n04)

    today = pl.DataFrame({"c_call": ["IGHG1*01"] * 10, "c_score": [99.0] * 10})
    matches, present = n04.count_constant_matches(today)
    check("C constant matches are counted when c_call is present", matches == 10, f"got {matches}")
    check("C c_call is reported as a present constant column", "c_call" in present)

    none_present = pl.DataFrame({"sequence_id": ["a", "b"], "cdr3_aa": ["AR", "AK"]})
    check(
        "C a frame with no constant columns reports zero without failing",
        n04.count_constant_matches(none_present) == (0, []),
    )

    renamed = pl.DataFrame(
        {"c_score": [99.0] * 10, "c_identity": [1.0] * 10, "c_species": ["human"] * 10}
    )
    raised = False
    try:
        n04.count_constant_matches(renamed)
    except ValueError as exc:
        raised = "c_call" in str(exc)
    check(
        "C the guard raises when constant columns exist but c_call/c_gene do not",
        raised,
        "a renamed c_call must not make the licensing guard a silent no-op",
    )

    # A partial annotation failure is what a real library with a marginal amplicon looks like.
    # abstar returns a row per input sequence either way, so counting rows as "annotated"
    # reported 100 real annotations out of 1000 reads as "annotated: 1000, failed: 0".
    # Found by running real panning reads (SRP158510) through the node; see tests/README.md.
    partial = pl.DataFrame({
        "sequence_id": [f"s{i}" for i in range(1000)],
        "annotation_status": ["annotated"] * 100 + ["unassigned"] * 900,
        "cdr3_aa": ["ARDYW"] * 100 + [None] * 900,
        "productive": [True] * 100 + [None] * 900,
        "locus": ["IGH"] * 100 + [None] * 900,
    })
    summary = n04.summarise(partial, 1000)
    check(
        "C a partial annotation failure is counted honestly",
        summary["annotated"] == 100 and summary["annotation_failed"] == 900,
        f"got annotated={summary['annotated']}, failed={summary['annotation_failed']}, "
        "expected 100 and 900",
    )
    check(
        "C failed rows are not tallied under a null locus",
        summary["by_locus"] == {"IGH": 100},
        f"got {summary['by_locus']}",
    )
    all_good = pl.DataFrame({
        "sequence_id": ["a", "b"],
        "annotation_status": ["annotated", "annotated"],
        "cdr3_aa": ["ARDYW", "ARGGY"],
        "productive": [True, True],
        "locus": ["IGH", "IGH"],
    })
    good = n04.summarise(all_good, 2)
    check(
        "C a clean run still reports every sequence annotated",
        good["annotated"] == 2 and good["annotation_failed"] == 0,
        f"got {good['annotated']} / {good['annotation_failed']}",
    )


def scenario_d(work):
    """A whole campaign through cdr3 mode, on the amplicon shape that defeated vdj mode.

    The fixture is cut to the real SRP158510 geometry -- conserved cysteine, CDR3, FR4 motif,
    single-end, nothing else -- which vdj mode annotated 0 of 2000 reads from. What this
    scenario pins is not that the mode runs, but that it runs *without claiming anything it did
    not measure*: no V or J gene anywhere, no panel row for a construct nobody can express, the
    5' anchoring of every CDR3 on the record, and the planted clones still found and ranked.
    """
    print("\nScenario D — cdr3 mode on a short CDR3 amplicon")
    campaign, pipeline, truth = build_and_run(
        work,
        ["--cdr3-amplicon"],
        params=["annotation_mode=cdr3", "clonotype_definition=cdr3_aa", "min_count=2"],
    )

    with open(artifact(pipeline, "01-ingest-campaign", "campaign.json")) as handle:
        campaign_json = json.load(handle)
    check("D node 01 records the mode", campaign_json.get("annotation_mode") == "cdr3")
    check("D node 01 records that no germline was consulted", campaign_json.get("germline_consulted") is False)
    check(
        "D nothing is paired in cdr3 mode",
        campaign_json.get("pairing_recoverable") == "no",
        f"got {campaign_json.get('pairing_recoverable')!r}",
    )

    with open(artifact(pipeline, "02-qc-reads", "qc.json")) as handle:
        qc = json.load(handle)
    # The vdj floor of 150 nt would discard every read of a ~90 nt amplicon, and fastp would
    # still exit 0 -- the run would reach node 04 with empty FASTQs and no explanation.
    check(
        "D node 02 applies the cdr3 length floor, not the vdj one",
        qc.get("length_floor_applied") == qc.get("cdr3_min_read_length") < qc.get("min_length"),
        f"applied {qc.get('length_floor_applied')}, min_length {qc.get('min_length')}",
    )
    check("D node 02 says which floor it applied and why", "cdr3" in (qc.get("length_floor_reason") or ""))

    with open(artifact(pipeline, "04-annotate", "annotation_summary.json")) as handle:
        annotation = json.load(handle)
    check(
        "D CDR3s are extracted from an amplicon vdj mode cannot annotate",
        annotation["annotated"] > 0,
        f"annotated {annotation['annotated']} of {annotation['input_sequences']}",
    )
    check("D no germline database is named", annotation.get("germline_db") is None)
    check("D no germline was consulted", annotation.get("germline_consulted") is False)
    check("D abstar is not credited with the result", annotation.get("abstar_version") is None)
    check(
        "D the fields that cannot be filled are listed",
        "v_call" in annotation.get("fields_not_available", []),
    )
    check(
        "D the cysteine anchor is found on this amplicon geometry",
        annotation.get("anchor_counts", {}).get("cys_trp", 0) > 0,
        f"anchors {annotation.get('anchor_counts')}",
    )

    annotations = read_tsv(artifact(pipeline, "04-annotate", "annotations.tsv"))
    germline_fields = ["v_call", "j_call", "v_gene", "j_gene", "v_identity", "productive"]
    populated = [
        field for field in germline_fields
        if any((row.get(field) or "").strip() for row in annotations)
    ]
    check(
        "D every germline-derived field is empty, not plausible",
        not populated,
        f"populated: {populated}",
    )
    check(
        "D every extracted row records how its 5' end was bounded",
        all((row.get("cdr3_anchor") or "") in ("cys_trp", "frame_start") for row in annotations),
    )

    clonotypes = read_tsv(artifact(pipeline, "05-clonotype", "clonotypes.tsv"))
    check("D clonotypes carry the anchor forward", all("cdr3_anchor" in row for row in clonotypes))
    with open(artifact(pipeline, "05-clonotype", "clonotype_summary.json")) as handle:
        clonotype_summary = json.load(handle)
    check(
        "D node 05 groups on CDR3 alone, as node 01 narrowed it to",
        clonotype_summary.get("clonotype_definition") == "cdr3_aa",
    )
    check("D the anchor counts are summarised", bool(clonotype_summary.get("cdr3_anchor_counts")))

    ranked = read_tsv(artifact(pipeline, "07-rank-and-export", "ranked_clonotypes.tsv"))
    check("D the ranked table is produced", len(ranked) > 0)
    check("D the ranked table carries the anchor", all("cdr3_anchor" in row for row in ranked))
    check(
        "D no ranked row claims a chain it cannot know",
        all(row.get("chain") in ("heavy", "unknown") for row in ranked),
        f"chains: {sorted({r.get('chain') for r in ranked})}",
    )

    # The planted clones are the point: the mode has to still find them.
    planted_cdr3s = {truth["clones"][name]["cdr3_aa"] for name in truth["planted"]}
    found = {row.get("cdr3_aa") for row in ranked} & planted_cdr3s
    check(
        "D the planted clones are recovered by motif extraction alone",
        len(found) >= len(planted_cdr3s) - 1,
        f"found {len(found)} of {len(planted_cdr3s)}: {sorted(found)}",
    )

    panel = read_csv_rows(artifact(pipeline, "07-rank-and-export", "panel.csv"))
    # A CDR3 segment has no framework and no variable domain. Exporting rows with empty vh and
    # vl would put this workflow's name on a panel workflow-039 cannot build from.
    check(
        "D no panel row is exported for a construct nobody can express",
        len(panel) == 0,
        f"got {len(panel)} rows",
    )
    with open(artifact(pipeline, "07-rank-and-export", "panel_summary.json")) as handle:
        panel_summary = json.load(handle)
    check(
        "D the withheld panel is explained, not just empty",
        "cdr3" in (panel_summary.get("panel_withheld_reason") or ""),
        f"got {panel_summary.get('panel_withheld_reason')!r}",
    )
    check("D no panel schema is claimed", not panel_summary.get("panel_schema"))

    with open(artifact(pipeline, "08-report", "report.html")) as handle:
        report = handle.read()
    check("D the report says no germline was consulted", "No germline database was" in report)
    check("D the report states the mode in its footer", "annotation mode" in report)
    check(
        "D the report does not offer a V gene column it cannot fill",
        "<th>V gene</th>" not in report,
    )
    check("D the report explains the withheld panel", "not an expressible construct" in report)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", default=None)
    parser.add_argument("--keep", action="store_true")
    parser.add_argument("--scenario", choices=["a", "b", "c", "d", "all"], default="all")
    args = parser.parse_args()

    work = args.work or tempfile.mkdtemp(prefix="wf041-e2e-")
    print(f"work dir: {work}")
    try:
        if args.scenario in ("a", "all"):
            scenario_a(os.path.join(work, "a"))
        if args.scenario in ("b", "all"):
            scenario_b(os.path.join(work, "b"))
        if args.scenario in ("c", "all"):
            scenario_c()
        if args.scenario in ("d", "all"):
            scenario_d(os.path.join(work, "d"))
    finally:
        if not args.keep and args.work is None:
            shutil.rmtree(work, ignore_errors=True)

    print()
    for failure in FAILED:
        print(f"FAIL: {failure}")
    print(f"\n{PASSED} checks passed, {len(FAILED)} failed")
    sys.exit(1 if FAILED else 0)


if __name__ == "__main__":
    main()
