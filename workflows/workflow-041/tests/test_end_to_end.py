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


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", default=None)
    parser.add_argument("--keep", action="store_true")
    parser.add_argument("--scenario", choices=["a", "b", "c", "all"], default="all")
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
