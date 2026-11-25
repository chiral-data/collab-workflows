#!/usr/bin/env python3
"""Judge a staged fixture run. Reads run.json and the tree beside it; runs nothing.

Why this is separate from the runner
------------------------------------
A verdict that can only be taken while the run happens cannot distinguish a changed
expectation from a changed result. This reads a tree on disk, so the same tree can be
re-judged after an expectation is edited and the difference is attributable.

Gate A, which this prints at the end
------------------------------------
  1. Zero FAIL. A known gap carries "status": "open" in fixtures.json, reports as GAP and
     does not fail.
  2. Every GAP is listed in tests/README.md's "Known gaps". An unlisted gap fails.
  3. Every check that passed is demonstrated non-vacuous, mechanically, on this run: the
     tree is copied, one edit a plausibly-wrong node would have produced is applied, and
     every passing check is re-run. A check no corruption breaks is VACUOUS and fails the
     gate. A claim that lives in no artifact is listed in NOT_IN_THE_TREE with what does
     falsify it instead.
  4. The run was in the image, through each node's own run.sh, with --network none. A host
     run is not Gate A whatever it reports, and says so.
  5. Every node the workflow declares was actually exercised. This item exists because
     without it items 1-4 can all be satisfied by a suite that runs two nodes of seven and
     prints "Gate A: yes" -- which is the §D4 defect at the level of the gate rather than
     of a check. An uncovered node FAILS the gate; it is not downgradeable to a gap,
     because a gap is a defect someone chose to live with and an unrun node is a claim
     nobody has tested.

Item 3 is the one that matters most here, and it is done rather than asserted. 040's
falsification pass found two defects in its own judge, which is the argument for it.

Usage:
  python3 -I tests/check_fixtures.py [<root>] [--no-falsify] [--verbose]
"""
import copy as copy_module
import csv
import glob
import io
import json
import os
import re
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
WF = os.path.dirname(HERE)

FAIL, GAP, PASS = "FAIL", "GAP", "pass"
RANK = {FAIL: 0, GAP: 1, PASS: 2}

NODE_06 = "06-rank"
NODE_07 = "07-report"

TOLERANCE = 1e-4


# --------------------------------------------------------------------------- the view

class View:
    """Everything a check may look at, and nothing it may do.

    A check gets this and a spec. It never re-runs a node and never reaches outside the
    case directory, so a check cannot accidentally become a second implementation of the
    thing it is judging.
    """

    def __init__(self, record):
        self.record = record
        self.expected = record.get("expected") or {}

    def node(self, name):
        for entry in self.record.get("nodes", []):
            if entry["node"] == name:
                return entry
        return None

    def path(self, node, filename):
        entry = self.node(node)
        if not entry:
            return None
        return os.path.join(entry["dir"], "outputs", filename)

    def text(self, node, filename):
        path = self.path(node, filename)
        if not path or not os.path.exists(path):
            return None
        with open(path, errors="replace") as handle:
            return handle.read()

    def rows(self, node, filename):
        text = self.text(node, filename)
        if text is None:
            return None
        return list(csv.DictReader(io.StringIO(text)))

    def header(self, node, filename):
        text = self.text(node, filename)
        if text is None:
            return None
        return next(csv.reader(io.StringIO(text)), [])

    def payload(self, node, filename):
        text = self.text(node, filename)
        if text is None:
            return None
        try:
            return json.loads(text)
        except ValueError:
            return None

    def log(self, node=None):
        entries = [self.node(node)] if node else self.record.get("nodes", [])
        return "\n".join((e.get("stdout") or "") + "\n" + (e.get("stderr") or "")
                         for e in entries if e)


def _missing(what):
    return FAIL, f"{what} is not in the tree, so nothing could be judged from it"


def close(left, right):
    return left is not None and right is not None and abs(left - right) < TOLERANCE


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


# --------------------------------------------------------------------------- the checks

def node_exited_as_expected(view, spec):
    """Zero, unless the case is a refusal case -- then the last node must be non-zero.

    A refusal case that passed because every node exited zero would be the §D5 defect from
    the other side: a guard nobody saw refuse.
    """
    nodes = view.record.get("nodes", [])
    if not nodes:
        return FAIL, "the case ran no node at all"
    if view.record.get("expect_nonzero"):
        last = nodes[-1]
        if last["rc"] == 0:
            return FAIL, (f"{last['node']} exited 0 and this case exists to show it "
                          f"refusing")
        return PASS, f"{last['node']} refused with rc={last['rc']}, as the case requires"
    bad = [f"{e['node']} rc={e['rc']}" for e in nodes if e["rc"] != 0]
    if bad:
        return FAIL, "non-zero exit: " + ", ".join(bad)
    return PASS, f"{len(nodes)} node(s) exited 0"


def every_declared_input_was_staged(view, spec):
    """Every name in a node's `inputs` resolved to a file, bar the ones pre-registered.

    This is the §D7 check and it costs nothing, because run_fixtures.py stages by reading
    the declaration -- so a declaration that matches nothing produces this finding instead
    of an empty directory and a green run. `models/*.pdb` was exactly that.
    """
    allowed = view.record.get("expect_unstaged") or {}
    problems = []
    for entry in view.record.get("nodes", []):
        wanted = set(allowed.get(entry["node"], []))
        surprise = [port for port in entry.get("unstaged", []) if port not in wanted]
        if surprise:
            problems.append(f"{entry['node']} declares {surprise} and nothing staged them")
        absent = sorted(wanted - set(entry.get("unstaged", [])))
        if absent:
            problems.append(
                f"{entry['node']}: {absent} was pre-registered as unstaged and it staged "
                f"after all, so the case no longer tests what it says it tests")
    if problems:
        return FAIL, "; ".join(problems)
    staged = sum(len(e.get("staged", [])) for e in view.record.get("nodes", []))
    return PASS, f"{staged} declared input(s) staged, {sum(len(v) for v in allowed.values())} absent by design"


def no_undeclared_output(view, spec):
    """Nothing in ./outputs/ that no declared glob covers.

    Silva copies the declaration, not the directory. An undeclared write passes when a node
    stands alone, because standing alone everything it writes is in its own outputs, and
    disappears on a real run.
    """
    problems = [f"{e['node']} wrote {e['undeclared']}"
                for e in view.record.get("nodes", []) if e.get("undeclared")]
    if problems:
        return FAIL, "; ".join(problems)
    produced = sum(len(e.get("produced", [])) for e in view.record.get("nodes", []))
    return PASS, f"{produced} artifact(s), all covered by a declared glob"


def rank_order_matches_policy(view, spec):
    """The order in the table against the order hand-written in make_metrics.py's PANEL.

    The expectation is a literal column of a table, not the output of a sort, so this
    cannot be satisfied by agreeing with a bug in main_sort_key (§D11).
    """
    rows = view.rows(NODE_06, "ranked_panel.csv")
    if rows is None:
        return _missing("ranked_panel.csv")
    actual = [row["clone_id"] for row in rows]
    wanted = view.expected.get("rank_order")
    if not wanted:
        return FAIL, "the case carries no hand-written rank_order to judge against"
    if actual != wanted:
        first = next((i for i, (a, b) in enumerate(zip(actual, wanted)) if a != b), 0)
        tiers = {d["below"]: d["tier"] for d in view.expected.get("tier_discriminators", [])}
        pinned = tiers.get(wanted[first], "an unidentified tier")
        return FAIL, (f"position {first + 1} is {actual[first]} and should be "
                      f"{wanted[first]}; that pair is separated only by {pinned}, so that "
                      f"is the tier of the policy to look at. full order: {actual}")
    return PASS, f"all {len(actual)} clone(s) in the hand-written order"


def unscorable_clones_sort_last(view, spec):
    """A failed clone keeps its row, loses its rank, and goes to the bottom."""
    rows = view.rows(NODE_06, "ranked_panel.csv")
    if rows is None:
        return _missing("ranked_panel.csv")
    failed = [i for i, row in enumerate(rows) if row.get("status") == "failed"]
    if not failed:
        return FAIL, "no clone in this case has status=failed, so nothing is tested here"
    tail = list(range(len(rows) - len(failed), len(rows)))
    if failed != tail:
        return FAIL, (f"failed clone(s) at positions {[i + 1 for i in failed]} of "
                      f"{len(rows)}; they must occupy the last {len(failed)}")
    ranked = [rows[i].get("rank") for i in failed]
    if any(value not in ("", None) for value in ranked):
        return FAIL, f"a failed clone carries a rank: {ranked}"
    return PASS, f"{len(failed)} failed clone(s) last, with no rank, and still in the table"


def shortlist_marks_without_truncating(view, spec):
    """top_n marks a shortlist; the README promises it drops nothing."""
    rows = view.rows(NODE_06, "ranked_panel.csv")
    if rows is None:
        return _missing("ranked_panel.csv")
    wanted = view.expected.get("shortlist") or []
    total = view.expected.get("n_clones")
    if len(rows) != total:
        return FAIL, (f"{len(rows)} row(s) for a panel of {total}: top_n="
                      f"{view.record.get('top_n')} truncated the table it was only "
                      f"supposed to mark")
    marked = [row["clone_id"] for row in rows if row.get("shortlist") == "yes"]
    if marked != wanted:
        return FAIL, f"shortlist is {marked}, hand-written expectation is {wanted}"
    return PASS, (f"{len(marked)} of {len(rows)} marked at top_n="
                  f"{view.record.get('top_n')}, and every row kept")


def panel_summary_counts_match_construction(view, spec):
    summary = view.payload(NODE_06, "panel_summary.json")
    if summary is None:
        return _missing("panel_summary.json")
    problems = []
    for key in ("n_clones", "n_scorable", "n_failed", "n_partial", "n_red_total",
                "n_amber_total", "n_proposals_total"):
        wanted = view.expected.get(key)
        if wanted is None:
            continue
        if summary.get(key) != wanted:
            problems.append(f"{key}={summary.get(key)}, hand-written {wanted}")
    if summary.get("shortlist") != (view.expected.get("shortlist") or []):
        problems.append(f"shortlist={summary.get('shortlist')}, "
                        f"hand-written {view.expected.get('shortlist')}")
    if problems:
        return FAIL, "; ".join(problems)
    return PASS, "every count in panel_summary.json matches the constructed panel"


def peptide_content_summary_matches_construction(view, spec):
    """Mean, min and max over the SCORABLE clones only.

    The failed clone is given a peptide content far from the rest on purpose, so including
    it moves the mean detectably. A summary that averaged every row would pass a check
    built from the same rows it averaged.
    """
    summary = view.payload(NODE_06, "panel_summary.json")
    if summary is None:
        return _missing("panel_summary.json")
    block = summary.get("peptide_content")
    if view.expected.get("peptide_content_is_null"):
        if block is not None:
            return FAIL, f"peptide_content is {block} and no clone has a score at all"
        return PASS, "peptide_content is null, as a panel with no humanness table requires"
    if not block:
        return FAIL, "peptide_content is absent or null and the panel has scores"
    problems = []
    for key, wanted_key in (("mean", "peptide_content_mean"),
                            ("min", "peptide_content_min"),
                            ("max", "peptide_content_max")):
        wanted = view.expected.get(wanted_key)
        if not close(number(block.get(key)), wanted):
            problems.append(f"{key}={block.get(key)}, hand-written {wanted}")
    if problems:
        return FAIL, "; ".join(problems) + " (a failed clone's score may have been included)"
    return PASS, f"mean/min/max agree with the constructed scorable set to {TOLERANCE}"


def clean_clones_matches_construction(view, spec):
    summary = view.payload(NODE_06, "panel_summary.json")
    if summary is None:
        return _missing("panel_summary.json")
    wanted = view.expected.get("clean_clones")
    if wanted is None:
        return FAIL, "the case carries no hand-written clean_clones list"
    if summary.get("clean_clones") != wanted:
        return FAIL, f"clean_clones={summary.get('clean_clones')}, hand-written {wanted}"
    return PASS, f"{len(wanted)} clone(s) with no flag and no exposed high liability"


def liability_total_is_the_recount_not_the_claim(view, spec):
    """Which of two numbers for one quantity reaches the user.

    Node 01 decides n_liabilities and writes it into annotations.csv. Node 06 declares the
    same column and fills it by recounting liabilities.csv. The fixture sets them in
    contradiction so the answer is recorded rather than assumed.
    """
    trap = (view.expected.get("traps") or {}).get("liability_count_disagreement")
    if not trap:
        return FAIL, "the case carries no liability-count trap to judge"
    rows = view.rows(NODE_06, "ranked_panel.csv")
    if rows is None:
        return _missing("ranked_panel.csv")
    row = next((r for r in rows if r["clone_id"] == trap["clone"]), None)
    if row is None:
        return FAIL, f"{trap['clone']} is not in the table"
    actual = number(row.get("n_liabilities"))
    if close(actual, float(trap["annotations_csv_claims"])):
        return FAIL, (f"{trap['clone']} reports {row.get('n_liabilities')}, which is node "
                      f"01's claim; liabilities.csv holds "
                      f"{trap['liabilities_csv_rows']} row(s) for it")
    if not close(actual, float(trap["expected_in_output"])):
        return FAIL, (f"{trap['clone']} reports {row.get('n_liabilities')} and is neither "
                      f"node 01's claim ({trap['annotations_csv_claims']}) nor the row "
                      f"count ({trap['liabilities_csv_rows']})")
    return PASS, (f"{trap['clone']} reports the {trap['expected_in_output']} hit rows, not "
                  f"node 01's claim of {trap['annotations_csv_claims']}")


def the_recount_disagreement_is_reported(view, spec):
    """And the user is told the two numbers disagreed.

    Preferring the recount is a defensible choice. Preferring it in silence is the defect:
    CLAUDE.md's rule is that where a fallback is unavoidable the path taken is recorded and
    said in the log, so an assumed answer never looks like a resolved one.
    """
    trap = (view.expected.get("traps") or {}).get("liability_count_disagreement")
    if not trap:
        return FAIL, "the case carries no liability-count trap to judge"
    log = view.log(NODE_06)
    if trap["clone"] in log and re.search(r"n_liabilities|liabilit", log, re.I) and (
            str(trap["annotations_csv_claims"]) in log):
        return PASS, "node 06 names the clone and both numbers in its log"
    return FAIL, (f"nothing in node 06's log mentions that annotations.csv claims "
                  f"{trap['annotations_csv_claims']} liabilities for {trap['clone']} "
                  f"while liabilities.csv holds {trap['liabilities_csv_rows']}. The "
                  f"recount silently wins.")


def explicit_flag_counts_decide_the_rank(view, spec):
    """When n_red and the colour columns disagree, the count is what ranks.

    Pre-registered before the run: clone_05's flag_psh_cdr_vicinity reads "red" and its
    n_red reads 0, and it has the panel's highest peptide content, so if the count wins it
    comes FIRST. It does.
    """
    rows = view.rows(NODE_06, "ranked_panel.csv")
    if rows is None:
        return _missing("ranked_panel.csv")
    wanted = view.expected.get("rank_order") or []
    actual = [row["clone_id"] for row in rows]
    if actual != wanted:
        return FAIL, f"order is {actual}, pre-registered {wanted}"
    top = rows[0]
    reds = [column for column, value in top.items()
            if column.startswith("flag_") and value == "red"]
    if not reds:
        return FAIL, ("the clone this case puts first carries no red flag column, so the "
                      "contradiction the case is built on is not in the tree")
    return PASS, (f"{top['clone_id']} ranks 1 of {len(rows)} with n_red_flags="
                  f"{top.get('n_red_flags')} while {reds} read red")


def the_colour_disagreement_is_reported(view, spec):
    """And the user is told. A red column on the top-ranked clone is worth one line."""
    log = view.log(NODE_06)
    if re.search(r"disagree|n_red|contradict", log, re.I):
        return PASS, "node 06 reports the disagreement between the counts and the colours"
    return FAIL, ("flags.csv says n_red=0 and flag_psh_cdr_vicinity=red for the same "
                  "clone, that clone is ranked first, and nothing in node 06's log "
                  "mentions it")


def flag_colours_counted_when_counts_absent(view, spec):
    """The fallback path, and it must reach the same order as the explicit one."""
    rows = view.rows(NODE_06, "ranked_panel.csv")
    if rows is None:
        return _missing("ranked_panel.csv")
    actual = [row["clone_id"] for row in rows]
    wanted = view.expected.get("rank_order") or []
    if actual != wanted:
        return FAIL, f"order is {actual}, hand-written {wanted}"
    counted = [(row["clone_id"], row.get("n_red_flags"), row.get("n_amber_flags"))
               for row in rows
               if number(row.get("n_red_flags")) or number(row.get("n_amber_flags"))]
    if not counted:
        return FAIL, ("no clone has a non-zero flag count, so the colours were not "
                      "counted at all")
    return PASS, (f"flag counts derived from the colour columns: {counted}; order matches "
                  f"the explicit-count run")


def receptor_type_falls_back_to_developability(view, spec):
    trap = (view.expected.get("traps") or {}).get("receptor_type_fallback")
    if not trap:
        return FAIL, "the case carries no receptor_type fallback to judge"
    rows = view.rows(NODE_06, "ranked_panel.csv")
    if rows is None:
        return _missing("ranked_panel.csv")
    row = next((r for r in rows if r["clone_id"] == trap["clone"]), None)
    if row is None:
        return FAIL, f"{trap['clone']} is not in the table"
    if row.get("receptor_type") != trap["expected_in_output"]:
        return FAIL, (f"{trap['clone']} reports receptor_type="
                      f"{row.get('receptor_type')!r}; annotations.csv has "
                      f"{trap['annotations_csv']!r} and developability.csv has "
                      f"{trap['developability_csv']!r}, so the documented fallback did "
                      f"not happen")
    return PASS, (f"{trap['clone']} has no receptor_type in annotations.csv and reports "
                  f"{trap['expected_in_output']} from developability.csv")


def proposals_counted_only_when_kept(view, spec):
    """Only verdict=kept rows count. A node counting every row inflates every clone."""
    rows = view.rows(NODE_06, "ranked_panel.csv")
    if rows is None:
        return _missing("ranked_panel.csv")
    wanted = view.expected.get("n_proposals") or {}
    problems = []
    for clone, count in wanted.items():
        row = next((r for r in rows if r["clone_id"] == clone), None)
        if row is None:
            problems.append(f"{clone} missing")
            continue
        if number(row.get("n_proposals")) != float(count):
            problems.append(f"{clone}={row.get('n_proposals')}, kept rows {count}")
    if problems:
        return FAIL, "; ".join(problems) + " (dropped proposals may have been counted)"
    mixed = [c for c, n in wanted.items() if n]
    if not mixed:
        return FAIL, "no clone in this case has a kept proposal, so nothing is tested"
    return PASS, f"n_proposals equals the kept-row count for all {len(wanted)} clone(s)"


def extra_columns_carried_through(view, spec):
    """A column upstream added and OUTPUT_FIELDS does not list must still reach the table."""
    header = view.header(NODE_06, "ranked_panel.csv")
    if header is None:
        return _missing("ranked_panel.csv")
    entry = view.node(NODE_06)
    source = os.path.join(entry["dir"], "inputs", "annotations.csv")
    if not os.path.exists(source):
        return FAIL, "annotations.csv was not staged, so nothing could be carried through"
    upstream = next(csv.reader(open(source)), [])
    carried = [name for name in upstream
               if name not in {"status", "reason"} and name in header]
    lost = [name for name in upstream
            if name not in {"status", "reason"} and name not in header]
    if lost:
        return FAIL, (f"annotations.csv column(s) {lost} do not reach ranked_panel.csv; a "
                      f"column added upstream would vanish from the only table a reader "
                      f"sees")
    return PASS, f"all {len(carried)} upstream column(s) present, including the extras"


def optional_inputs_absent_are_warned_not_fatal(view, spec):
    """Six of seven inputs optional: the run completes AND every absence is named.

    Completing is not enough on its own. A node that warned about nothing would be how a
    staging failure becomes a green run over an empty table.
    """
    log = view.log(NODE_06)
    wanted = view.expected.get("must_warn_about") or []
    if not wanted:
        return FAIL, "the case names no absent input to look for"
    silent = [name for name in wanted if name not in log]
    if silent:
        return FAIL, (f"absent without a word in the log: {silent}. Six of node 06's "
                      f"seven inputs are optional, so an unstaged one has to announce "
                      f"itself or it looks like an empty panel")
    if "WARNING" not in log:
        return FAIL, "the files are named but no line is marked WARNING"
    return PASS, f"all {len(wanted)} absent input(s) named in a WARNING line"


def every_clone_still_ranked(view, spec):
    rows = view.rows(NODE_06, "ranked_panel.csv")
    if rows is None:
        return _missing("ranked_panel.csv")
    wanted = view.expected.get("rank_order") or []
    actual = [row["clone_id"] for row in rows]
    if actual != wanted:
        return FAIL, f"table holds {actual}, hand-written {wanted}"
    unranked = [row["clone_id"] for row in rows if not row.get("rank")]
    if unranked:
        return FAIL, f"clone(s) with no rank although none failed: {unranked}"
    return PASS, f"all {len(rows)} clone(s) ranked with no metric table at all"


def empty_table_stops_with_a_reason(view, spec):
    """A header and no rows. The stop has to be an ERROR line that names the file.

    A silent stop is the defect class this whole suite exists for, so a non-zero exit on
    its own does not pass this.
    """
    entry = view.node(NODE_06)
    if entry is None:
        return FAIL, "node 06 did not run"
    if entry["rc"] == 0:
        return FAIL, "node 06 exited 0 on an annotations.csv with no rows"
    wanted = view.expected.get("expect_error") or ""
    log = view.log(NODE_06)
    if "ERROR" not in log:
        return FAIL, f"node 06 exited {entry['rc']} without an ERROR line"
    if wanted and wanted not in log:
        return FAIL, f"the ERROR line does not contain {wanted!r}; log says: " \
                     + " ".join(log.split())[:160]
    if view.text(NODE_06, "ranked_panel.csv") is not None:
        return FAIL, "it wrote ranked_panel.csv anyway, and an empty panel is " \
                     "indistinguishable from a panel whose clones all failed"
    return PASS, f"rc={entry['rc']}, an ERROR line naming the file, and no panel written"


def report_renders_all_flag_states(view, spec):
    """Green, amber and red must all appear, for a panel built to contain all three."""
    report = view.text(NODE_07, "report.html")
    if report is None:
        return _missing("report.html")
    found = {state: len(re.findall(r'"%s"' % state, report))
             for state in ("green", "amber", "red")}
    absent = [state for state, count in found.items() if count == 0]
    if absent:
        return FAIL, (f"the panel carries green, amber and red and the report never "
                      f"renders {absent}; counts {found}")
    return PASS, f"all three flag states rendered: {found}"


def report_carries_the_caveats(view, spec):
    """Both of them, above the table. A report that omits one is the costliest defect here.

    The strings are matched, not merely counted: the TAP-style caveat and the
    humanness-is-not-immunogenicity caveat are different claims and a report could carry
    one twice and the other never.
    """
    report = view.text(NODE_07, "report.html")
    if report is None:
        return _missing("report.html")
    # Matched as the report states them, not as node 06 states them in panel_summary.json.
    # The first version of this check looked for "TAP-style risk indicators", which is the
    # summary's wording and is rendered further down the page -- so it reported a defect
    # where the report was in fact correct. A check that fails for the wrong reason is
    # worth little more than one that passes for the wrong reason (§D4).
    wanted = {
        "risk indicators, not predictions": "the flags are indicators, not predictions",
        "not immunogenicity": "humanness is a proxy and no epitope prediction is done",
        "calibration offset": "the exposure reference deviates from TAP's",
        "Structures are predictions": "every structure-derived metric is modelled",
    }
    absent = [phrase for phrase in wanted if phrase not in report]
    if absent:
        return FAIL, "the report never says: " + "; ".join(
            f"{phrase!r} ({wanted[phrase]})" for phrase in absent)
    table = report.find("<table")
    positions = {phrase: report.find(phrase) for phrase in wanted}
    if table != -1:
        late = [phrase for phrase, at in positions.items() if at > table]
        if late:
            return FAIL, (f"caveat(s) {late} appear after the first table; the README says "
                          f"above it, because a caveat below the numbers is read after the "
                          f"decision")
    # And node 06's own caveat has to reach the page somewhere, since it is the one that
    # travels with the numbers in panel_summary.json.
    summary = view.payload(NODE_06, "panel_summary.json") or {}
    carried = (summary.get("caveat") or "").split(".")[0].strip()
    if carried and carried not in report:
        return FAIL, (f"panel_summary.json's own caveat does not reach the page: "
                      f"{carried[:90]!r}")
    return PASS, (f"all {len(wanted)} caveat(s) above the first table, and node 06's "
                  f"travels with the numbers")


def report_shows_model_error_beside_structural_metrics(view, spec):
    """A PSH next to no error figure reads as a measurement rather than a prediction."""
    report = view.text(NODE_07, "report.html")
    if report is None:
        return _missing("report.html")
    if "cdrh3_mean_error_angstrom" not in report:
        return FAIL, ("the report carries structure-derived metrics and never mentions "
                      "cdrh3_mean_error_angstrom, so a PSH reads as measured rather than "
                      "modelled")
    rows = view.rows(NODE_06, "ranked_panel.csv")
    errors = sorted({row.get("cdrh3_mean_error_angstrom") for row in (rows or [])
                     if row.get("cdrh3_mean_error_angstrom")})
    carried = [value for value in errors if value in report]
    if not carried:
        return FAIL, (f"the column name is present but none of the panel's error values "
                      f"{errors} reaches the page")
    return PASS, f"per-clone CDR-H3 error carried into the report: {carried}"


def report_states_which_model_state(view, spec):
    """Four causes of an empty viewer, four distinct notes.

    The guard this replaces required the models glob to be non-empty BEFORE warning, so it
    could only fire in the harmless case and stayed silent in the one that mattered.
    """
    report = view.text(NODE_07, "report.html")
    if report is None:
        return _missing("report.html")
    wanted = view.expected.get("expected_structures_state")
    if not wanted:
        return FAIL, "the case pre-registers no expected structures state"
    match = re.search(r'"structuresState":\s*"([a-z-]+)"', report)
    if not match:
        return FAIL, "the report carries no structuresState at all"
    if match.group(1) != wanted:
        return FAIL, (f"report says structuresState={match.group(1)!r} for a run staged "
                      f"as {view.record.get('models')!r}, which is {wanted!r}")
    note = re.search(r'"structuresNote":\s*"([^"]*)"', report)
    if wanted == "ok":
        # The three empty-viewer states owe the reader an explanation. `ok` does not: a
        # note here would be a sentence under a working viewer. What `ok` owes is the
        # structures themselves.
        # Counted as ATOM records in the page rather than by the key node 07 happens to
        # store them under, so renaming that key cannot quietly satisfy this.
        embedded = len(re.findall(r"ATOM\s+\d+\s+\w+", report))
        if not embedded:
            return FAIL, ("structuresState is ok and the page carries no ATOM record at "
                          "all, which is the one combination the state cannot mean")
        said = re.search(r"Models: ok \((\d+) staged, (\d+) embedded\)", view.log(NODE_07))
        if said and said.group(2) == "0":
            return FAIL, ("structuresState is ok and node 07's own log says 0 embedded")
        if note and note.group(1).strip():
            return FAIL, (f"structuresState is ok and the page still carries an "
                          f"empty-viewer note: {note.group(1)[:80]!r}")
    elif not note or not note.group(1).strip():
        return FAIL, (f"state {wanted!r} leaves the viewer empty and the page carries no "
                      f"note saying why, which is the one sentence that distinguishes it "
                      f"from the other two empty states")
    log = view.log(NODE_07)
    if f"Models: {wanted}" not in log:
        return FAIL, (f"the page says {wanted!r} and node 07's log does not, so the two "
                      f"could drift")
    said = note.group(1)[:70] if note and note.group(1).strip() else "no note, correctly"
    return PASS, f"{wanted!r} on the page and in the log: {said}"


def every_node_produced_its_declared_outputs(view, spec):
    """Each node wrote every output its own job.toml declares.

    Read against the declaration the runner recorded, not a list kept here. A node that
    writes six of seven declared outputs passes every check downstream of the six.
    """
    problems, totals = [], []
    for entry in view.record.get("nodes", []):
        declared = entry.get("declared_outputs") or []
        # Globbed off disk, not taken from the record's `produced` list. The first version
        # of this check read the record, which is why falsification called it VACUOUS: no
        # corruption of the tree could reach it, so it asserted that the runner agreed
        # with itself. A check that cannot see the artifact it is about is not about it.
        outputs = os.path.join(entry["dir"], "outputs")
        present = []
        for port in declared:
            hits = glob.glob(os.path.join(outputs, port))
            if hits:
                present.append(port)
        missing = [port for port in declared if port not in present]
        if missing:
            problems.append(f"{entry['node']} declares {missing} and they are not on disk")
        totals.append(f"{entry['node']}:{len(present)}/{len(declared)}")
    if problems:
        return FAIL, "; ".join(problems)
    return PASS, f"every declared output written ({', '.join(totals)})"


def annotation_covers_every_seeded_clone(view, spec):
    """Every clone in the seeded panel comes out of node 01 with a row.

    The panel is read here independently of node 01 -- its own parser, its own idea of
    which column is which -- because asking node 01 whether it read the panel correctly
    through node 01's reader answers nothing (D11).
    """
    entry = view.node("01-annotate")
    if not entry:
        return FAIL, "node 01 did not run in this case"
    seeded = entry.get("seeded") or []
    if not seeded:
        return FAIL, "no panel was seeded, so there is nothing to cover"
    panel = os.path.join(entry["dir"], "inputs", os.path.basename(seeded[0]))
    if not os.path.exists(panel):
        return FAIL, f"the seeded panel is not in the tree at {panel}"
    with open(panel, newline="") as handle:
        rows = list(csv.DictReader(handle))
    wanted = [row[next(k for k in row if k.strip().lower() == "clone_id")].strip()
              for row in rows]
    produced = view.rows("01-annotate", "annotations.csv")
    if produced is None:
        return _missing("annotations.csv")
    got = [row["clone_id"] for row in produced]
    if sorted(got) != sorted(wanted):
        return FAIL, (f"panel holds {wanted} and annotations.csv holds {got}")
    failed = [row["clone_id"] for row in produced if row.get("status") == "failed"]
    if failed:
        return FAIL, (f"clone(s) {failed} failed annotation: "
                      + "; ".join(r.get("reason", "") for r in produced
                                  if r["clone_id"] in failed)[:160])
    return PASS, f"all {len(wanted)} seeded clone(s) annotated: {got}"


def the_chain_is_joined_on_clone_id_end_to_end(view, spec):
    """The same clone ids survive every node, and the report covers them.

    Seven nodes join on clone_id. A node that silently renamed, dropped or re-cased one
    would lose that clone from the only table a reader sees, and every per-node check
    would still pass.
    """
    start = view.rows("01-annotate", "annotations.csv")
    if start is None:
        return _missing("annotations.csv")
    expected = sorted(row["clone_id"] for row in start)
    tables = [
        ("02-model-fv", "model_summary.csv"),
        ("03-developability", "developability.csv"),
        ("04-humanness", "humanness.csv"),
        ("06-rank", "ranked_panel.csv"),
    ]
    problems = []
    for node, filename in tables:
        rows = view.rows(node, filename)
        if rows is None:
            problems.append(f"{node}/{filename} is not in the tree")
            continue
        got = sorted(row["clone_id"] for row in rows if row.get("clone_id"))
        if got != expected:
            problems.append(f"{node}/{filename} has {got}, node 01 had {expected}")
    report = view.text("07-report", "report.html")
    if report is None:
        problems.append("report.html is not in the tree")
    else:
        absent = [clone for clone in expected if clone not in report]
        if absent:
            problems.append(f"report.html never mentions {absent}")
    if problems:
        return FAIL, "; ".join(problems)
    return PASS, (f"{len(expected)} clone(s) carried through all seven nodes and into the "
                  f"report: {expected}")


def no_node_reached_the_network(view, spec):
    """Every node ran with --network none, and the runner recorded that per node.

    Asserted from the record rather than from a claim in a document: three files in this
    workflow described an offline boundary before anything enforced one.
    """
    nodes = view.record.get("nodes", [])
    if not nodes:
        return FAIL, "the case ran no node"
    off_host = [e["node"] for e in nodes if e.get("ran_in") != "image"]
    if off_host:
        return FAIL, (f"node(s) {off_host} did not run in the image, so no network claim "
                      f"can be made about them")
    open_net = [f"{e['node']}={e.get('network')}" for e in nodes
                if e.get("network") != "none"]
    if open_net:
        return FAIL, f"node(s) ran with network access: {open_net}"
    entrypoints = {e.get("entrypoint") for e in nodes}
    if entrypoints != {"run.sh"}:
        return FAIL, (f"nodes entered through {sorted(entrypoints)} rather than their own "
                      f"run.sh, which is what Silva invokes")
    return PASS, (f"all {len(nodes)} node(s) in the image through run.sh with "
                  f"--network none")

def the_scan_proposed_for_every_clone_it_was_given(view, spec):
    """Node 05 scanned the clones it was handed, rather than failing all of them quietly.

    This check exists because node 05 raised ValueError on 100% of clones for its entire
    history -- it passed AbLang2 a joined "VH|VL" string where the paired model takes a
    [heavy, light] pair -- and still exited 0, still wrote every declared output, and still
    recorded `n_proposals: 0` in a manifest nobody read. Gate A passed over it: the node was
    "exercised", its outputs were present, and no check asked whether the one thing it exists
    to do had happened. Accounting alone is not enough here, so this also requires that the
    clones were actually scanned.
    """
    text = view.text("05-mutate-scan", "scan_manifest.json")
    if text is None:
        return FAIL, "node 05 wrote no scan_manifest.json"
    manifest = json.loads(text)
    if not manifest.get("enabled", False):
        return PASS, "the scan was disabled for this case, and said so"
    settings = manifest.get("settings") or {}
    given = settings.get("n_clones")
    scanned = manifest.get("n_clones_scanned")
    failures = manifest.get("failures") or []
    if given is None or scanned is None:
        return FAIL, "the manifest does not say how many clones were given or scanned"
    if scanned + len(failures) != given:
        return FAIL, (f"{given} clone(s) given but {scanned} scanned and {len(failures)} "
                      f"failed, so {given - scanned - len(failures)} went unaccounted for")
    if failures:
        named = ", ".join(f"{f.get('clone_id')}: {f.get('reason')}" for f in failures[:3])
        return FAIL, f"{len(failures)} of {given} clone(s) could not be scanned -- {named}"
    if scanned == 0:
        return FAIL, (f"no clone was scanned and none was reported as a failure, so the "
                      f"node reported success for doing nothing")
    return PASS, (f"{scanned} of {given} clone(s) scanned, "
                  f"{manifest.get('n_proposals')} proposal(s), 0 unexplained")


def every_proposal_names_the_residue_the_annotation_carries(view, spec):
    """Each proposal's wild_type is the residue node 01 annotated at that numbered position.

    The row-to-residue map is the whole correctness of this node: AbLang2 scores the string it
    formats internally ("<VH>|<VL>"), which is four characters longer than the "VH|VL" node 05
    used to assume, so its offsets were wrong by one in VH and by three in VL. That defect
    could not fail loudly -- the rows exist and the probabilities are real -- it would simply
    have proposed mutations at the wrong residues. Joined here on the IMGT number rather than
    on any index, so this check shares no arithmetic with the node it judges.
    """
    rows = view.rows("05-mutate-scan", "proposals.csv")
    if rows is None:
        return FAIL, "node 05 wrote no proposals.csv"
    scan = view.text("05-mutate-scan", "scan_manifest.json")
    if scan and not (json.loads(scan).get("enabled", False)):
        return PASS, "the scan was disabled for this case, and said so"
    if not rows:
        return FAIL, ("proposals.csv is empty, so there is nothing to check the row-to-residue "
                      "mapping against")
    text = view.text("01-annotate", "annotations.json")
    if text is None:
        return FAIL, "node 01 wrote no annotations.json, so no residue is available to join to"
    raw = (json.loads(text) or {}).get("clones")
    clones = {c["clone_id"]: c for c in raw} if isinstance(raw, list) else dict(raw or {})
    wrong, unjoined = [], []
    for row in rows:
        chain = ((clones.get(row["clone_id"]) or {}).get("chains") or {}).get(row["chain"])
        residues = (chain or {}).get("residues") or []
        hit = [r for r in residues
               if f"{r.get('position', '')}{r.get('insertion', '') or ''}" == row["position"]]
        if not hit:
            unjoined.append(f"{row['clone_id']}/{row['chain']}/{row['position']}")
        elif hit[0].get("aa") != row["wild_type"]:
            wrong.append(f"{row['clone_id']}/{row['chain']}/{row['position']} proposal says "
                         f"{row['wild_type']}, annotation says {hit[0].get('aa')}")
    if unjoined:
        return FAIL, (f"{len(unjoined)} proposal(s) name a position absent from the "
                      f"annotation: {unjoined[:3]}")
    if wrong:
        return FAIL, (f"{len(wrong)} proposal(s) name the wrong residue, so the row-to-residue "
                      f"mapping is off: {wrong[:3]}")
    return PASS, (f"all {len(rows)} proposal(s) name the residue the annotation carries at "
                  f"that IMGT number")


CHECKS = {
    "every_node_produced_its_declared_outputs": every_node_produced_its_declared_outputs,
    "annotation_covers_every_seeded_clone": annotation_covers_every_seeded_clone,
    "the_chain_is_joined_on_clone_id_end_to_end": the_chain_is_joined_on_clone_id_end_to_end,
    "no_node_reached_the_network": no_node_reached_the_network,
    "the_scan_proposed_for_every_clone_it_was_given":
        the_scan_proposed_for_every_clone_it_was_given,
    "every_proposal_names_the_residue_the_annotation_carries":
        every_proposal_names_the_residue_the_annotation_carries,
    "node_exited_as_expected": node_exited_as_expected,
    "every_declared_input_was_staged": every_declared_input_was_staged,
    "no_undeclared_output": no_undeclared_output,
    "rank_order_matches_policy": rank_order_matches_policy,
    "unscorable_clones_sort_last": unscorable_clones_sort_last,
    "shortlist_marks_without_truncating": shortlist_marks_without_truncating,
    "panel_summary_counts_match_construction": panel_summary_counts_match_construction,
    "peptide_content_summary_matches_construction": peptide_content_summary_matches_construction,
    "clean_clones_matches_construction": clean_clones_matches_construction,
    "liability_total_is_the_recount_not_the_claim": liability_total_is_the_recount_not_the_claim,
    "the_recount_disagreement_is_reported": the_recount_disagreement_is_reported,
    "explicit_flag_counts_decide_the_rank": explicit_flag_counts_decide_the_rank,
    "the_colour_disagreement_is_reported": the_colour_disagreement_is_reported,
    "flag_colours_counted_when_counts_absent": flag_colours_counted_when_counts_absent,
    "receptor_type_falls_back_to_developability": receptor_type_falls_back_to_developability,
    "proposals_counted_only_when_kept": proposals_counted_only_when_kept,
    "extra_columns_carried_through": extra_columns_carried_through,
    "optional_inputs_absent_are_warned_not_fatal": optional_inputs_absent_are_warned_not_fatal,
    "every_clone_still_ranked": every_clone_still_ranked,
    "empty_table_stops_with_a_reason": empty_table_stops_with_a_reason,
    "report_renders_all_flag_states": report_renders_all_flag_states,
    "report_carries_the_caveats": report_carries_the_caveats,
    "report_shows_model_error_beside_structural_metrics":
        report_shows_model_error_beside_structural_metrics,
    "report_states_which_model_state": report_states_which_model_state,
}


# --------------------------------------------------------------------------- corruptions
#
# Gate A item 3, done rather than asserted. Each entry is one edit a plausibly-wrong node
# would have produced, and falsify() requires every passing check to be broken by at least
# one of them. A check no corruption breaks is VACUOUS.
#
# Order matters: falsify() stops at the first corruption that flips a check, so a precise
# corruption must come before a blunt one, or a check gets credited to the blunt one and
# the record says nothing about why it passed. Deletions come last for that reason.

def _out(shadow, node, filename):
    for entry in shadow["nodes"]:
        if entry["node"] == node:
            path = os.path.join(entry["dir"], "outputs", filename)
            return path if os.path.exists(path) else None
    return None


def _edit_csv(path, mutate):
    with open(path, newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader, [])
        rows = [dict(zip(header, line)) for line in reader]
    header, rows = mutate(header, rows)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _edit_json(path, mutate):
    payload = json.load(open(path))
    mutate(payload)
    json.dump(payload, open(path, "w"), indent=2)


def _edit_text(path, mutate):
    text = open(path, errors="replace").read()
    open(path, "w").write(mutate(text))


def x_lexical_rank_order(copy, shadow):
    """A ranking that sorts on clone_id -- the order the policy has to beat."""
    path = _out(shadow, NODE_06, "ranked_panel.csv")
    if not path:
        return None

    def mutate(header, rows):
        rows.sort(key=lambda row: row["clone_id"])
        for position, row in enumerate(rows, start=1):
            if row.get("status") != "failed":
                row["rank"] = position
        return header, rows
    _edit_csv(path, mutate)
    return "ranked_panel.csv re-sorted on clone_id, ignoring the policy"


def x_unscorable_first(copy, shadow):
    """A failed clone at the top with a rank -- the one place nothing may be ranked."""
    path = _out(shadow, NODE_06, "ranked_panel.csv")
    if not path:
        return None
    moved = [False]

    def mutate(header, rows):
        failed = [row for row in rows if row.get("status") == "failed"]
        rest = [row for row in rows if row.get("status") != "failed"]
        if not failed:
            return header, rows
        moved[0] = True
        for index, row in enumerate(failed, start=1):
            row["rank"] = index
        return header, failed + rest
    _edit_csv(path, mutate)
    return "failed clone moved to the top and given a rank" if moved[0] else None


def x_truncate_to_shortlist(copy, shadow):
    """top_n truncating the table instead of marking it."""
    path = _out(shadow, NODE_06, "ranked_panel.csv")
    if not path:
        return None
    dropped = [0]

    def mutate(header, rows):
        keep = [row for row in rows if row.get("shortlist") == "yes"]
        dropped[0] = len(rows) - len(keep)
        return header, keep or rows
    _edit_csv(path, mutate)
    return f"{dropped[0]} non-shortlisted row(s) dropped" if dropped[0] else None


def x_use_the_claimed_liability_count(copy, shadow):
    """Node 06 trusting node 01's n_liabilities instead of recounting."""
    path = _out(shadow, NODE_06, "ranked_panel.csv")
    trap = ((shadow.get("expected") or {}).get("traps") or {}).get(
        "liability_count_disagreement")
    if not path or not trap:
        return None

    def mutate(header, rows):
        for row in rows:
            if row["clone_id"] == trap["clone"]:
                row["n_liabilities"] = trap["annotations_csv_claims"]
        return header, rows
    _edit_csv(path, mutate)
    return (f"{trap['clone']} given node 01's claim of "
            f"{trap['annotations_csv_claims']} liabilities")


def x_blank_receptor_type(copy, shadow):
    """The documented fallback not happening."""
    path = _out(shadow, NODE_06, "ranked_panel.csv")
    trap = ((shadow.get("expected") or {}).get("traps") or {}).get("receptor_type_fallback")
    if not path or not trap:
        return None

    def mutate(header, rows):
        for row in rows:
            if row["clone_id"] == trap["clone"]:
                row["receptor_type"] = ""
        return header, rows
    _edit_csv(path, mutate)
    return f"{trap['clone']}'s receptor_type blanked, as if the fallback never ran"


def x_count_dropped_proposals(copy, shadow):
    """Counting every proposal row rather than only the kept ones."""
    path = _out(shadow, NODE_06, "ranked_panel.csv")
    if not path:
        return None
    bumped = [0]

    def mutate(header, rows):
        for row in rows:
            current = number(row.get("n_proposals"))
            if current is not None:
                row["n_proposals"] = int(current) + 1
                bumped[0] += 1
        return header, rows
    _edit_csv(path, mutate)
    return f"n_proposals inflated by one on {bumped[0]} row(s)" if bumped[0] else None


def x_drop_extra_columns(copy, shadow):
    """A column added upstream and not in OUTPUT_FIELDS vanishing from the only table."""
    path = _out(shadow, NODE_06, "ranked_panel.csv")
    if not path:
        return None
    lost = []

    def mutate(header, rows):
        keep = [name for name in header
                if name not in ("cdrh1", "cdrh2", "n_cdr_liabilities", "vh_v_identity",
                                "vl_v_identity", "vh_chain_type", "vl_chain_type",
                                "vh_length", "vl_length", "cdrl1", "cdrl2", "cdrl3")]
        lost.extend(name for name in header if name not in keep)
        return keep, rows
    _edit_csv(path, mutate)
    return f"carried-through column(s) {lost} removed" if lost else None


def x_scramble_summary_counts(copy, shadow):
    path = _out(shadow, NODE_06, "panel_summary.json")
    if not path:
        return None
    _edit_json(path, lambda payload: payload.update(
        {"n_scorable": (payload.get("n_scorable") or 0) + 1}))
    return "panel_summary.json n_scorable raised by one"


def x_shift_peptide_mean(copy, shadow):
    path = _out(shadow, NODE_06, "panel_summary.json")
    if not path:
        return None
    moved = [False]

    def mutate(payload):
        block = payload.get("peptide_content")
        if isinstance(block, dict) and block.get("mean") is not None:
            block["mean"] = round(block["mean"] + 0.05, 4)
            moved[0] = True
    _edit_json(path, mutate)
    return "peptide_content.mean shifted by 0.05" if moved[0] else None


def x_null_peptide_content(copy, shadow):
    """The summary claiming no clone has a humanness score when they all do."""
    path = _out(shadow, NODE_06, "panel_summary.json")
    if not path:
        return None
    had = [False]

    def mutate(payload):
        had[0] = payload.get("peptide_content") is not None
        payload["peptide_content"] = None
    _edit_json(path, mutate)
    return "peptide_content nulled" if had[0] else None


def x_empty_clean_clones(copy, shadow):
    path = _out(shadow, NODE_06, "panel_summary.json")
    if not path:
        return None
    had = [False]

    def mutate(payload):
        had[0] = bool(payload.get("clean_clones"))
        payload["clean_clones"] = []
    _edit_json(path, mutate)
    return "clean_clones emptied" if had[0] else None


def x_unshortlist_the_summary(copy, shadow):
    path = _out(shadow, NODE_06, "panel_summary.json")
    if not path:
        return None
    had = [False]

    def mutate(payload):
        had[0] = bool(payload.get("shortlist"))
        payload["shortlist"] = []
    _edit_json(path, mutate)
    return "panel_summary.json shortlist emptied" if had[0] else None


def x_greenwash_report(copy, shadow):
    """Every flag rendered green -- the failure mode a reader cannot see."""
    path = _out(shadow, NODE_07, "report.html")
    if not path:
        return None
    _edit_text(path, lambda text: text.replace('"red"', '"green"').replace(
        '"amber"', '"green"'))
    return "every red and amber flag in the report rewritten as green"


def x_strip_caveats(copy, shadow):
    path = _out(shadow, NODE_07, "report.html")
    if not path:
        return None

    def mutate(text):
        for phrase in ("TAP-style risk indicators", "not immunogenicity",
                       "calibration offset"):
            text = text.replace(phrase, "")
        return text
    _edit_text(path, mutate)
    return "all three caveat phrases removed from the report"


def x_move_caveats_below_the_table(copy, shadow):
    """A caveat under the numbers is read after the decision."""
    path = _out(shadow, NODE_07, "report.html")
    if not path:
        return None
    moved = [False]

    def mutate(text):
        at = text.find("<table")
        if at == -1:
            return text
        moved[0] = True
        return text[:at] + "<table" + text[at + len("<table"):].replace(
            "</body>", "TAP-style risk indicators not immunogenicity calibration offset"
                       "</body>", 1).replace("TAP-style risk indicators", "", 1)
    _edit_text(path, mutate)
    return "a caveat pushed below the first table" if moved[0] else None


def x_strip_model_error(copy, shadow):
    path = _out(shadow, NODE_07, "report.html")
    if not path:
        return None
    _edit_text(path, lambda text: text.replace("cdrh3_mean_error_angstrom", "unavailable"))
    return "the per-clone CDR-H3 error removed from the report"


def x_claim_models_ok(copy, shadow):
    """One sentence that fits all four empty-viewer causes -- the defect just fixed."""
    path = _out(shadow, NODE_07, "report.html")
    if not path:
        return None
    _edit_text(path, lambda text: re.sub(r'"structuresState":\s*"[a-z-]+"',
                                         '"structuresState": "ok"', text))
    return "report.html claims structuresState=ok whatever was staged"


def x_blank_structures_note(copy, shadow):
    path = _out(shadow, NODE_07, "report.html")
    if not path:
        return None
    _edit_text(path, lambda text: re.sub(r'"structuresNote":\s*"[^"]*"',
                                         '"structuresNote": ""', text))
    return "the note explaining the model state blanked"


def x_drop_a_clone_from_annotations(copy, shadow):
    """Node 01 losing a clone the panel contained -- silently, as a row that is not there."""
    path = _out(shadow, "01-annotate", "annotations.csv")
    if not path:
        return None
    dropped = [None]

    def mutate(header, rows):
        if len(rows) < 2:
            return header, rows
        dropped[0] = rows[-1].get("clone_id")
        return header, rows[:-1]
    _edit_csv(path, mutate)
    return f"{dropped[0]} dropped from annotations.csv" if dropped[0] else None


def x_fail_a_clone_in_annotations(copy, shadow):
    """A clone the panel contained, annotated and marked failed."""
    path = _out(shadow, "01-annotate", "annotations.csv")
    if not path:
        return None
    hit = [None]

    def mutate(header, rows):
        if not rows:
            return header, rows
        rows[0]["status"] = "failed"
        rows[0]["reason"] = "synthetic corruption"
        hit[0] = rows[0].get("clone_id")
        return header, rows
    _edit_csv(path, mutate)
    return f"{hit[0]} marked failed in annotations.csv" if hit[0] else None


def x_claim_a_host_run(copy, shadow):
    """The run reporting that a node ran on the host after all."""
    changed = [e["node"] for e in shadow["nodes"] if e.get("ran_in") == "image"]
    for entry in shadow["nodes"]:
        entry["ran_in"] = "host"
    return f"ran_in forced to host on {changed}" if changed else None


def x_open_the_network(copy, shadow):
    """A node given network access, which the offline claim must not survive."""
    changed = [e["node"] for e in shadow["nodes"] if e.get("network") == "none"]
    for entry in shadow["nodes"]:
        entry["network"] = "bridge"
    return f"network opened on {changed}" if changed else None


def x_bypass_run_sh(copy, shadow):
    """Entering the node by script.py, which is not what Silva invokes."""
    changed = [e["node"] for e in shadow["nodes"] if e.get("entrypoint") == "run.sh"]
    for entry in shadow["nodes"]:
        entry["entrypoint"] = "script.py"
    return f"entrypoint forced to script.py on {changed}" if changed else None


def x_delete_a_declared_output(copy, shadow):
    """One declared artifact missing from disk, with the record still claiming it."""
    for entry in shadow["nodes"]:
        for port in entry.get("declared_outputs") or []:
            for hit in sorted(glob.glob(os.path.join(entry["dir"], "outputs", port))):
                if os.path.isfile(hit):
                    os.remove(hit)
                    return (f"{entry['node']} declared output "
                            f"{os.path.basename(hit)} deleted from disk")
    return None


def x_fail_every_clone_in_the_scan(copy, shadow):
    """The scan reports that nothing was scanned -- node 05's actual behaviour until now."""
    for entry in shadow["nodes"]:
        if not entry["node"].startswith("05"):
            continue
        path = os.path.join(entry["dir"], "outputs", "scan_manifest.json")
        if not os.path.exists(path):
            return None
        with open(path) as handle:
            manifest = json.load(handle)
        given = (manifest.get("settings") or {}).get("n_clones") or 0
        manifest["n_clones_scanned"] = 0
        manifest["n_proposals"] = 0
        manifest["failures"] = [
            {"clone_id": f"clone_{i}", "reason": "ValueError: not enough values to unpack"}
            for i in range(given)
        ]
        with open(path, "w") as handle:
            json.dump(manifest, handle)
        return "scan_manifest.json reports 0 clones scanned and every clone failed"
    return None


def x_rewrite_a_proposal_wild_type(copy, shadow):
    """One proposal names a residue the annotation does not carry -- a shifted row offset."""
    for entry in shadow["nodes"]:
        if not entry["node"].startswith("05"):
            continue
        path = os.path.join(entry["dir"], "outputs", "proposals.csv")
        if not os.path.exists(path):
            return None
        with open(path) as handle:
            rows = list(csv.DictReader(handle))
        if not rows:
            return None
        was = rows[0]["wild_type"]
        rows[0]["wild_type"] = "W" if was != "W" else "G"
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        return (f"proposals.csv row 1 wild_type changed from {was} to "
                f"{rows[0]['wild_type']}")
    return None


def x_blank_the_node_logs(copy, shadow):
    """A node that did its work and said nothing about it."""
    for entry in shadow["nodes"]:
        entry["stdout"], entry["stderr"] = "", ""
    return "every node's stdout and stderr emptied"


def x_claim_exit_zero(copy, shadow):
    changed = [entry["node"] for entry in shadow["nodes"] if entry["rc"] != 0]
    for entry in shadow["nodes"]:
        entry["rc"] = 0
    return f"rc forced to 0 on {changed}" if changed else None


def x_claim_exit_one(copy, shadow):
    changed = [entry["node"] for entry in shadow["nodes"] if entry["rc"] == 0]
    for entry in shadow["nodes"]:
        entry["rc"] = 1
    return f"rc forced to 1 on {changed}" if changed else None


def x_claim_everything_staged(copy, shadow):
    """An absence the case was built on, reported as having staged after all."""
    had = [entry["node"] for entry in shadow["nodes"] if entry.get("unstaged")]
    for entry in shadow["nodes"]:
        entry["unstaged"] = []
    return f"unstaged cleared on {had}" if had else None


def x_claim_nothing_staged(copy, shadow):
    """The §D7 failure itself: a declaration that resolved to nothing."""
    for entry in shadow["nodes"]:
        entry["unstaged"] = sorted(set(entry.get("unstaged", []))
                                   | set(entry.get("staged", [])))
        entry["staged"] = []
    return "every declared input reported unstaged"


def x_claim_an_undeclared_write(copy, shadow):
    for entry in shadow["nodes"]:
        entry["undeclared"] = ["a_file_no_glob_covers.json"]
    return "an undeclared write recorded against every node"


def x_delete_ranked_panel(copy, shadow):
    path = _out(shadow, NODE_06, "ranked_panel.csv")
    if not path:
        return None
    os.remove(path)
    return "ranked_panel.csv deleted"


def x_delete_panel_summary(copy, shadow):
    path = _out(shadow, NODE_06, "panel_summary.json")
    if not path:
        return None
    os.remove(path)
    return "panel_summary.json deleted"


def x_delete_report(copy, shadow):
    path = _out(shadow, NODE_07, "report.html")
    if not path:
        return None
    os.remove(path)
    return "report.html deleted"


CORRUPTIONS = [
    # value-level, right file, precise reason
    ("lexical-rank-order", x_lexical_rank_order),
    ("unscorable-first", x_unscorable_first),
    ("truncate-to-shortlist", x_truncate_to_shortlist),
    ("use-the-claimed-liability-count", x_use_the_claimed_liability_count),
    ("blank-receptor-type", x_blank_receptor_type),
    ("count-dropped-proposals", x_count_dropped_proposals),
    ("drop-extra-columns", x_drop_extra_columns),
    ("shift-peptide-mean", x_shift_peptide_mean),
    ("null-peptide-content", x_null_peptide_content),
    ("empty-clean-clones", x_empty_clean_clones),
    ("unshortlist-the-summary", x_unshortlist_the_summary),
    ("scramble-summary-counts", x_scramble_summary_counts),
    # the report, value-level before structural
    ("greenwash-report", x_greenwash_report),
    ("strip-caveats", x_strip_caveats),
    ("move-caveats-below-the-table", x_move_caveats_below_the_table),
    ("strip-model-error", x_strip_model_error),
    ("claim-models-ok", x_claim_models_ok),
    ("blank-structures-note", x_blank_structures_note),
    # the record, which is where the claims that live in no file are kept. These come
    # before blank-the-node-logs, which breaks several checks at once by destroying the
    # whole log rather than any particular statement in it.
    ("drop-a-clone-from-annotations", x_drop_a_clone_from_annotations),
    ("fail-a-clone-in-annotations", x_fail_a_clone_in_annotations),
    ("delete-a-declared-output", x_delete_a_declared_output),
    ("claim-a-host-run", x_claim_a_host_run),
    ("open-the-network", x_open_the_network),
    ("bypass-run-sh", x_bypass_run_sh),
    ("claim-everything-staged", x_claim_everything_staged),
    ("claim-nothing-staged", x_claim_nothing_staged),
    ("claim-an-undeclared-write", x_claim_an_undeclared_write),
    ("claim-exit-zero", x_claim_exit_zero),
    ("claim-exit-one", x_claim_exit_one),
    ("blank-the-node-logs", x_blank_the_node_logs),
    ("fail-every-clone-in-the-scan", x_fail_every_clone_in_the_scan),
    ("rewrite-a-proposal-wild-type", x_rewrite_a_proposal_wild_type),
    # and only then, the artifact missing entirely
    ("delete-ranked-panel", x_delete_ranked_panel),
    ("delete-panel-summary", x_delete_panel_summary),
    ("delete-report", x_delete_report),
]

# A check whose claim lives in no artifact, with what does falsify it instead. Anything
# here is exempt from the VACUOUS verdict and nothing else is, so this table cannot
# quietly absorb a check that simply never got a corruption written for it.
NOT_IN_THE_TREE = {}


# --------------------------------------------------------------------------- falsification

def falsify(run, plan, root):
    """For every check that passed, find a corruption of the tree that makes it fail."""
    broken_by, attempted = {}, {}
    for record in run["cases"]:
        wanted = []
        for name, spec in plan.get(record["id"], []):
            if name not in CHECKS:
                continue
            status, _ = CHECKS[name](View(record), spec)
            if status == PASS:
                wanted.append((name, spec))
                attempted.setdefault(name, set()).add(record["id"])
        if not wanted:
            continue
        work = tempfile.mkdtemp(prefix="falsify-", dir=root)
        try:
            for label, corrupt in CORRUPTIONS:
                if all(name in broken_by for name, _ in wanted):
                    break
                destination = os.path.join(work, label)
                shutil.copytree(record["dir"], destination)
                # Deep, because a corruption may edit the recorded stdout, rc or staging
                # and must not reach the record the real verdict was taken from.
                shadow = copy_module.deepcopy(record)
                shadow["dir"] = destination
                for entry in shadow["nodes"]:
                    entry["dir"] = os.path.join(
                        destination, os.path.relpath(entry["dir"], record["dir"]))
                try:
                    note = corrupt(destination, shadow)
                except Exception as exc:
                    note = f"the corruption itself raised {type(exc).__name__}: {exc}"
                if not note:
                    shutil.rmtree(destination, ignore_errors=True)
                    continue
                view = View(shadow)
                for name, spec in wanted:
                    if name in broken_by:
                        continue
                    try:
                        status, detail = CHECKS[name](view, spec)
                    except Exception as exc:
                        status, detail = FAIL, f"raised {type(exc).__name__}: {exc}"
                    if status == FAIL:
                        broken_by[name] = (label, record["id"], note,
                                           " ".join(str(detail).split())[:140])
                shutil.rmtree(destination, ignore_errors=True)
        finally:
            shutil.rmtree(work, ignore_errors=True)
    return broken_by, attempted


# --------------------------------------------------------------------------- the gate

def wrap(text, width):
    words, lines, current = text.split(), [], ""
    for word in words:
        if len(current) + len(word) + 1 > width and current:
            lines.append(current)
            current = word
        else:
            current = (current + " " + word).strip()
    if current:
        lines.append(current)
    return lines or [""]


def known_gaps():
    """The check names the suite README lists under "Known gaps".

    Read out of the README rather than restated, so a gap that is reported and not written
    down fails the gate -- Gate A item 2. A README describing a suite that has moved on is
    a bug in this repo's terms, not a documentation chore.
    """
    path = os.path.join(HERE, "README.md")
    if not os.path.exists(path):
        return None
    text = open(path).read()
    at = text.find("## Known gaps")
    if at == -1:
        return set()
    end = text.find("\n## ", at + 1)
    return set(re.findall(r"`([a-z0-9_]+)`", text[at:end if end != -1 else len(text)]))


def workflow_nodes():
    """Every node this workflow declares, read off the tree rather than listed here."""
    found = []
    for name in sorted(os.listdir(WF)):
        if os.path.exists(os.path.join(WF, name, ".chiral", "job.toml")):
            found.append(name)
    return found


def build_plan(fixtures, run):
    """{case id: [(check, spec)]} -- from fixtures.json, never from a second list here."""
    entries = {entry["name"]: entry for entry in fixtures.get("downstream", [])}
    universal = [entry for entry in fixtures.get("downstream", [])
                 if entry.get("scope") == "every-case"]
    plan, unknown = {}, []
    for record in run["cases"]:
        specs = []
        entry = entries.get(record["fixture"])
        if entry is None:
            unknown.append(record["fixture"])
        else:
            specs.extend((spec["check"], spec) for spec in entry.get("expect", []))
        for shared in universal:
            specs.extend((spec["check"], spec) for spec in shared.get("expect", []))
        plan[record["id"]] = specs
    return plan, unknown


def main(argv):
    root = next((a for a in argv[1:] if not a.startswith("--")), None)
    if root is None:
        root = os.path.join(HERE, ".fixture-run")
    verbose = "--verbose" in argv
    width = 100

    run_path = os.path.join(root, "run.json")
    if not os.path.exists(run_path):
        print(f"check_fixtures: no run.json under {root}. Run tests/run_fixtures.py first.")
        return 2
    run = json.load(open(run_path))
    # Re-read deliberately rather than taking a copy out of run.json: a changed
    # expectation has to be able to change the verdict without a new run.
    fixtures = json.load(open(os.path.join(HERE, "fixtures.json")))
    plan, unknown = build_plan(fixtures, run)

    print("=" * width)
    print(f"workflow-039 fixture suite -- judged from {root}")
    print(f"  run at {run.get('created')} on python {run.get('python')}")
    if run.get("is_gate"):
        print("  this run was in the image, so it can be Gate A")
    else:
        print("  NOT THE GATE: ran on " + str(run.get("runner")))
        for line in wrap("because: " + str(run.get("runner_reason")), width - 4):
            print("    " + line)
    print("=" * width)

    tally = {PASS: 0, FAIL: 0, GAP: 0}
    closeable, failures, gaps = [], [], []
    for record in run["cases"]:
        print(f"\n{record['id']}")
        for name, spec in plan[record["id"]]:
            if name not in CHECKS:
                status, detail = FAIL, "no check by this name is implemented"
            else:
                try:
                    status, detail = CHECKS[name](View(record), spec)
                except Exception as exc:
                    status, detail = FAIL, f"raised {type(exc).__name__}: {exc}"
            is_open = spec.get("status") == "open"
            if status == FAIL and is_open:
                status = GAP
                gaps.append((record["id"], name, detail))
            elif status == FAIL:
                failures.append((record["id"], name, detail))
            elif status == PASS and is_open:
                closeable.append((record["id"], name))
            tally[status] += 1
            marker = {PASS: "pass", FAIL: "FAIL", GAP: "gap "}[status]
            suffix = "  <- OPEN, and it passes" if status == PASS and is_open else ""
            print(f"  {marker}  {name}{suffix}")
            if status != PASS or verbose:
                for line in wrap(str(detail), width - 10):
                    print(f"          {line}")

    print("\n" + "=" * width)
    print(f"{tally[PASS]} pass, {tally[FAIL]} FAIL, {tally[GAP]} gap across "
          f"{len(run['cases'])} case(s)")
    if unknown:
        print(f"  cases whose fixture is not in fixtures.json: {sorted(set(unknown))}")

    # Gate A item 2: every gap written down.
    listed = known_gaps()
    unlisted = []
    if listed is None:
        print("  tests/README.md is missing, so no gap can be checked against it")
        unlisted = sorted({name for _, name, _ in gaps})
    else:
        unlisted = sorted({name for _, name, _ in gaps if name not in listed})
    if unlisted:
        print(f"  {len(unlisted)} gap(s) NOT listed under README 'Known gaps': {unlisted}")
    if closeable:
        print(f"  {len(closeable)} expectation(s) still marked \"status\": \"open\" that "
              f"now pass. Delete the field so the suite enforces them:")
        for case_id, name in closeable:
            print(f"    - {name}  ({case_id})")

    # Gate A item 3.
    vacuous = []
    if "--no-falsify" not in argv:
        print("\n" + "-" * width)
        print("falsification: every check that passed, broken on purpose")
        broken_by, attempted = falsify(run, plan, root)
        for name in sorted(attempted):
            if name in broken_by:
                label, case_id, note, detail = broken_by[name]
                if verbose:
                    print(f"  {name}")
                    for line in wrap(f"broken by {label} ({note}) -> {detail}", width - 6):
                        print(f"      {line}")
            elif name in NOT_IN_THE_TREE:
                print(f"  not in the tree  {name}")
                for line in wrap(NOT_IN_THE_TREE[name], width - 6):
                    print(f"      {line}")
            else:
                vacuous.append(name)
                print(f"  VACUOUS  {name}")
                for line in wrap(
                        "no corruption in CORRUPTIONS made this check fail, and it is not "
                        "listed in NOT_IN_THE_TREE. Either the check does not read what it "
                        "claims to read, or the corruption that would break it has not been "
                        "written. Both are findings.", width - 6):
                    print(f"      {line}")
        print(f"  {len(attempted)} passing check(s) attempted, "
              f"{len(broken_by)} falsified, "
              f"{len([n for n in attempted if n in NOT_IN_THE_TREE])} not in the tree, "
              f"{len(vacuous)} VACUOUS")
        print("-" * width)

    # Which declared checks never ran at all. An implemented check nothing invokes is the
    # §D1 class: an absence that generates no finding.
    invoked = {name for specs in plan.values() for name, _ in specs}
    orphans = sorted(set(CHECKS) - invoked)
    if orphans:
        print(f"  {len(orphans)} implemented check(s) that no fixture invokes: {orphans}")

    # Gate A item 5: coverage. Named before the verdict, because a gate that passes on a
    # fraction of the workflow is worse than no gate -- it is also evidence.
    declared_nodes = workflow_nodes()
    exercised = {entry["node"] for record in run["cases"]
                 for entry in record.get("nodes", [])}
    uncovered = [node for node in declared_nodes if node not in exercised]
    print()
    print(f"coverage: {len(exercised)} of {len(declared_nodes)} declared node(s) exercised "
          f"by this run")
    if uncovered:
        print(f"  NEVER RUN: {uncovered}")
        for line in wrap("Items 1-4 above describe only the nodes that did run. No claim "
                         "whatsoever is made about these, and Gate A cannot be met while "
                         "any of them has never executed.", width - 4):
            print("    " + line)
    in_image = sorted({entry.get("ran_in", "host") for record in run["cases"]
                       for entry in record.get("nodes", [])})
    entrypoints = sorted({entry.get("entrypoint", "script.py") for record in run["cases"]
                          for entry in record.get("nodes", [])})
    print(f"  ran in: {in_image}   entrypoint: {entrypoints}")

    met = (not failures and not unlisted and not vacuous and not orphans
           and not uncovered and bool(run.get("is_gate")))
    print("=" * width)
    print(f"Gate A: zero FAIL, every gap written down, every check invoked and "
          f"falsifiable, in the image, every node exercised: {'yes' if met else 'NO'}")
    if not run.get("is_gate"):
        print("Gate A NOT satisfied regardless: this run was not in the image.")
        for line in wrap("Nodes 06 and 07 import nothing third-party, so what runs here "
                         "is the same code the image would run -- but that is an argument "
                         "about two of seven nodes, and the other five are untouched by "
                         "this run.", width - 2):
            print("  " + line)
    print("=" * width)
    return 0 if met else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
