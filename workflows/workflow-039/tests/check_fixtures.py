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
  4. The run was in the image, through each node's own run.sh, with --network none, as a
     non-root UID. A host run is not Gate A whatever it reports, and says so. The UID is
     part of the item because Silva runs containers as the invoking user, and 038 passed a
     green suite on an image no such user could start a node in (issue #290).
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

# The judge runs under `python3 -I`, which does not put the script's directory on sys.path.
# probe_model.py is the independent PDB parser -- the only thing here that measures a model
# rather than reading what node 03 said about it -- so the path is restored for that import
# rather than its arithmetic being copied in.
_HERE_FOR_PROBES = os.path.dirname(os.path.abspath(__file__))
if _HERE_FOR_PROBES not in sys.path:
    sys.path.insert(0, _HERE_FOR_PROBES)
try:
    import probe_model
except ImportError:  # reported by the checks that need it, not silently skipped
    probe_model = None

HERE = os.path.dirname(os.path.abspath(__file__))
WF = os.path.dirname(HERE)

FAIL, GAP, PASS = "FAIL", "GAP", "pass"
RANK = {FAIL: 0, GAP: 1, PASS: 2}

NODE_03 = "03-developability"
NODE_05 = "05-mutate-scan"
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
    # The nodes run as the daemon's default UID, because on a rootless daemon that is the
    # only UID that can write the mounted job directory. The non-root claim is made by the
    # probe instead, which mounts nothing: see run_fixtures.non_root_probe. It is read here
    # because a green image-tier run on a daemon whose default user is root is exactly what
    # 038 had when it shipped an image no Silva job could start (issue #290).
    probe = view.record.get("non_root_probe") or {}
    if not probe.get("ran"):
        return FAIL, ("the run recorded no non-root probe, so nothing here says the baked "
                      "weights can be opened by a UID other than the daemon's default")
    if not probe.get("ok"):
        return FAIL, (f"the image is not readable by a non-root UID: {probe.get('why')} "
                      f"(rc={probe.get('rc')})")
    return PASS, (f"all {len(nodes)} node(s) in the image through run.sh with "
                  f"--network none; every baked weight opened as UID {probe.get('uid')}")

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

# ----------------------------------------------- node 03, against make_models.py's answer
#
# Every check below compares node 03 to a number make_models.py computed from coordinates
# it chose, using tables transcribed from the literature rather than imported from the node.
# They are the only checks in this suite that can say an arithmetic result is right, as
# opposed to internally consistent.


def _detail(view):
    """node 03's developability.json, or None."""
    text = view.text(NODE_03, "developability.json")
    return json.loads(text) if text else None


def _per_residue(entry):
    """{label: per-residue record}, keyed the way make_models labels a residue."""
    return {f"{row['chain']}{row['position']}": row
            for row in (entry.get("per_residue") or [])}


def _exposure_disagreements(detail, want):
    """Where node 03's exposed set differs from the one make_models assumed.

    make_models computes every metric from an assumed exposed set, so this is the hinge of
    the whole construction: if the assumption is wrong the expected numbers are wrong too,
    and that must fail here rather than show up as an unexplained metric mismatch.
    """
    problems = []
    for clone_id, construction in want.items():
        entry = (detail.get("clones") or {}).get(clone_id)
        if entry is None:
            problems.append(f"{clone_id}: not in developability.json")
            continue
        rows = _per_residue(entry)
        assumed = set(construction["exposed"])
        reported = {label for label, row in rows.items() if row.get("exposed")}
        for label in sorted(assumed - reported):
            problems.append(f"{clone_id}/{label}: construction assumed exposed, node says buried")
        for label in sorted(reported - assumed):
            problems.append(f"{clone_id}/{label}: node says exposed, construction assumed buried")
    return problems


def psh_matches_construction(view, spec):
    """PSH, PPC and PNC equal the sums make_models computed from the coordinates it wrote.

    This is the one claim in the suite that is about arithmetic rather than plumbing. The
    construction states each pair term with its distance and weights, so a mismatch names
    which pair moved rather than only that a total did.
    """
    detail = _detail(view)
    if detail is None:
        return FAIL, "node 03 wrote no developability.json"
    want = view.expected.get("clones") or {}
    if not want:
        return FAIL, "the expectation carries no per-clone construction"

    broken = _exposure_disagreements(detail, want)
    if broken:
        return FAIL, ("the construction's exposed set is not the one node 03 found, so no "
                      f"metric expectation is valid: {broken[:3]}")

    wrong = []
    for clone_id, construction in want.items():
        entry = detail["clones"][clone_id]
        metrics = entry.get("metrics") or {}
        for name in ("psh_cdr_vicinity", "ppc_cdr_vicinity", "pnc_cdr_vicinity"):
            reported, expected = metrics.get(name), construction[name]
            if reported is None or abs(reported - expected) > 1e-6:
                wrong.append(f"{clone_id}.{name}: node {reported}, construction {expected}")
        counts = entry.get("pair_counts") or {}
        for key in ("psh", "ppc", "pnc"):
            if counts.get(key) != construction["pair_counts"][key]:
                wrong.append(f"{clone_id}.pair_counts.{key}: node {counts.get(key)}, "
                             f"construction {construction['pair_counts'][key]}")
    if wrong:
        return FAIL, f"{len(wrong)} metric(s) disagree with the construction: {wrong[:3]}"
    total = sum(len(c["psh_terms"]) for c in want.values())
    return PASS, (f"PSH, PPC and PNC agree with the construction on {len(want)} clone(s) "
                  f"to 1e-6, over {total} hand-stated pair term(s)")


def vicinity_membership_matches_construction(view, spec):
    """The CDR vicinity holds exactly the residues the 4 A and 7.5 A rules put in it.

    Membership is upstream of every sum, so a vicinity that is right by accident -- too
    many residues, one of which contributes nothing -- would pass a metric check. The
    construction names the members, so this compares sets rather than sizes.
    """
    detail = _detail(view)
    if detail is None:
        return FAIL, "node 03 wrote no developability.json"
    want = view.expected.get("clones") or {}
    broken = _exposure_disagreements(detail, want)
    if broken:
        return FAIL, f"the exposed set disagrees, so vicinity cannot be judged: {broken[:3]}"

    wrong = []
    for clone_id, construction in want.items():
        entry = detail["clones"][clone_id]
        rows = _per_residue(entry)
        reported = {label for label, row in rows.items() if row.get("in_cdr_vicinity")}
        expected = set(construction["cdr_vicinity"])
        for label in sorted(expected - reported):
            wrong.append(f"{clone_id}/{label}: construction puts it in the vicinity, node does not")
        for label in sorted(reported - expected):
            wrong.append(f"{clone_id}/{label}: node puts it in the vicinity, construction does not")
        if entry.get("cdr_vicinity_seeds") != len(construction["cdr_vicinity_seeds"]):
            wrong.append(f"{clone_id}: {entry.get('cdr_vicinity_seeds')} seed(s) reported, "
                         f"{len(construction['cdr_vicinity_seeds'])} constructed")
    if wrong:
        return FAIL, f"{len(wrong)} vicinity disagreement(s): {wrong[:3]}"
    sizes = ", ".join(f"{k}={len(v['cdr_vicinity'])}" for k, v in want.items())
    return PASS, f"the vicinity is exactly the constructed set on every clone ({sizes})"


def exposure_boundary_is_inclusive(view, spec):
    """A residue reported at exactly the 7.5% threshold is in the exposed set.

    Exposure decides membership of every sum, so that one comparison moves every number
    node 03 reports. Three clones differ only in cage radius. `boundary_below` and
    `boundary_at` are adjacent measurable values -- 71 sphere points of area against 72 --
    with the threshold between them, and `boundary_at`'s true exposure of 0.075457 is what
    node 03 prints, rounded, as exactly **0.075**. So the output itself shows a residue on
    the threshold, and this says whether it counted.

    Two things it deliberately does not claim. It cannot distinguish `>=` from `>` in the
    source: the comparison runs on the unrounded value, which is above the threshold either
    way, and no cage radius lands on 0.075 exactly because SASA is quantised. And it cannot
    resolve anything finer than the three decimals node 03 reports, so a residue whose
    reported exposure sits within half a rounding step of the threshold is left unjudged
    rather than guessed at -- which is also why the consistency sweep below carries a band.
    """
    detail = _detail(view)
    if detail is None:
        return FAIL, "node 03 wrote no developability.json"
    boundary = view.expected.get("boundary")
    if not boundary or not boundary.get("sides"):
        return FAIL, "the expectation carries no boundary construction"

    threshold = boundary["threshold"]
    target = boundary["caged_residue"]
    # Half a rounding step. Inside this band of the threshold, a reported value cannot be
    # placed on either side of the comparison, so nothing is asserted about it.
    band = boundary.get("reporting_precision", 0.001) / 2.0

    seen = {}
    for side in boundary["sides"]:
        clone_id = side["clone_id"]
        entry = (detail.get("clones") or {}).get(clone_id)
        if entry is None:
            return FAIL, f"{clone_id} is not in developability.json"
        row = _per_residue(entry).get(target)
        if row is None:
            return FAIL, f"{clone_id}: no per-residue record for {target}"
        reported = row.get("relative_exposure")
        exposed = bool(row.get("exposed"))
        if reported is None:
            return FAIL, f"{clone_id}/{target}: no relative_exposure reported"
        seen[clone_id] = (reported, exposed)

        # The construction must still measure what it was built to measure. If biotite's
        # numbers move, this says re-measure the fixture rather than failing as though
        # node 03 had broken.
        if abs(reported - side["reported_relative_exposure"]) > 1e-9:
            return FAIL, (f"the construction no longer measures what it did: "
                          f"{clone_id}/{target} reports {reported} where cage radius "
                          f"{side['cage_radius']} measured "
                          f"{side['reported_relative_exposure']}. Re-measure the cage "
                          f"radii in make_models.py")
        if exposed != side["must_be_exposed"]:
            return FAIL, (f"{clone_id}/{target} reports relative exposure {reported} "
                          f"against a {threshold} threshold and is "
                          f"{'exposed' if exposed else 'buried'}; the construction says "
                          f"it must be "
                          f"{'exposed' if side['must_be_exposed'] else 'buried'}")

    # The headline: the residue printed at the threshold is included.
    at = next((s for s in boundary["sides"]
               if abs(s["reported_relative_exposure"] - threshold) < 1e-9), None)
    if at is None:
        return FAIL, ("no side of this construction reports exactly the threshold, so the "
                      "inclusive case is untested. Re-measure the cage radii")
    if not seen[at["clone_id"]][1]:
        return FAIL, (f"{at['clone_id']}/{target} is reported at exactly {threshold}, the "
                      f"threshold itself, and excluded from the exposed set")

    # Every other residue in every clone must agree with the rule as this suite states it,
    # outside the band where rounding makes the question unanswerable.
    inconsistent, unresolved = [], 0
    for side in boundary["sides"]:
        entry = detail["clones"][side["clone_id"]]
        for label, row in _per_residue(entry).items():
            reported = row.get("relative_exposure")
            if reported is None:
                continue
            if abs(reported - threshold) <= band:
                unresolved += 1
                continue
            if bool(row.get("exposed")) != (reported > threshold):
                inconsistent.append(f"{side['clone_id']}/{label}={reported}")
    if inconsistent:
        return FAIL, (f"{len(inconsistent)} residue(s) are classified against their own "
                      f"reported exposure: {inconsistent[:3]}")

    tight = boundary.get("tightest_pair") or []
    gap = (abs(seen[tight[0]][0] - seen[tight[1]][0]) if len(tight) == 2 else None)
    return PASS, (f"{target} reported at {seen[at['clone_id']][0]} -- the {threshold} "
                  f"threshold exactly -- and counted as exposed; "
                  + (f"{tight[0]} and {tight[1]} differ by {gap:.3f} across it; "
                     if gap is not None else "")
                  + f"{unresolved} residue(s) inside the rounding band left unjudged")


def salt_bridge_substitution_visible_end_to_end(view, spec):
    """0.3 A across the 3.2 A cutoff moves PSH, PPC, PNC and the bridge count.

    A bridged residue takes glycine's hydrophobicity and zero charge, which raises PSH and
    drops PPC and PNC to zero, because a zero weight leaves the sum entirely. If the two
    clones agreed, the substitution would be unreachable from outside the node.
    """
    detail = _detail(view)
    if detail is None:
        return FAIL, "node 03 wrote no developability.json"
    want = view.expected
    bridged_id, unbridged_id = want.get("bridged_clone"), want.get("unbridged_clone")
    clones = detail.get("clones") or {}
    if bridged_id not in clones or unbridged_id not in clones:
        return FAIL, f"expected both {bridged_id} and {unbridged_id} in developability.json"

    def value(clone_id, name):
        entry = clones[clone_id]
        if name == "n_salt_bridges":
            return len(entry.get("salt_bridges") or [])
        return (entry.get("metrics") or {}).get(name)

    same = [name for name in want["must_differ"]
            if value(bridged_id, name) == value(unbridged_id, name)]
    if same:
        return FAIL, (f"{same} identical across a 0.3 A edit that crosses the "
                      f"{want['cutoff']} A cutoff, so the substitution is invisible")

    wrong = []
    for clone_id in (bridged_id, unbridged_id):
        construction = want["clones"][clone_id]
        for name in ("psh_cdr_vicinity", "ppc_cdr_vicinity", "pnc_cdr_vicinity"):
            reported = value(clone_id, name)
            if reported is None or abs(reported - construction[name]) > 1e-6:
                wrong.append(f"{clone_id}.{name}: node {reported}, "
                             f"construction {construction[name]}")
        rows = _per_residue(clones[clone_id])
        for label in construction["cdr_vicinity"]:
            row = rows.get(label) or {}
            should_be_bridged = label in construction["bridged_residues"]
            if bool(row.get("salt_bridged")) != should_be_bridged:
                wrong.append(f"{clone_id}/{label}: salt_bridged "
                             f"{row.get('salt_bridged')}, construction {should_be_bridged}")
            if should_be_bridged and row.get("charge") != 0.0:
                wrong.append(f"{clone_id}/{label}: bridged but charge {row.get('charge')}, "
                             f"which should be neutralised to 0.0")
    if wrong:
        return FAIL, f"{len(wrong)} disagreement(s) with the construction: {wrong[:3]}"
    return PASS, (f"PSH {value(bridged_id, 'psh_cdr_vicinity'):.4f} -> "
                  f"{value(unbridged_id, 'psh_cdr_vicinity'):.4f}, PPC and PNC "
                  f"{value(bridged_id, 'ppc_cdr_vicinity')} -> "
                  f"{value(unbridged_id, 'ppc_cdr_vicinity')}, bridges "
                  f"{value(bridged_id, 'n_salt_bridges')} -> "
                  f"{value(unbridged_id, 'n_salt_bridges')}, all from a 0.3 A edit")


def n_salt_bridges_matches_probe(view, spec):
    """The bridges node 03 reports are the ones an independent parser finds in the model.

    probe_model.py reads the PDB off its fixed columns with its own distance arithmetic, so
    this does not check the code with the code. It is also the only check here that reads
    the staged input rather than the output, which is what makes it a measurement.
    """
    if probe_model is None:
        return FAIL, "probe_model.py could not be imported, so no independent measurement"
    detail = _detail(view)
    if detail is None:
        return FAIL, "node 03 wrote no developability.json"
    entry = view.node(NODE_03)
    if entry is None:
        return FAIL, "node 03 did not run in this case"

    wrong = []
    for clone_id, construction in (view.expected.get("clones") or {}).items():
        path = os.path.join(entry["dir"], "inputs", "models", f"{clone_id}.pdb")
        if not os.path.exists(path):
            wrong.append(f"{clone_id}: no staged model at inputs/models/{clone_id}.pdb")
            continue
        probed = probe_model.salt_bridge_candidates(probe_model.parse_pdb(path))
        reported = (detail.get("clones") or {}).get(clone_id, {}).get("salt_bridges") or []
        if len(probed) != len(reported):
            wrong.append(f"{clone_id}: probe finds {len(probed)} bridge(s), node reports "
                         f"{len(reported)}")
            continue
        if len(probed) != construction["n_salt_bridges"]:
            wrong.append(f"{clone_id}: probe finds {len(probed)}, construction says "
                         f"{construction['n_salt_bridges']}")
            continue
        probe_distances = sorted(round(float(pair["distance"]), 2) for pair in probed)
        node_distances = sorted(round(float(pair["distance"]), 2) for pair in reported)
        if probe_distances != node_distances:
            wrong.append(f"{clone_id}: probe distances {probe_distances}, node "
                         f"{node_distances}")
    if wrong:
        return FAIL, f"{len(wrong)} clone(s) disagree with the probe: {wrong[:3]}"
    counted = sum(c["n_salt_bridges"] for c in (view.expected.get("clones") or {}).values())
    return PASS, (f"the probe's own parser finds the same {counted} salt bridge(s) at the "
                  f"same distances as node 03, across "
                  f"{len(view.expected.get('clones') or {})} clone(s)")


def sfvcsp_sign_follows_the_chains(view, spec):
    """SFvCSP is the signed product of the two chains' exposed charge, not their magnitude.

    Every clone here is built to |6|, so a node that reported the right magnitude with the
    wrong sign would pass any check that compared absolute values. The chain sums are
    checked too: the product is right for the wrong reason if both chains are wrong.
    """
    detail = _detail(view)
    if detail is None:
        return FAIL, "node 03 wrote no developability.json"
    want = view.expected.get("sfvcsp") or {}
    if not want:
        return FAIL, "the expectation names no SFvCSP values"

    wrong = []
    for clone_id, expected in want.items():
        entry = (detail.get("clones") or {}).get(clone_id)
        if entry is None:
            wrong.append(f"{clone_id}: not in developability.json")
            continue
        reported = (entry.get("metrics") or {}).get("sfvcsp")
        if reported is None or abs(reported - expected) > 1e-6:
            wrong.append(f"{clone_id}: node {reported}, construction {expected}")
        charges = entry.get("chain_surface_charge") or {}
        built = view.expected["clones"][clone_id]["chain_surface_charge"]
        for chain in ("H", "L"):
            if abs(float(charges.get(chain, 0.0)) - float(built[chain])) > 1e-6:
                wrong.append(f"{clone_id}: chain {chain} surface charge "
                             f"{charges.get(chain)}, construction {built[chain]}")
        if reported is not None and expected != 0:
            if (reported > 0) != (expected > 0):
                wrong.append(f"{clone_id}: sign is {'+' if reported > 0 else '-'}, "
                             f"construction says {'+' if expected > 0 else '-'}")
    if wrong:
        return FAIL, f"{len(wrong)} SFvCSP disagreement(s): {wrong[:3]}"
    signs = ", ".join(f"{k}={v:+g}" for k, v in sorted(want.items()))
    return PASS, f"every SFvCSP matches the constructed signed product ({signs})"


def sfvcsp_invariant_under_chain_relabelling(view, spec):
    """Exchanging which chain is heavy must not move a product of two chain sums.

    The pair named here is the same molecule twice with H and L swapped. A node that summed
    only one chain, or that applied the chains in a fixed order to something that is not
    commutative, separates them.
    """
    detail = _detail(view)
    if detail is None:
        return FAIL, "node 03 wrote no developability.json"
    pair = view.expected.get("relabelled_pair") or []
    if len(pair) != 2:
        return FAIL, "the expectation does not name a relabelled pair"
    first, second = pair
    clones = detail.get("clones") or {}
    for clone_id in pair:
        if clone_id not in clones:
            return FAIL, f"{clone_id} is not in developability.json"

    one = (clones[first].get("metrics") or {}).get("sfvcsp")
    other = (clones[second].get("metrics") or {}).get("sfvcsp")
    if one is None or other is None:
        return FAIL, f"SFvCSP missing on {first if one is None else second}"
    if abs(one - other) > 1e-6:
        return FAIL, (f"{first} reports {one} and {second} reports {other}; these are the "
                      f"same charges with the chain labels exchanged and a product cannot "
                      f"tell them apart")

    # And the relabelling really is one: the chain sums must be swapped, not equal.
    a = clones[first].get("chain_surface_charge") or {}
    b = clones[second].get("chain_surface_charge") or {}
    if abs(float(a.get("H", 0)) - float(b.get("L", 0))) > 1e-6 or \
       abs(float(a.get("L", 0)) - float(b.get("H", 0))) > 1e-6:
        return FAIL, (f"the pair is not a relabelling: {first} carries {a} and {second} "
                      f"carries {b}, which are not each other's swap")
    return PASS, (f"{first} and {second} both report {one}, with chain charges "
                  f"{a.get('H')}/{a.get('L')} and {b.get('H')}/{b.get('L')}")


def sfvcsp_undefined_for_nanobody(view, spec):
    """A nanobody's SFvCSP is null, not the 0.0 an absent chain would multiply to.

    Zero sits inside SFvCSP's green band, so reporting it is worse than reporting nothing:
    every nanobody would pass the gate. The heavy chain here carries +3, so 0.0 is
    distinguishable from any real answer.
    """
    detail = _detail(view)
    if detail is None:
        return FAIL, "node 03 wrote no developability.json"
    clone_id = next(iter(view.expected.get("clones") or {}), None)
    if clone_id is None:
        return FAIL, "the expectation names no clone"
    entry = (detail.get("clones") or {}).get(clone_id)
    if entry is None:
        return FAIL, f"{clone_id} is not in developability.json"

    reported = (entry.get("metrics") or {}).get("sfvcsp", "missing")
    if reported is not None:
        return FAIL, (f"SFvCSP reported as {reported!r} for a nanobody; an absent light "
                      f"chain sums to zero and zero is inside the green band, so this "
                      f"passes the gate for the worst possible reason")
    if (entry.get("flags") or {}).get("sfvcsp") != "":
        return FAIL, (f"the SFvCSP flag reads "
                      f"{(entry.get('flags') or {}).get('sfvcsp')!r} on a metric that is "
                      f"undefined")
    charges = entry.get("chain_surface_charge") or {}
    want_heavy = view.expected.get("heavy_surface_charge")
    if want_heavy is not None and abs(float(charges.get("H", 0)) - want_heavy) > 1e-6:
        return FAIL, (f"heavy-chain surface charge {charges.get('H')}, construction "
                      f"{want_heavy}; without it 0.0 would not be distinguishable")
    rows = view.rows(NODE_03, "developability.csv") or []
    cell = next((r.get("sfvcsp") for r in rows if r.get("clone_id") == clone_id), None)
    if cell not in ("", None):
        return FAIL, f"developability.csv carries sfvcsp={cell!r} rather than an empty cell"
    if not entry.get("nanobody_thresholds_not_calibrated"):
        return FAIL, "the record does not say the nanobody thresholds are uncalibrated"
    return PASS, (f"SFvCSP is null with an empty flag and an empty CSV cell, against a "
                  f"heavy chain carrying {charges.get('H')}")


def dry_run_resolves_the_real_settings(view, spec):
    """Node 05's --dry-run resolves what the real path resolves, and writes nothing.

    The dry run is how the rest of this suite reaches nodes 06 and 07 without AbLang2, so a
    dry run that resolved a different scan_region than the real path would make every
    downstream case test a configuration that never runs. It must also leave ./outputs
    empty: anything written is work it claimed to skip.
    """
    entry = view.node(NODE_05)
    if entry is None:
        return FAIL, "node 05 did not run in this case"
    want = view.expected.get("dry_run") or {}
    if "--dry-run" not in (entry.get("args") or []):
        return FAIL, f"node 05 was not given --dry-run; args were {entry.get('args')}"
    if entry.get("rc") != 0:
        return FAIL, f"the dry run exited {entry.get('rc')}"
    stdout = entry.get("stdout") or ""
    if "Dry run requested" not in stdout:
        return FAIL, "the node never said it was skipping the weights"

    match = re.search(r"Resolved settings: (\{.*?\n\})", stdout, re.S)
    if not match:
        return FAIL, "the dry run printed no resolved settings block"
    try:
        settings = json.loads(match.group(1))
    except ValueError as exc:
        return FAIL, f"the resolved settings block is not JSON: {exc}"

    missing = [key for key in want.get("settings_keys", []) if key not in settings]
    if missing:
        return FAIL, (f"the dry run resolved {len(settings)} setting(s) and is missing "
                      f"{missing}, so it does not reach the real resolution path")
    if settings.get("scan_region") != want.get("scan_region"):
        return FAIL, (f"scan_region resolved to {settings.get('scan_region')!r} where the "
                      f"case passed {want.get('scan_region')!r}")
    for key in ("n_clones", "n_motifs"):
        if key in want and settings.get(key) != want[key]:
            return FAIL, (f"{key} resolved to {settings.get(key)}, construction says "
                          f"{want[key]}")
    if not settings.get("ablang2_version"):
        return FAIL, ("no ablang2_version in the resolved settings, so the dry run did not "
                      "reach the installed package")
    if want.get("must_write_nothing") and (entry.get("produced") or []):
        return FAIL, (f"the dry run wrote {entry['produced']}, which is work it said it "
                      f"was skipping")
    return PASS, (f"{len(settings)} setting(s) resolved including ablang2 "
                  f"{settings['ablang2_version']}, scan_region "
                  f"{settings['scan_region']!r}, and nothing written")


CHECKS = {
    "every_node_produced_its_declared_outputs": every_node_produced_its_declared_outputs,
    "annotation_covers_every_seeded_clone": annotation_covers_every_seeded_clone,
    "the_chain_is_joined_on_clone_id_end_to_end": the_chain_is_joined_on_clone_id_end_to_end,
    "psh_matches_construction": psh_matches_construction,
    "vicinity_membership_matches_construction":
        vicinity_membership_matches_construction,
    "exposure_boundary_is_inclusive": exposure_boundary_is_inclusive,
    "salt_bridge_substitution_visible_end_to_end":
        salt_bridge_substitution_visible_end_to_end,
    "n_salt_bridges_matches_probe": n_salt_bridges_matches_probe,
    "sfvcsp_sign_follows_the_chains": sfvcsp_sign_follows_the_chains,
    "sfvcsp_invariant_under_chain_relabelling":
        sfvcsp_invariant_under_chain_relabelling,
    "sfvcsp_undefined_for_nanobody": sfvcsp_undefined_for_nanobody,
    "dry_run_resolves_the_real_settings": dry_run_resolves_the_real_settings,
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


def x_fail_the_non_root_probe(copy, shadow):
    """The image reported unreadable by a non-root UID, which no run may call a gate."""
    probe = shadow.get("non_root_probe")
    if not probe or not probe.get("ok"):
        return None
    probe["ok"], probe["rc"] = False, 1
    probe["why"] = "a baked weight or database could not be opened by a non-root UID"
    return "non-root probe forced to fail"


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


def _edit_dev_json(shadow, mutate):
    """Apply `mutate(payload)` to node 03's developability.json, if this case has one."""
    path = _out(shadow, NODE_03, "developability.json")
    if not path:
        return False
    _edit_json(path, mutate)
    return True


def x_inflate_psh(copy, shadow):
    """One clone's PSH moved by a tenth -- the shape of a wrong pair weight or distance."""
    moved = [None]

    def mutate(payload):
        for clone_id, entry in (payload.get("clones") or {}).items():
            metrics = entry.get("metrics") or {}
            if metrics.get("psh_cdr_vicinity") is not None:
                metrics["psh_cdr_vicinity"] += 0.1
                moved[0] = clone_id
                return
    if not _edit_dev_json(shadow, mutate) or moved[0] is None:
        return None
    return f"{moved[0]} PSH raised by 0.1 in developability.json"


def x_drop_a_vicinity_member(copy, shadow):
    """One residue dropped from the CDR vicinity, with the metrics left alone."""
    dropped = [None]

    def mutate(payload):
        for clone_id, entry in (payload.get("clones") or {}).items():
            for row in entry.get("per_residue") or []:
                if row.get("in_cdr_vicinity"):
                    row["in_cdr_vicinity"] = False
                    dropped[0] = f"{clone_id}/{row['chain']}{row['position']}"
                    return
    if not _edit_dev_json(shadow, mutate) or dropped[0] is None:
        return None
    return f"{dropped[0]} removed from the CDR vicinity"


def x_flip_the_exposure_verdict(copy, shadow):
    """One residue's exposed flag flipped against its own reported relative exposure."""
    flipped = [None]

    def mutate(payload):
        for clone_id, entry in (payload.get("clones") or {}).items():
            for row in entry.get("per_residue") or []:
                if row.get("relative_exposure") is not None:
                    row["exposed"] = not row.get("exposed")
                    flipped[0] = f"{clone_id}/{row['chain']}{row['position']}"
                    return
    if not _edit_dev_json(shadow, mutate) or flipped[0] is None:
        return None
    return f"{flipped[0]} exposure verdict flipped"


def x_equalise_the_salt_bridge_clones(copy, shadow):
    """Both clones reporting the bridged answer, as a node ignoring the cutoff would."""
    done = [False]

    def mutate(payload):
        clones = payload.get("clones") or {}
        if len(clones) != 2:
            return
        first, second = sorted(clones)
        source = (clones[first].get("metrics") or {})
        target = (clones[second].get("metrics") or {})
        for name in ("psh_cdr_vicinity", "ppc_cdr_vicinity", "pnc_cdr_vicinity"):
            if name in source:
                target[name] = source[name]
        clones[second]["salt_bridges"] = list(clones[first].get("salt_bridges") or [])
        done[0] = True
    if not _edit_dev_json(shadow, mutate) or not done[0]:
        return None
    return "both salt-bridge clones report the same metrics and bridge list"


def x_drop_a_salt_bridge_record(copy, shadow):
    """A bridge the model contains, missing from what the node says it found."""
    dropped = [None]

    def mutate(payload):
        for clone_id, entry in (payload.get("clones") or {}).items():
            bridges = entry.get("salt_bridges") or []
            if bridges:
                bridges.pop()
                dropped[0] = clone_id
                return
    if not _edit_dev_json(shadow, mutate) or dropped[0] is None:
        return None
    return f"one salt bridge dropped from {dropped[0]}'s record"


def x_flip_an_sfvcsp_sign(copy, shadow):
    """One SFvCSP negated: the right magnitude from the wrong product."""
    flipped = [None]

    def mutate(payload):
        for clone_id, entry in (payload.get("clones") or {}).items():
            metrics = entry.get("metrics") or {}
            if metrics.get("sfvcsp"):
                metrics["sfvcsp"] = -metrics["sfvcsp"]
                flipped[0] = clone_id
                return
    if not _edit_dev_json(shadow, mutate) or flipped[0] is None:
        return None
    return f"{flipped[0]} SFvCSP sign flipped"


def x_break_the_relabelling_pair(copy, shadow):
    """The two relabelled clones disagreeing, as a non-commutative implementation would.

    Aimed at the pair the fixture pre-registered rather than at whichever clone sorts
    first. The first version of this corruption moved an unrelated clone, and the judge
    correctly called the check it was meant to falsify VACUOUS -- a corruption that cannot
    reach the thing a check looks at proves nothing about the check.
    """
    pair = (shadow.get("expected") or {}).get("relabelled_pair") or []
    if len(pair) != 2:
        return None
    changed = [None]

    def mutate(payload):
        clones = payload.get("clones") or {}
        for clone_id in pair:
            metrics = (clones.get(clone_id) or {}).get("metrics") or {}
            if metrics.get("sfvcsp") is not None:
                metrics["sfvcsp"] = metrics["sfvcsp"] + 1.0
                changed[0] = clone_id
                return
    if not _edit_dev_json(shadow, mutate) or changed[0] is None:
        return None
    return (f"{changed[0]} SFvCSP moved by 1.0, so the relabelled pair "
            f"{pair} no longer agrees")


def x_zero_the_nanobody_sfvcsp(copy, shadow):
    """The exact defect the nanobody case exists for: null reported as a green 0.0."""
    done = [None]

    def mutate(payload):
        for clone_id, entry in (payload.get("clones") or {}).items():
            metrics = entry.get("metrics") or {}
            if "sfvcsp" in metrics and metrics["sfvcsp"] is None:
                metrics["sfvcsp"] = 0.0
                (entry.get("flags") or {})["sfvcsp"] = "green"
                done[0] = clone_id
                return
    if not _edit_dev_json(shadow, mutate) or done[0] is None:
        return None
    return f"{done[0]} SFvCSP reported as 0.0/green rather than undefined"


def x_rewrite_the_dry_run_settings(copy, shadow):
    """The dry run reporting a scan_region the case never asked for."""
    for entry in shadow["nodes"]:
        if entry["node"] != NODE_05:
            continue
        stdout = entry.get("stdout") or ""
        if '"scan_region"' not in stdout:
            return None
        entry["stdout"] = stdout.replace('"scan_region": "cdrh3"',
                                         '"scan_region": "cdr"')
        if entry["stdout"] == stdout:
            return None
        return "the dry run's recorded scan_region rewritten to cdr"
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
    ("fail-the-non-root-probe", x_fail_the_non_root_probe),
    ("bypass-run-sh", x_bypass_run_sh),
    ("claim-everything-staged", x_claim_everything_staged),
    ("claim-nothing-staged", x_claim_nothing_staged),
    ("claim-an-undeclared-write", x_claim_an_undeclared_write),
    ("claim-exit-zero", x_claim_exit_zero),
    ("claim-exit-one", x_claim_exit_one),
    ("inflate-psh", x_inflate_psh),
    ("drop-a-vicinity-member", x_drop_a_vicinity_member),
    ("flip-the-exposure-verdict", x_flip_the_exposure_verdict),
    ("equalise-the-salt-bridge-clones", x_equalise_the_salt_bridge_clones),
    ("drop-a-salt-bridge-record", x_drop_a_salt_bridge_record),
    ("flip-an-sfvcsp-sign", x_flip_an_sfvcsp_sign),
    ("break-the-relabelling-pair", x_break_the_relabelling_pair),
    ("zero-the-nanobody-sfvcsp", x_zero_the_nanobody_sfvcsp),
    ("rewrite-the-dry-run-settings", x_rewrite_the_dry_run_settings),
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
