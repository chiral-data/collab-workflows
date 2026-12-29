#!/usr/bin/env python3
"""Which output columns does no check and no fixture in this suite ever name?

Why this exists
---------------
040 shipped `plddt_binder_in_complex`: a column rendered by node 05, carried in two output
files, and asserted by nothing. It appeared in no check and nowhere in `fixtures.json`, and it
got in *during* the phase of work whose whole purpose was coverage. A new metric with no check
is the thing a suite exists to prevent, and noticing it cannot be left to whoever happens to
read the diff.

So this asks the question mechanically, over the two tables a reader of workflow-039 actually
sees: node 03's `developability.csv` and node 06's `ranked_panel.csv`.

What a finding here does and does not mean
------------------------------------------
A column with no mention is not automatically a defect. Several are provenance rather than
measurement -- the thresholds a row was judged against, the clone's own id -- and are asserted
indirectly by checks that compare whole rows. So the output is a **list to justify, not a
verdict**: each name either gets a check or gets an entry in `ASSERTED_INDIRECTLY` saying what
covers it. The point is that the answer is written down somewhere.

While the suite is being built this list is long, and that is the honest reading: 30 of the 42
checks `fixtures.json` names are not implemented yet. The number is recorded in
`tests/README.md` so it has to shrink visibly rather than quietly.

Usage:  python3 -I tests/audit_coverage.py [--verbose]
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
WF = os.path.dirname(HERE)

# Where each table's column list lives. Read out of the source rather than restated, for the
# same reason the harness reads output globs out of job.toml: a second copy is a second place
# for it to disagree (§D7).
TABLES = [
    ("developability.csv", "03-developability/script.py", r"fields = \[(.*?)\]"),
    ("flags.csv", "03-developability/script.py", r"flag_fields = \[(.*?)\]"),
    ("ranked_panel.csv", "06-rank/script.py", r"OUTPUT_FIELDS = \[(.*?)\]"),
]

# Columns no check names directly, with what covers them instead. Anything not here and not
# mentioned by a check or a fixture is a finding -- so this table cannot quietly absorb the
# next unchecked metric.
ASSERTED_INDIRECTLY = {
    "clone_id": "the key every check looks a row up by; a wrong one means no row at all",
    "status": "read by failed_clone_recorded_not_dropped and the ranking checks",
    "reason": "failed_clone_recorded_not_dropped requires the reason to reach the row",
}


def columns():
    """Every column name in every output table, as (table, name)."""
    out = []
    for table, source, pattern in TABLES:
        text = open(os.path.join(WF, source)).read()
        block = re.search(pattern, text, re.S)
        if not block:
            print(f"WARNING: could not find {pattern!r} in {source}", file=sys.stderr)
            continue
        for name in re.findall(r'"([^"]+)"', block.group(1)):
            out.append((table, name))
    return out


def mentioned_text():
    """Everything the suite says, as one string: the checks, and the fixtures."""
    parts = [json.dumps(json.load(open(os.path.join(HERE, "fixtures.json"))))]
    for name in ("check_fixtures.py", "unit_checks.py"):
        path = os.path.join(HERE, name)
        if os.path.exists(path):
            parts.append(open(path).read())
    return "\n".join(parts)


def main(argv):
    verbose = "--verbose" in argv
    text = mentioned_text()
    all_columns = columns()
    named, justified, unmentioned = [], [], []

    for table, column in all_columns:
        # Quoted and exact, so flag_psh does not count as covering
        # flag_psh_cdr_vicinity -- which is this workflow's own version of the pair that
        # went unchecked in 040 (§D10).
        if re.search(r'"%s"' % re.escape(column), text):
            named.append((table, column))
            if verbose:
                print(f"  named      {table:<22} {column}")
        elif column in ASSERTED_INDIRECTLY:
            justified.append((table, column))
            if verbose:
                print(f"  indirect   {table:<22} {column}: {ASSERTED_INDIRECTLY[column]}")
        else:
            unmentioned.append((table, column))

    print(f"\n{len(all_columns)} column(s) across {len(TABLES)} output table(s)")
    print(f"  named by a check or a fixture: {len(named)}")
    print(f"  asserted indirectly, justified in this file: {len(justified)}")
    print("=" * 78)

    # The naming question this workflow has: the same five flags under two sets of names.
    by_name = {}
    for table, column in all_columns:
        by_name.setdefault(column, []).append(table)
    short_flags = [c for c in by_name if re.fullmatch(r"flag_(psh|ppc|pnc)", c)]
    if short_flags:
        print("TWO NAMES FOR ONE QUANTITY (§D10):")
        for column in sorted(short_flags):
            print(
                f"  - {column} in {by_name[column]}, while flags.csv, node 06 and node 07 "
                f"use {column}_cdr_vicinity"
            )
        print("=" * 78)

    if unmentioned:
        print(f"{len(unmentioned)} column(s) that NO check and NO fixture mentions:")
        for table, column in unmentioned:
            print(f"  - {table:<22} {column}")
        print("\nEach needs a check, or an entry in ASSERTED_INDIRECTLY saying what covers")
        print("it. In 040 a column sat in this list unnoticed through a whole phase of work,")
        print("which is why the answer has to be written down rather than remembered.")
        print("=" * 78)
        return 1
    print("Every column is either named by a check or justified as indirect.")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
