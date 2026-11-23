#!/usr/bin/env python3
"""Turn fixtures.json into the run plan, so no driver holds a second copy of it.

    python3 -I tests/plan.py sections          # the section names, in run order
    python3 -I tests/plan.py unit              # slug
    python3 -I tests/plan.py fixtures          # slug  env...
    python3 -I tests/plan.py rejections        # slug  stage  setup  env...
    python3 -I tests/plan.py downstream        # slug  env...
    python3 -I tests/plan.py controls          # slug  (never run by run_fixtures.sh)
    python3 -I tests/plan.py checks            # every check name fixtures.json expects
    python3 -I tests/plan.py needs             # slug  what-it-is-waiting-for

Tab separated, one case per line. A case added to fixtures.json is run by the driver with no
change to the driver -- which is the point: the expectations and the run cannot drift apart,
because they are the same file. Taken from workflow-038/tests/plan.py, which is the cleanest
piece of any of the three suites, with the tier filter added.

Only `host` and `image` tiers are runnable by the fixture driver. `control` entries are Gate B
and are run by run_controls.sh by hand, with their numbers recorded in reference/.

A case carrying `needs` cannot run at all: the generator or probe it wants does not exist. The
driver skips it and the checker reports it as a gap naming what it waited for, rather than
letting it pass silently.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SECTIONS = ["unit", "fixtures", "rejections", "downstream", "controls"]
RUNNABLE = ["unit", "fixtures", "rejections", "downstream"]


def load():
    with open(os.path.join(HERE, "fixtures.json")) as handle:
        return json.load(handle)


def slug(name):
    """A filesystem-safe case name. Same rule as 038's, so the trees look alike."""
    return "".join(c if c.isalnum() or c in "-_." else "-" for c in str(name)).strip("-")


def case_name(entry):
    """Every section uses `name`, except `fixtures` and `controls`, which may use `id`."""
    return entry.get("name") or entry.get("id") or "unnamed"


def env(entry):
    return [f"{k}={v}" for k, v in sorted((entry.get("params") or {}).items())]


def main():
    if len(sys.argv) != 2:
        print(__doc__.strip(), file=sys.stderr)
        return 2
    what = sys.argv[1]
    payload = load()

    if what == "sections":
        # Every section, with whether the fixture driver runs it -- not only the runnable
        # ones. A command called `sections` that printed four of five would hide the
        # `controls` section from anyone who used it to find out what the suite covers,
        # which is the absence-that-reports-nothing class the suite is about.
        for section in SECTIONS:
            print(f"{section}\t{'driver' if section in RUNNABLE else 'controls-only'}")
        return 0

    if what == "checks":
        names = set()
        for section in SECTIONS:
            for entry in payload.get(section) or []:
                for spec in entry.get("expect") or []:
                    if spec.get("check"):
                        names.add(spec["check"])
        for name in sorted(names):
            print(name)
        return 0

    if what == "needs":
        for section in SECTIONS:
            for entry in payload.get(section) or []:
                if entry.get("needs"):
                    print("\t".join([slug(case_name(entry)), entry["needs"]]))
        return 0

    if what not in SECTIONS:
        print(f"ERROR: unknown section {what!r}; try one of {SECTIONS}", file=sys.stderr)
        return 2

    for entry in payload[what] or []:
        name = slug(case_name(entry))
        if what == "rejections":
            row = [name, entry.get("stage", ""), entry.get("setup", "none")] + env(entry)
        elif what in ("unit", "controls"):
            row = [name]
        else:
            row = [name] + env(entry)
        print("\t".join(row))
    return 0


if __name__ == "__main__":
    sys.exit(main())
