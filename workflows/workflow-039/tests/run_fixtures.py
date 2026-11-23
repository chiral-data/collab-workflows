#!/usr/bin/env python3
"""Stage and run the fixture cases. Judges nothing -- check_fixtures.py does that.

Why a run/judge split
---------------------
So a verdict can be re-taken from a tree on disk without re-running anything, which is the
only way to tell a changed expectation from a changed result. 037, 038 and 040 all split
this way and this follows them.

Why this is .py and not .sh
---------------------------
The plan called it run_fixtures.sh. It is Python because of one rule taken from 040: the
ports are read out of each node's own job.toml rather than restated here. A harness
carrying its own copy of a port list keeps passing after job.toml changes, and that is the
defect this workflow has already been bitten by once -- nodes 03 and 07 declared
`models/*.pdb`, which Silva matches by basename and therefore stages as nothing.

How staging works, and why it is done this way
----------------------------------------------
Silva gives a node the inputs it DECLARES, matched by basename, and copies the outputs it
DECLARES. It does not hand over a directory because the code happens to read one. So this
runner emulates exactly that: for each node, every name in `inputs` is looked up by
basename in a pool of the generator's files plus the declared outputs of the nodes that ran
before it. A name that resolves to nothing is recorded as `unstaged` and the node is run
anyway -- which is precisely what Silva would do, and what makes the failure visible here
instead of in production. Anything a node leaves in ./outputs/ that no declared glob covers
is recorded as `undeclared`.

That makes two of this suite's checks fall out of the staging itself rather than being
asserted on top of it.

Usage:
  python3 -I tests/run_fixtures.py [<root>] [--only NAME] [--keep]
"""
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
WF = os.path.dirname(HERE)

NODE_06 = "06-rank"
NODE_07 = "07-report"

# One recipe per runnable fixture, keyed by its name in fixtures.json. A fixture whose tier
# is `host` and which has no recipe here is a hard error: the alternative is a declared
# case that quietly never runs, which is the §D1 class -- an absence that generates no
# finding.
RECIPES = {
    "red-sorts-above-amber-and-failures-sort-last": {
        "case": "rank_order_explicit", "nodes": [NODE_06], "top_n": 10,
    },
    "node-06-passes-extra-columns-through-rather-than-dropping-them": {
        "case": "rank_order_explicit", "nodes": [NODE_06], "top_n": 10,
    },
    "node-06-recounts-a-liability-total-node-01-already-decided": {
        "case": "rank_order_explicit", "nodes": [NODE_06], "top_n": 10,
    },
    "the-shortlist-marks-and-does-not-truncate": {
        "case": "rank_order_explicit", "nodes": [NODE_06], "top_n": 3,
    },
    "the-flag-counts-win-over-the-flag-colours-and-nothing-says-so": {
        "case": "rank_order_disagree", "nodes": [NODE_06], "top_n": 10,
    },
    "the-flag-colours-are-counted-when-the-counts-are-absent": {
        "case": "rank_order_derived", "nodes": [NODE_06], "top_n": 10,
    },
    "node-06-survives-every-optional-input-being-absent": {
        "case": "only_annotations", "nodes": [NODE_06], "top_n": 10,
        "expect_unstaged": {NODE_06: ["liabilities.csv", "developability.csv", "flags.csv", "humanness.csv",
                        "proposals.csv", "model_summary.csv"]},
    },
    "an-empty-annotations-table-stops-the-run": {
        "case": "empty_annotations", "nodes": [NODE_06], "top_n": 10,
        "expect_nonzero": True,
        "expect_unstaged": {NODE_06: ["liabilities.csv", "developability.csv", "flags.csv", "humanness.csv",
                        "proposals.csv", "model_summary.csv"]},
    },
    "the-panel-summary-is-arithmetic-over-the-table-it-ships-with": {
        "case": "rank_order_explicit", "nodes": [NODE_06], "top_n": 10,
    },
    "node-06-joins-on-clone-id-and-honours-its-documented-fallback": {
        "case": "rank_order_explicit", "nodes": [NODE_06], "top_n": 10,
    },
    "the-report-renders-every-flag-state-and-both-caveats": {
        "case": "rank_order_explicit", "nodes": [NODE_06, NODE_07], "top_n": 10,
    },
    "the-report-says-which-of-four-things-a-missing-model-means": {
        "case": "rank_order_explicit", "nodes": [NODE_06, NODE_07], "top_n": 10,
        "models": ["staged", "absent", "empty", "none-shortlisted"],
        # Only the `absent` run has nothing to stage; `empty` stages a directory that is
        # there and empty, which is a different state and must not look like this one.
        "expect_unstaged": {"absent": {NODE_07: ["models"]}},
    },
}


def ports(node, key):
    """A node's declared `inputs` or `outputs`, read out of its own job.toml."""
    path = os.path.join(WF, node, ".chiral", "job.toml")
    text = open(path).read()
    match = re.search(r"^%s\s*=\s*\[(.*?)^\]" % key, text, re.S | re.M)
    if not match:
        raise SystemExit(f"run_fixtures: {node}/.chiral/job.toml declares no {key} list")
    # Strip comments first: the declarations carry reasoning inline and a quoted word in a
    # comment must not be mistaken for a port.
    body = "\n".join(line.split("#", 1)[0] for line in match.group(1).splitlines())
    return re.findall(r'"([^"]+)"', body)


def generate(case, outdir, models, top_n):
    result = subprocess.run(
        [sys.executable, "-I", os.path.join(HERE, "make_metrics.py"), outdir,
         "--case", case, "--models", models, "--top-n", str(top_n)],
        capture_output=True, text=True)
    if result.returncode != 0:
        raise SystemExit(f"run_fixtures: make_metrics failed for {case}:\n{result.stderr}")
    return json.load(open(os.path.join(outdir, "expected.json")))


def pool_from(directory):
    pool = {}
    for name in sorted(os.listdir(directory)):
        pool[name] = os.path.join(directory, name)
    return pool


def stage(node_dir, node, pool):
    """Give the node exactly what it declares, matched by basename, as Silva would."""
    inputs = os.path.join(node_dir, "inputs")
    os.makedirs(inputs, exist_ok=True)
    staged, unstaged = [], []
    for port in ports(node, "inputs"):
        source = pool.get(port)
        if source is None or not os.path.exists(source):
            unstaged.append(port)
            continue
        target = os.path.join(inputs, port)
        if os.path.isdir(source):
            shutil.copytree(source, target, dirs_exist_ok=True)
        else:
            os.makedirs(os.path.dirname(target), exist_ok=True)
            shutil.copy2(source, target)
        staged.append(port)
    return staged, unstaged


def harvest(node_dir, node, pool):
    """Collect what the node declared, and notice what it wrote and did not declare."""
    outputs = os.path.join(node_dir, "outputs")
    declared = ports(node, "outputs")
    produced, covered = [], set()
    for port in declared:
        for path in sorted(glob.glob(os.path.join(outputs, port))):
            relative = os.path.relpath(path, outputs)
            produced.append(relative)
            covered.add(relative)
            pool[os.path.basename(path)] = path
    present = []
    if os.path.isdir(outputs):
        for root, directories, files in os.walk(outputs):
            for name in sorted(files) + sorted(directories):
                present.append(os.path.relpath(os.path.join(root, name), outputs))
    undeclared = sorted(
        name for name in set(present) - covered
        # A file inside a declared directory is covered by that directory.
        if not any(name.startswith(parent + os.sep) for parent in covered)
    )
    return produced, undeclared


def run_node(node_dir, node, top_n):
    script = os.path.join(WF, node, "script.py")
    environment = {
        "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
        "HOME": os.environ.get("HOME", node_dir),
        "PARAM_TOP_N": str(top_n),
        "PYTHONDONTWRITEBYTECODE": "1",
    }
    started = time.time()
    result = subprocess.run([sys.executable, "-I", script], cwd=node_dir,
                            capture_output=True, text=True, env=environment)
    return {
        "node": node,
        "rc": result.returncode,
        "seconds": round(time.time() - started, 3),
        "stdout": result.stdout,
        "stderr": result.stderr,
    }


def run_case(name, recipe, models, root):
    case_id = name if "models" not in recipe else f"{name}--{models}"
    case_dir = os.path.join(root, case_id)
    shutil.rmtree(case_dir, ignore_errors=True)
    os.makedirs(case_dir)

    staging = os.path.join(case_dir, "generated")
    expected = generate(recipe["case"], staging, models, recipe["top_n"])
    pool = pool_from(os.path.join(staging, "inputs"))

    record = {
        "id": case_id,
        "fixture": name,
        "section": "downstream",
        "dir": case_dir,
        "generator_case": recipe["case"],
        "models": models,
        "top_n": recipe["top_n"],
        "expect_nonzero": bool(recipe.get("expect_nonzero")),
        # Pre-registered: which declared inputs this case means to leave unstaged. Anything
        # else unstaged is a staging defect, and the judge reads this rather than deciding
        # for itself which absences were on purpose.
        "expect_unstaged": (recipe.get("expect_unstaged") or {}).get(models)
                           or (recipe.get("expect_unstaged") or {})
                           if "models" not in recipe
                           else (recipe.get("expect_unstaged") or {}).get(models, {}),
        "expected": expected,
        "nodes": [],
    }
    for node in recipe["nodes"]:
        node_dir = os.path.join(case_dir, node)
        os.makedirs(os.path.join(node_dir, "outputs"), exist_ok=True)
        staged, unstaged = stage(node_dir, node, pool)
        result = run_node(node_dir, node, recipe["top_n"])
        produced, undeclared = harvest(node_dir, node, pool)
        result.update({"dir": node_dir, "staged": staged, "unstaged": unstaged,
                       "produced": produced, "undeclared": undeclared})
        record["nodes"].append(result)
        if result["rc"] != 0:
            # Downstream nodes are not run on top of a failed one: a cascade of
            # consequential failures buries the one that mattered.
            break
    return record


def runner():
    """Whether this run can be the gate, and if not, why not -- in its own words.

    Docker is PROBED, not inferred from PATH. On this machine `docker` resolves to a
    Windows interop shim that exists and does not work: shutil.which finds it and
    `docker info` reports "The command 'docker' could not be found in this WSL 2 distro".
    A harness that read PATH would have announced a capability it does not have, which is
    the same error in the opposite direction from declaring a blocker unprobed.
    """
    host = f"the host interpreter at {sys.executable}"
    if not shutil.which("docker"):
        return (False, host,
                "docker is not on PATH here, so the nodes ran against whatever this host "
                "happens to have installed rather than against the pinned image. Nodes 06 "
                "and 07 import nothing third-party, so their result is the same either "
                "way, but that is an argument about these two nodes and not a gate")
    probe = subprocess.run(["docker", "info"], capture_output=True, text=True)
    if probe.returncode != 0:
        detail = " ".join((probe.stderr or probe.stdout).split())[:160]
        return (False, host,
                "docker is on PATH and does not work, so this is not the image: "
                + (detail or "docker info exited non-zero with no output"))
    return (False, host,
            "docker works here but this runner does not yet drive it; the image path is "
            "the next round's work, and until then no run from here is Gate A")


def wrap(text, width):
    lines, line = [], ""
    for word in text.split():
        if len(line) + len(word) + 1 > width and line:
            lines.append(line)
            line = word
        else:
            line = (line + " " + word).strip()
    if line:
        lines.append(line)
    return lines or [""]


def main(argv):
    root = next((a for a in argv[1:] if not a.startswith("--")), None)
    if root is None:
        root = os.path.join(HERE, ".fixture-run")
    only = None
    for index, argument in enumerate(argv):
        if argument == "--only" and index + 1 < len(argv):
            only = argv[index + 1]

    fixtures = json.load(open(os.path.join(HERE, "fixtures.json")))
    declared_host = [entry["name"] for entry in fixtures.get("downstream", [])
                     if entry.get("tier") == "host" and not entry.get("scope")]
    missing = [name for name in declared_host if name not in RECIPES]
    if missing:
        raise SystemExit(
            "run_fixtures: fixtures.json declares these host-tier downstream cases and "
            "this runner has no recipe for them, so they would never run:\n  - "
            + "\n  - ".join(missing)
            + "\nA declared case that silently does not run is the \u00a7D1 class. Add a "
              "recipe, give it a scope, or change its tier.")
    orphan = [name for name in RECIPES if name not in declared_host]
    if orphan:
        raise SystemExit(
            "run_fixtures: this runner has recipes for cases fixtures.json does not "
            "declare as host-tier:\n  - " + "\n  - ".join(orphan)
            + "\nThe fixture file is the source of truth for what the suite covers.")

    if os.path.isdir(root) and "--keep" not in argv:
        shutil.rmtree(root)
    os.makedirs(root, exist_ok=True)

    is_gate, who, why = runner()
    print("=" * 78)
    if not is_gate:
        print("NOT THE GATE: running on " + who)
        for line in wrap("because: " + why, 74):
            print("  " + line)
    print("=" * 78)

    records = []
    for name in declared_host:
        if only and only not in name:
            continue
        recipe = RECIPES[name]
        for models in recipe.get("models", ["staged"]):
            record = run_case(name, recipe, models, root)
            records.append(record)
            states = ", ".join(
                f"{n['node']} rc={n['rc']}"
                + (f" UNSTAGED={n['unstaged']}" if n["unstaged"] else "")
                for n in record["nodes"])
            print(f"  {record['id']:<64} {states}")

    payload = {
        "created": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "is_gate": is_gate,
        "runner": who,
        "runner_reason": why,
        "python": sys.version.split()[0],
        "workflow": os.path.basename(WF),
        "cases": records,
    }
    with open(os.path.join(root, "run.json"), "w") as handle:
        json.dump(payload, handle, indent=2)
    print("=" * 78)
    print(f"{len(records)} case(s) staged and run. Nothing was judged here.")
    print(f"Judge it with:  python3 -I tests/check_fixtures.py {root}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
