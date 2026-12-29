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

NODE_03 = "03-developability"
NODE_05 = "05-mutate-scan"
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
    # ---- node 03, over structures whose answer make_models.py states independently ----
    "psh-is-the-constructed-answer": {
        "generator": "make_models.py", "case": "psh_construction",
        "nodes": [NODE_03], "top_n": 10,
    },
    "a-residue-exactly-at-the-exposure-threshold": {
        "generator": "make_models.py", "case": "exposure_boundary",
        "nodes": [NODE_03], "top_n": 10,
    },
    "a-salt-bridge-changes-the-sum-it-is-in": {
        "generator": "make_models.py", "case": "salt_bridge_pair",
        "nodes": [NODE_03], "top_n": 10,
    },
    "sfvcsp-is-a-signed-product-of-two-chains": {
        "generator": "make_models.py", "case": "sfvcsp_signs",
        "nodes": [NODE_03], "top_n": 10,
    },
    "a-nanobody-reports-sfvcsp-as-undefined-not-as-zero": {
        "generator": "make_models.py", "case": "nanobody_sfvcsp",
        "nodes": [NODE_03], "top_n": 10,
    },
    # Node 03 runs for real first, so node 05's dry run resolves against a genuine
    # developability.json rather than an absent one -- the whole point being that the dry
    # run reaches the same resolution path as the real run.
    "node-05-dry-run-resolves-every-setting-without-weights": {
        "generator": "make_models.py", "case": "dry_run_minimal",
        "nodes": [NODE_03, NODE_05], "top_n": 10,
        "params": {"PARAM_SCAN_REGION": "cdrh3"},
        "args": {NODE_05: ["--dry-run"]},
    },
    "the-bundled-panel-end-to-end-through-every-node": {
        "case": "none",
        "nodes": ["01-annotate", "02-model-fv", "03-developability", "04-humanness",
                  "05-mutate-scan", "06-rank", "07-report"],
        "top_n": 10,
        "seed": {"01-annotate": ["input_files/example_panel.csv"]},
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
    # [^\]]* and not .*?^\] -- the latter requires a closing bracket at the start of a
    # line, so against an inline `inputs = []` it runs straight past and captures the NEXT
    # list. That is not hypothetical: it is how this function came to report node 01's five
    # OUTPUTS as its declared inputs, and it had me revert a correct job.toml on the
    # strength of it. The negated class stops at the first bracket, which is right for both
    # the inline and the multi-line form.
    match = re.search(r"^%s\s*=\s*\[([^\]]*)\]" % key, text, re.M)
    if not match:
        raise SystemExit(f"run_fixtures: {node}/.chiral/job.toml declares no {key} list")
    # Strip comments first: the declarations carry reasoning inline and a quoted word in a
    # comment must not be mistaken for a port.
    body = "\n".join(line.split("#", 1)[0] for line in match.group(1).splitlines())
    if "=" in body:
        raise SystemExit(
            f"run_fixtures: parsing {key} out of {node}/.chiral/job.toml captured an "
            f"assignment, which means the match ran past the end of the list:\n{body[:200]}"
        )
    return re.findall(r'"([^"]+)"', body)


def generate(case, outdir, models, top_n, generator="make_metrics.py"):
    """Run a generator and hand back the expectation it wrote.

    Two generators exist and they cover different nodes: make_metrics.py builds the tables
    nodes 06 and 07 read, make_models.py builds the structures node 03 reads. Which one a
    case needs is the recipe's business, so it is named there rather than inferred from the
    case name -- an inference that would silently pick the wrong generator the first time a
    case name was reused.
    """
    script = os.path.join(HERE, generator)
    if not os.path.exists(script):
        raise SystemExit(f"run_fixtures: {generator} does not exist, so {case} cannot run")
    result = subprocess.run(
        [sys.executable, "-I", script, outdir,
         "--case", case, "--models", models, "--top-n", str(top_n)],
        capture_output=True, text=True)
    if result.returncode != 0:
        raise SystemExit(
            f"run_fixtures: {generator} failed for {case}:\n{result.stderr}")
    return json.load(open(os.path.join(outdir, "expected.json")))


def pool_from(directory):
    pool = {}
    for name in sorted(os.listdir(directory)):
        pool[name] = os.path.join(directory, name)
    return pool


def seed(node_dir, files):
    """Put non-port files where a node expects them.

    Node 01 is a root and reads its panel from ./inputs/*.csv, placed there by Silva from
    the `input_file` param rather than staged from any upstream node. That is not a port,
    so stage() cannot carry it and the recipe names it explicitly.
    """
    inputs = os.path.join(node_dir, "inputs")
    os.makedirs(inputs, exist_ok=True)
    placed = []
    for relative in files:
        source = os.path.join(WF, relative)
        if not os.path.exists(source):
            raise SystemExit(f"run_fixtures: seed file {relative} does not exist under {WF}")
        shutil.copy2(source, os.path.join(inputs, os.path.basename(relative)))
        placed.append(relative)
    return placed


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


def image_for(node):
    """The node's container image, read out of its own job.toml."""
    text = open(os.path.join(WF, node, ".chiral", "job.toml")).read()
    match = re.search(r'^\s*image\s*=\s*"([^"]+)"', text, re.M)
    if not match:
        raise SystemExit(f"run_fixtures: {node}/.chiral/job.toml declares no container image")
    return match.group(1)


def run_node(node_dir, node, top_n, in_image, params=None, args=None):
    """Run one node, on the host or in its declared image.

    The two paths differ in more than where the interpreter lives, and deliberately so.

    On the host this calls `script.py` directly, because that is all a host can do -- the
    host has no bash contract with Silva and no image.

    In the image it runs `bash run.sh`, which is what Silva's `[scripts] run` actually
    invokes. That matters: run.sh carries `set -e` and two echo lines, so a node whose
    script.py works and whose run.sh is broken passes on the host and fails on Silva. A
    harness that called script.py inside the container would have the image and still not
    be testing the thing that runs.

    It does NOT pass --user, and that is a decision with a reason. Silva runs containers as
    the invoking host UID, so the obvious move is to do the same here -- and on a rootless
    daemon it is wrong. Rootless Docker maps container root to the invoking host user and
    container UID 1009 to a subordinate UID that owns nothing, so `--user 1009` cannot write
    the job directory it just mounted: measured here, as `PermissionError: './outputs/
    ranked_panel.csv'` from node 06 in 21 of 22 cases. The UID that can write the mount is
    the daemon's default one, and which UID that is depends on how the daemon was started,
    not on this file.

    So the non-root claim is not made from these runs. `non_root_probe()` makes it instead,
    with no mount to write to, and the gate reads that. See its docstring.
    """
    if not in_image:
        script = os.path.join(WF, node, "script.py")
        environment = {
            "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
            "HOME": os.environ.get("HOME", node_dir),
            "PARAM_TOP_N": str(top_n),
            "PYTHONDONTWRITEBYTECODE": "1",
        }
        environment.update({k: str(v) for k, v in (params or {}).items()})
        started = time.time()
        result = subprocess.run([sys.executable, "-I", script] + list(args or []),
                                cwd=node_dir, capture_output=True, text=True,
                                env=environment)
        return {
            "node": node, "ran_in": "host", "entrypoint": "script.py",
            "rc": result.returncode, "seconds": round(time.time() - started, 3),
            "params": dict(params or {}), "args": list(args or []),
            "stdout": result.stdout, "stderr": result.stderr,
        }

    # Silva puts the node's own files in the job directory; mirror that rather than
    # mounting the repo, so the container sees exactly what a real job sees.
    for name in ("script.py", "run.sh"):
        source = os.path.join(WF, node, name)
        if os.path.exists(source):
            shutil.copy2(source, os.path.join(node_dir, name))

    image = image_for(node)
    command = [
        "docker", "run", "--rm",
        # The offline boundary, asserted by running rather than by claiming it. Every
        # weight and database is baked into the image; a node that reaches for the network
        # fails here instead of on someone's first real run.
        "--network", "none",
        "-v", f"{os.path.abspath(node_dir)}:/job",
        "-w", "/job",
        "-e", f"PARAM_TOP_N={top_n}",
        "-e", "PYTHONDONTWRITEBYTECODE=1",
    ]
    for name, value in (params or {}).items():
        command += ["-e", f"{name}={value}"]
    # run.sh forwards "$@", so anything after it reaches script.py the way Silva's own
    # [scripts] run line would carry it.
    command += [image, "bash", "run.sh"] + list(args or [])
    started = time.time()
    result = subprocess.run(command, capture_output=True, text=True)
    return {
        "node": node, "ran_in": "image", "entrypoint": "run.sh", "image": image,
        "network": "none",
        "rc": result.returncode, "seconds": round(time.time() - started, 3),
        "params": dict(params or {}), "args": list(args or []),
        "stdout": result.stdout, "stderr": result.stderr,
    }


def run_case(name, recipe, models, root, in_image):
    case_id = name if "models" not in recipe else f"{name}--{models}"
    case_dir = os.path.join(root, case_id)
    shutil.rmtree(case_dir, ignore_errors=True)
    os.makedirs(case_dir)

    if recipe["case"] == "none":
        # Nothing synthetic: the real panel goes in at node 01 and every later input is
        # whatever the node before it actually produced.
        expected = {"case": "none", "top_n": recipe["top_n"],
                    "how_the_expectation_was_made": (
                        "Nothing is constructed. This case runs the bundled panel through "
                        "all seven nodes and checks that the chain holds together, which "
                        "is the only claim available without a reference measurement.")}
        pool = {}
    else:
        staging = os.path.join(case_dir, "generated")
        expected = generate(recipe["case"], staging, models, recipe["top_n"],
                            recipe.get("generator", "make_metrics.py"))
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
        seeded = seed(node_dir, (recipe.get("seed") or {}).get(node, []))
        staged, unstaged = stage(node_dir, node, pool)
        result = run_node(node_dir, node, recipe["top_n"], in_image,
                          params=recipe.get("params"),
                          args=(recipe.get("args") or {}).get(node))
        produced, undeclared = harvest(node_dir, node, pool)
        result.update({"dir": node_dir, "seeded": seeded, "staged": staged,
                       "unstaged": unstaged, "produced": produced,
                       "undeclared": undeclared,
                       "declared_outputs": ports(node, "outputs")})
        record["nodes"].append(result)
        if result["rc"] != 0:
            # Downstream nodes are not run on top of a failed one: a cascade of
            # consequential failures buries the one that mattered.
            break
    return record


def non_root_probe(is_gate):
    """Open every baked weight as an unprivileged UID, in the image, with nothing mounted.

    This is the run-time half of the claim the Dockerfile's last RUN makes at build time,
    and it is separate from the node runs for a mechanical reason: a node has to WRITE its
    mounted job directory, and which UID can do that is a property of how the daemon was
    started (rootless maps container root to the invoking user), while whether a baked
    weight can be READ by an arbitrary UID is a property of the image alone. Mounting
    nothing and writing nothing separates the two, so this answers the question 038 could
    not answer about its own image (issue #290): AbLang2's weights extracted 0700 and owned
    by the packager's UID, which root could read and no one else could.

    UID 65534 is nobody: it exists in no passwd file in this image and owns nothing in it.
    """
    image = image_for("04-humanness")
    script = (
        "import ImmuneBuilder, ablang2, promb, biotite.structure; "
        "ImmuneBuilder.ABodyBuilder2(); ImmuneBuilder.NanoBodyBuilder2(); "
        "ablang2.pretrained(model_to_use='ablang2-paired', random_init=False, ncpu=1, "
        "device='cpu'); promb.init_db('human-oas'); "
        "print('opened as', __import__('os').getuid())"
    )
    if not is_gate:
        return {"ran": False, "ok": None,
                "why": "not an image run, so there is no image to open anything in"}
    result = subprocess.run(
        ["docker", "run", "--rm", "--network", "none", "--user", "65534:65534",
         image, "python", "-c", script],
        capture_output=True, text=True)
    return {
        "ran": True, "ok": result.returncode == 0, "uid": "65534:65534", "image": image,
        "network": "none", "rc": result.returncode,
        "stdout": result.stdout[-2000:], "stderr": result.stderr[-2000:],
        "why": ("every baked weight and database opened as UID 65534"
                if result.returncode == 0 else
                "a baked weight or database could not be opened by a non-root UID"),
    }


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

    # Docker answers. The image each node declares has to actually be present: pulling it
    # here would be a different image from the one the declaration names, and a gate that
    # silently ran against a freshly pulled tag would be judging something nobody built.
    missing = []
    for node in sorted({n for recipe in RECIPES.values() for n in recipe["nodes"]}):
        image = image_for(node)
        found = subprocess.run(["docker", "image", "inspect", image],
                               capture_output=True, text=True)
        if found.returncode != 0:
            missing.append(f"{node} declares {image}")
    if missing:
        return (False, host,
                "docker works and the declared image is not present, so this ran on the "
                "host instead of being judged against something that does not exist: "
                + "; ".join(missing))
    return (True, f"the image declared by each node, with --network none",
            "docker works, every declared image is present, and each node ran through its "
            "own run.sh inside it with no network")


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
    is_gate, who, why = runner()
    # Before any case: if the image cannot be read by a non-root UID, every case below is
    # about to pass on a daemon whose default user hides that, which is 038's whole story.
    probe_result = non_root_probe(is_gate)
    if probe_result["ran"]:
        print(f"non-root probe: {'PASS' if probe_result['ok'] else 'FAIL'} — "
              f"{probe_result['why']}")
        if not probe_result["ok"]:
            print((probe_result["stderr"] or "").strip()[-600:])

    # Which tiers this run can actually drive. An image-tier case is not skipped silently
    # on the host -- it is excluded from the plan AND named below, because a case that
    # quietly does not run is the thing this suite is about.
    tiers = ("host", "image") if is_gate else ("host",)

    def blocked_on(entry):
        """The harness capability a case names and does not have yet."""
        needs = entry.get("needs")
        if needs and not os.path.exists(os.path.join(HERE, needs)):
            return needs
        return None

    candidates = [entry for entry in fixtures.get("downstream", [])
                  if not entry.get("scope")]
    declared = [e["name"] for e in candidates
                if e.get("tier") in tiers and not blocked_on(e)]
    deferred = [f"{e['name']} (image-tier; this run is not the image)" for e in candidates
                if e.get("tier") == "image" and not is_gate and not blocked_on(e)]
    blocked = [f"{e['name']} (needs {blocked_on(e)}, which does not exist)"
               for e in candidates if blocked_on(e)]
    deferred = deferred + blocked
    declared_host = declared
    missing = [name for name in declared_host if name not in RECIPES]
    if missing:
        raise SystemExit(
            f"run_fixtures: fixtures.json declares these {'/'.join(tiers)}-tier "
            "downstream cases and this runner has no recipe for them, so they would "
            "never run:\n  - "
            + "\n  - ".join(missing)
            + "\nA declared case that silently does not run is the \u00a7D1 class. Add a "
              "recipe, give it a scope, or change its tier.")
    deferred_names = {line.split(" (")[0] for line in deferred}
    orphan = [name for name in RECIPES
              if name not in declared_host and name not in deferred_names]
    if orphan:
        raise SystemExit(
            "run_fixtures: this runner has recipes for cases fixtures.json does not "
            "declare as host-tier:\n  - " + "\n  - ".join(orphan)
            + "\nThe fixture file is the source of truth for what the suite covers.")

    if os.path.isdir(root) and "--keep" not in argv:
        shutil.rmtree(root)
    os.makedirs(root, exist_ok=True)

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
            record = run_case(name, recipe, models, root, is_gate)
            # Stamped onto every case, not only the run: the judge reads one case at a time
            # through View(record), and a corruption deep-copies that record. Evidence the
            # verdict rests on has to be inside what the verdict is taken from.
            record["non_root_probe"] = probe_result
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
        "non_root_probe": probe_result,
        "cases": records,
    }
    with open(os.path.join(root, "run.json"), "w") as handle:
        json.dump(payload, handle, indent=2)
    print("=" * 78)
    if deferred:
        print(f"{len(deferred)} declared case(s) NOT run by this invocation:")
        for line in deferred:
            print(f"  not run   {line}")
    print(f"{len(records)} case(s) staged and run. Nothing was judged here.")
    print(f"Judge it with:  python3 -I tests/check_fixtures.py {root}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
