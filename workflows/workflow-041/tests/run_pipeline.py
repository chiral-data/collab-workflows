#!/usr/bin/env python3
"""Run the eight nodes locally, the way the orchestrator would.

For each node in dependency order this reads the node's own `.chiral/job.toml`, stages exactly
the files that job.toml declares as `inputs` from an artifact store built out of earlier nodes'
`outputs`, runs `script.py` with the parameters exported as `PARAM_*`, and copies the declared
outputs back into the store.

Staging only the declared inputs is the point: a node that reads a file it did not declare
fails here, rather than working locally and breaking under the real orchestrator. The same
check is what caught the missing declarations in workflow-039.

Usage:  python3 tests/run_pipeline.py --campaign <dir> --work <dir> [--params k=v ...]
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tomllib

NODES = [
    "01-ingest-campaign",
    "02-qc-reads",
    "03-dereplicate",
    "04-annotate",
    "05-clonotype",
    "06-enrichment",
    "07-rank-and-export",
    "08-report",
]

WORKFLOW_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_params(overrides):
    with open(os.path.join(WORKFLOW_ROOT, "global_params.json")) as handle:
        params = json.load(handle)
    for item in overrides or []:
        key, _, value = item.partition("=")
        params[key.strip()] = value.strip()
    return params


def stage(store, names, target_dir):
    missing = []
    for name in names:
        source = store.get(name)
        if source is None or not os.path.exists(source):
            missing.append(name)
            continue
        destination = os.path.join(target_dir, name)
        os.makedirs(os.path.dirname(destination), exist_ok=True)
        if os.path.isdir(source):
            shutil.copytree(source, destination, dirs_exist_ok=True)
        else:
            shutil.copy2(source, destination)
    return missing


def run_node(node, store, work_root, params, campaign_dir, verbose):
    node_dir = os.path.join(WORKFLOW_ROOT, node)
    with open(os.path.join(node_dir, ".chiral", "job.toml"), "rb") as handle:
        job = tomllib.load(handle)

    work = os.path.join(work_root, node)
    if os.path.exists(work):
        shutil.rmtree(work)
    os.makedirs(os.path.join(work, "inputs"), exist_ok=True)
    os.makedirs(os.path.join(work, "outputs"), exist_ok=True)

    missing = stage(store, job.get("inputs", []), os.path.join(work, "inputs"))
    if missing:
        raise SystemExit(f"{node}: declared inputs not produced by any earlier node: {missing}")

    # Nodes 01 and 02 are the only ones that touch the user's own files: 01 to decide which
    # file is which sample, 02 to read them. Everything after that works from artifacts.
    if node in ("01-ingest-campaign", "02-qc-reads"):
        shutil.copytree(
            os.path.join(campaign_dir, "reads"), os.path.join(work, "inputs", "reads"), dirs_exist_ok=True
        )
    if node == "01-ingest-campaign":
        shutil.copy2(
            os.path.join(campaign_dir, "campaign_manifest.csv"),
            os.path.join(work, "inputs", "campaign_manifest.csv"),
        )

    environment = dict(os.environ)
    for key, value in params.items():
        environment[f"PARAM_{key.upper()}"] = str(value)

    result = subprocess.run(
        [sys.executable, os.path.join(node_dir, "script.py")],
        cwd=work,
        env=environment,
        capture_output=True,
        text=True,
    )
    if verbose or result.returncode != 0:
        for line in (result.stdout or "").splitlines():
            print(f"  [{node}] {line}")
        for line in (result.stderr or "").splitlines()[-15:]:
            print(f"  [{node}] !! {line}")
    if result.returncode != 0:
        raise SystemExit(f"{node}: exited {result.returncode}")

    for name in job.get("outputs", []):
        produced = os.path.join(work, "outputs", name)
        if not os.path.exists(produced):
            raise SystemExit(f"{node}: declared output {name!r} was not produced")
        store[name] = produced

    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--campaign", required=True)
    parser.add_argument("--work", required=True)
    parser.add_argument("--params", nargs="*", default=[])
    parser.add_argument("--quiet", action="store_true")
    parser.add_argument("--stop-after", default=None)
    args = parser.parse_args()

    params = load_params(args.params)
    os.makedirs(args.work, exist_ok=True)
    store = {}

    for node in NODES:
        print(f"==> {node}")
        run_node(node, store, args.work, params, args.campaign, not args.quiet)
        if args.stop_after and node == args.stop_after:
            break

    print("\nartifacts:")
    for name in sorted(store):
        print(f"  {name} -> {store[name]}")
    with open(os.path.join(args.work, "store.json"), "w") as handle:
        json.dump(store, handle, indent=2)


if __name__ == "__main__":
    main()
