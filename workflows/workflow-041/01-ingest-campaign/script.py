#!/usr/bin/env python3
"""Node 01 — Ingest Campaign.

Read the campaign manifest, check it describes a campaign that can actually be analysed, and
write the one file every downstream node reads for the facts of the experiment: round order,
which arm each sample belongs to, the library format, the loci, and the clonotype definition.

The recurring defect class in this repo is a node re-deriving something an earlier node already
decided. This node exists so that nothing downstream has to guess what round 0 means, whether a
control arm exists, or how two reads become the same clonotype. Those are decided here, once,
and read from `campaign.json` thereafter.

The manifest's three axes are independent and are routinely conflated:

  * **round** `0..N`. Round 0 is the naive, unselected library. It belongs to no arm, and it is
    the denominator for round-N-versus-round-0 enrichment.
  * **arm** `naive | target | control`. Parallel selections, from round 1 on. The control arm is
    what makes a specificity claim possible at all.
  * **replicate**. Independent selections within an arm. Node 06 uses them for concordance; they
    are never silently pooled.

The single most consequential thing this node writes is `specificity_evidence`, which is one of:

  * `control_arm`  — a control arm exists; node 06 can compute a real specificity contrast.
  * `round0_only`  — no control arm, but a naive round exists; enrichment is relative to the
                     starting library and says nothing about the target.
  * `none`         — neither; the ranking is round-over-round frequency and nothing more.

That value travels into every artifact this workflow produces, including each exported panel
row, so a reader downstream cannot mistake a list built on frequency alone for one with a
specificity contrast behind it. See the pipeline doc, "Enrichment is not binding".
"""
import csv
import glob
import json
import os
import sys

VALID_ARMS = {"naive", "target", "control"}
VALID_FORMATS = {"vhh", "scfv", "fab"}
VALID_CLONOTYPE_DEFS = {"cdr3_aa", "cdr3_aa_vj"}
IG_LOCI = {"IGH", "IGK", "IGL"}
REQUIRED_COLUMNS = {"round", "arm", "r1"}


def fail(message):
    print(f"ERROR: {message}", flush=True)
    sys.exit(1)


def warn(message):
    print(f"WARNING: {message}", flush=True)


def parse_loci(raw):
    """Split and validate the loci list. TR loci are refused, and the reason is licensing.

    abstar's bundled human database draws IG V/D/J from OGRDB but the TR loci from IMGT
    GENE-DB, whose terms are not cleared for commercial redistribution. This workflow analyses
    antibody display libraries, so the TR loci are not merely unnecessary — annotating them
    would pull IMGT-derived alleles into a code path this image claims not to use.
    """
    loci = [part.strip().upper() for part in (raw or "").split(",") if part.strip()]
    if not loci:
        fail("loci is empty. Give IGH for a VHH library, or IGH,IGK,IGL for scFv or Fab.")
    bad = [locus for locus in loci if locus not in IG_LOCI]
    if bad:
        fail(
            f"unsupported loci {bad}. Only {sorted(IG_LOCI)} are allowed. TR loci are refused "
            "because abstar's TR alleles are IMGT-sourced and this image's licensing position "
            "depends on never calling them — see the pipeline doc."
        )
    return loci


def expected_loci_for_format(library_format):
    return ["IGH"] if library_format == "vhh" else ["IGH", "IGK", "IGL"]


def parse_round(raw, line_number):
    try:
        value = int(str(raw).strip())
    except (TypeError, ValueError):
        fail(f"manifest line {line_number}: round must be an integer, got {raw!r}")
    if value < 0:
        fail(f"manifest line {line_number}: round must be >= 0, got {value}")
    return value


def validate_arm(arm, round_number, line_number):
    """Round 0 is the naive library and belongs to no arm; selected rounds are never naive."""
    if arm not in VALID_ARMS:
        fail(f"manifest line {line_number}: arm must be one of {sorted(VALID_ARMS)}, got {arm!r}")
    if round_number == 0 and arm != "naive":
        fail(
            f"manifest line {line_number}: round 0 is the unselected library, so its arm must be "
            f"'naive', got {arm!r}. A control arm starts at round 1."
        )
    if round_number > 0 and arm == "naive":
        fail(
            f"manifest line {line_number}: arm 'naive' is only valid at round 0, but this row is "
            f"round {round_number}."
        )


def sample_id(round_number, arm, replicate):
    return f"r{round_number}_{arm}_{replicate}"


def decide_specificity_evidence(arms, rounds):
    """The declaration that travels into every artifact. Decided once, here."""
    if "control" in arms:
        return "control_arm"
    if 0 in rounds:
        return "round0_only"
    return "none"


def find_manifest(explicit_path):
    """Locate the manifest, preferring a staged copy, and say which path was taken."""
    candidates = []
    if explicit_path:
        candidates.append(os.path.join("./inputs", os.path.basename(explicit_path)))
        candidates.append(explicit_path)
    candidates.extend(sorted(glob.glob("./inputs/*.csv")))
    for candidate in candidates:
        if candidate and os.path.isfile(candidate):
            return candidate
    fail(
        "no campaign manifest found. Supply a CSV with columns round,arm,replicate,r1[,r2] in "
        "./inputs/. See input_files/README.md."
    )


def resolve_reads_root(reads_dir):
    """Find the directory the manifest's r1/r2 paths resolve against, and log which it was.

    Where a fallback is unavoidable this repo's rule is to record which path was taken, so an
    assumed answer never looks like a resolved one.
    """
    candidates = [
        os.path.join("./inputs", os.path.basename(reads_dir)) if reads_dir else None,
        reads_dir or None,
        "./inputs/reads",
        "./inputs",
    ]
    for candidate in candidates:
        if candidate and os.path.isdir(candidate):
            return candidate
    fail(
        f"no reads directory found (tried {[c for c in candidates if c]}). Stage the FASTQ files "
        "and point reads_dir at them."
    )


def read_manifest_rows(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            fail(f"manifest {path} is empty.")
        header = {name.strip().lower() for name in reader.fieldnames}
        missing = REQUIRED_COLUMNS - header
        if missing:
            fail(
                f"manifest {path} is missing required column(s) {sorted(missing)}; found "
                f"{sorted(header)}. See input_files/README.md."
            )
        rows = []
        for offset, raw in enumerate(reader, start=2):
            rows.append(({(k or "").strip().lower(): (v or "").strip() for k, v in raw.items()}, offset))
    if not rows:
        fail(f"manifest {path} has a header but no rows.")
    return rows


def build_samples(rows, reads_root):
    samples = []
    seen = {}
    for row, line_number in rows:
        round_number = parse_round(row.get("round"), line_number)
        arm = (row.get("arm") or "").lower()
        validate_arm(arm, round_number, line_number)
        replicate = row.get("replicate") or "1"

        r1 = row.get("r1") or ""
        if not r1:
            fail(f"manifest line {line_number}: r1 is empty.")
        r2 = row.get("r2") or ""

        r1_path = r1 if os.path.isabs(r1) else os.path.join(reads_root, r1)
        if not os.path.isfile(r1_path):
            fail(f"manifest line {line_number}: r1 not found at {r1_path}")
        r2_path = ""
        if r2:
            r2_path = r2 if os.path.isabs(r2) else os.path.join(reads_root, r2)
            if not os.path.isfile(r2_path):
                fail(f"manifest line {line_number}: r2 not found at {r2_path}")

        sid = sample_id(round_number, arm, replicate)
        if sid in seen:
            fail(
                f"manifest line {line_number}: duplicate sample {sid} (already on line "
                f"{seen[sid]}). round, arm and replicate together must be unique."
            )
        seen[sid] = line_number

        samples.append(
            {
                "sample_id": sid,
                "round": round_number,
                "arm": arm,
                "replicate": replicate,
                # The manifest's own names are the durable identity of a read file. The resolved
                # paths below are where *this* node found them, and are recorded for the log
                # rather than for reuse: a later node runs in a different working directory and
                # must resolve the names against its own staged reads root. What travels
                # forward is which file belongs to which sample, which is this node's decision.
                "r1_name": r1,
                "r2_name": r2,
                "r1_resolved_at_ingest": r1_path,
                "r2_resolved_at_ingest": r2_path,
                "paired": bool(r2_path),
            }
        )
    return samples


def check_campaign_shape(samples):
    """Refuse campaigns that cannot answer the question, and warn about the ones that answer it weakly."""
    rounds = sorted({s["round"] for s in samples})
    arms = sorted({s["arm"] for s in samples})
    selected = [r for r in rounds if r > 0]

    if not selected:
        fail(
            "the manifest contains only round 0. There is nothing to enrich against — add at "
            "least one selected round."
        )
    if len(rounds) < 2:
        fail(
            f"only one round ({rounds[0]}) is present. This pipeline measures enrichment across "
            "rounds, so it needs at least two. A single round with target and control arms can "
            "support a specificity contrast but not an enrichment trajectory, and that design is "
            "not implemented -- see 'Open items' in display_repertoire_pipeline.md."
        )
    if "control" not in arms:
        warn(
            "no control arm in this campaign. Enrichment will be computed, but it cannot "
            "distinguish target binders from plastic, blocking-agent or capture-reagent binders. "
            "Every artifact will carry specificity_evidence accordingly."
        )
    if 0 not in rounds:
        warn(
            "no round 0 (naive library) in this campaign. A clone that was already abundant "
            "before selection cannot be told apart from one that rose from nothing."
        )
    return rounds, arms, selected


def main():
    os.makedirs("./outputs", exist_ok=True)

    manifest_param = os.environ.get("PARAM_INPUT_FILE", "")
    reads_dir = os.environ.get("PARAM_READS_DIR", "input_files/reads")
    library_format = os.environ.get("PARAM_LIBRARY_FORMAT", "vhh").strip().lower()
    germline_db = os.environ.get("PARAM_GERMLINE_DB", "human").strip()
    loci_raw = os.environ.get("PARAM_LOCI", "IGH")
    clonotype_definition = os.environ.get("PARAM_CLONOTYPE_DEFINITION", "cdr3_aa_vj").strip().lower()

    if library_format not in VALID_FORMATS:
        fail(f"library_format must be one of {sorted(VALID_FORMATS)}, got {library_format!r}")
    if clonotype_definition not in VALID_CLONOTYPE_DEFS:
        fail(
            f"clonotype_definition must be one of {sorted(VALID_CLONOTYPE_DEFS)}, got "
            f"{clonotype_definition!r}"
        )
    loci = parse_loci(loci_raw)

    expected = expected_loci_for_format(library_format)
    if library_format == "vhh" and loci != ["IGH"]:
        warn(
            f"library_format is 'vhh' but loci is {loci}. A single-domain library has no light "
            "chain; the extra loci will annotate nothing."
        )
    elif library_format in ("scfv", "fab") and loci == ["IGH"]:
        warn(
            f"library_format is {library_format!r} but only IGH is being annotated. Light-chain "
            f"reads will be discarded at node 04. Expected {expected}."
        )

    manifest_path = find_manifest(manifest_param)
    print(f"manifest: {manifest_path}", flush=True)
    reads_root = resolve_reads_root(reads_dir)
    print(f"reads root: {reads_root}", flush=True)

    rows = read_manifest_rows(manifest_path)
    samples = build_samples(rows, reads_root)
    rounds, arms, selected = check_campaign_shape(samples)

    specificity_evidence = decide_specificity_evidence(arms, rounds)
    replicates_by_arm = {
        arm: sorted({s["replicate"] for s in samples if s["arm"] == arm}) for arm in arms
    }
    n_paired = sum(1 for s in samples if s["paired"])
    if n_paired and n_paired != len(samples):
        warn(
            f"{n_paired} of {len(samples)} samples are paired-end and the rest are single-end. "
            "Merge rates are not comparable across the two, which weakens cross-round frequency "
            "comparison."
        )

    campaign = {
        "library_format": library_format,
        "loci": loci,
        "germline_db": germline_db,
        "clonotype_definition": clonotype_definition,
        "rounds": rounds,
        "selected_rounds": selected,
        "final_round": max(selected),
        "arms": arms,
        "has_control_arm": "control" in arms,
        "has_round0": 0 in rounds,
        "specificity_evidence": specificity_evidence,
        "replicates_by_arm": replicates_by_arm,
        "n_samples": len(samples),
        "n_paired_samples": n_paired,
        # 'yes' for a single-domain library (one chain is the clone), 'no' where the chains were
        # amplified separately, and 'measured_at_qc' for scFv — node 02 resolves that one by
        # measuring whether merged reads actually span the linker, rather than assuming it.
        "pairing_recoverable": {"vhh": "yes", "fab": "no", "scfv": "measured_at_qc"}[library_format],
        "reads_root_at_ingest": reads_root,
        "samples": samples,
    }

    with open("./outputs/campaign.json", "w") as handle:
        json.dump(campaign, handle, indent=2)

    with open("./outputs/campaign_summary.csv", "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample_id", "round", "arm", "replicate", "paired", "r1_name", "r2_name"])
        for s in samples:
            writer.writerow(
                [s["sample_id"], s["round"], s["arm"], s["replicate"], s["paired"],
                 s["r1_name"], s["r2_name"]]
            )

    print(
        f"campaign: {len(samples)} samples, rounds {rounds}, arms {arms}, "
        f"specificity_evidence={specificity_evidence}",
        flush=True,
    )
    if specificity_evidence != "control_arm":
        print(
            "NOTE: this campaign cannot support a target-specificity claim. Enrichment will be "
            "reported as a ranking signal only.",
            flush=True,
        )


if __name__ == "__main__":
    main()
