#!/usr/bin/env python3
"""Node 02 — QC Reads.

Trim adapters and low-quality tails, merge paired reads, and report what each sample lost on
the way through. One `fastp` invocation per sample, driven by the manifest node 01 wrote.

Three things here are deliberate and are not the obvious choice:

**The length floor depends on the annotation mode, and the mode is read rather than guessed.**
`min_length` defaults to 150 nt because a read below that cannot carry a variable domain — but
a CDR3 amplicon is 70–150 nt by design, so that floor would discard every read of one, and
fastp would still exit 0. The run would then arrive at node 04 with empty FASTQs and no
explanation. In `cdr3` mode the floor is `cdr3_min_read_length` instead. Which floor was
applied, and why, is printed and written into `qc.json` as `length_floor_applied` and
`length_floor_reason`.

**A collapsed merge rate stops the run.** A round whose read pairs failed to merge yields
fewer, shorter sequences than its neighbours, and every frequency computed from it is then
incomparable with theirs. The naive behaviour — carry on, let the round contribute what it can
— produces a ranking in which that round's clones are quietly under-represented, which looks
exactly like "those clones were not enriched". So a paired sample below `min_merge_rate` fails
the node instead of ranking low.

**For an scFv library, whether VH/VL pairing survived is measured, not assumed.** Short-read
NGS of an scFv library only preserves the pairing if the merged read spans the VH-linker-VL
construct. Node 01 leaves `pairing_recoverable` as `measured_at_qc` for scFv; this node resolves
it from the median merged length and writes the answer into `qc.json`. If the reads did not span
the linker, node 07 will emit single-chain panel rows rather than invent a partner. See the
pipeline doc, "The VH/VL pairing problem".

Nothing is dropped silently. Reads removed by filtering and pairs that failed to merge are
counted per sample and reported, so a clone missing from the shortlist can be traced to the step
that lost it.
"""
import csv
import json
import os
import shutil
import subprocess
import sys

def fail(message):
    print(f"ERROR: {message}", flush=True)
    sys.exit(1)


def warn(message):
    print(f"WARNING: {message}", flush=True)


def read_campaign(path="./inputs/campaign.json"):
    if not os.path.exists(path):
        fail(f"campaign.json not found at {path}. Node 01 must run first.")
    with open(path) as handle:
        return json.load(handle)


def resolve_reads_root(reads_dir):
    """Find the staged reads directory for *this* node, and say which path was taken.

    Node 01 decided which file belongs to which round, arm and replicate, and that decision
    travels in `campaign.json` as the manifest's own file names. It did not — could not — decide
    where those files would be mounted when this node runs, so the root is resolved again here.
    A path is not a scientific fact; the sample assignment is, and that is read, never redone.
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
        f"no reads directory found (tried {[c for c in candidates if c]}). The FASTQ files node "
        "01 validated must be staged for this node too."
    )


def sample_read_paths(sample, reads_root):
    """Resolve one sample's FASTQ names against this node's reads root."""
    r1 = os.path.join(reads_root, sample["r1_name"])
    if not os.path.isfile(r1):
        fail(
            f"[{sample['sample_id']}] r1 {sample['r1_name']!r} not found under {reads_root}. "
            f"Node 01 found it at {sample.get('r1_resolved_at_ingest')!r}."
        )
    r2 = ""
    if sample.get("r2_name"):
        r2 = os.path.join(reads_root, sample["r2_name"])
        if not os.path.isfile(r2):
            fail(f"[{sample['sample_id']}] r2 {sample['r2_name']!r} not found under {reads_root}.")
    return r1, r2


def fastp_command(sample, out_path, report_path, min_length, threads):
    """Build the fastp argv for one sample. Pure, so the tests can assert on it."""
    cmd = ["fastp", "--json", report_path, "--html", "/dev/null", "--length_required", str(min_length)]
    if threads and threads > 0:
        cmd += ["--thread", str(threads)]
    if sample["paired"]:
        cmd += [
            "-i", sample["r1_path"],
            "-I", sample["r2_path"],
            "--merge",
            "--merged_out", out_path,
        ]
    else:
        cmd += ["-i", sample["r1_path"], "-o", out_path]
    return cmd


def parse_fastp_report(report, paired):
    """Pull the handful of numbers we use out of fastp's JSON.

    Keys read from a real fastp 1.4.0 report, not recalled. In merge mode fastp counts each
    mate separately before filtering and emits one record per merged pair after it, so the
    denominator for a merge rate is `before/2`, not `before`.
    """
    summary = report.get("summary", {})
    before = summary.get("before_filtering", {}) or {}
    after = summary.get("after_filtering", {}) or {}

    reads_before = int(before.get("total_reads") or 0)
    reads_after = int(after.get("total_reads") or 0)
    pairs_in = reads_before // 2 if paired else reads_before

    merge_rate = None
    if paired:
        merge_rate = (reads_after / pairs_in) if pairs_in else 0.0

    return {
        "reads_in": pairs_in,
        "reads_out": reads_after,
        "merge_rate": merge_rate,
        "mean_length": float(after.get("read1_mean_length") or 0.0),
        "q30_rate": float(after.get("q30_rate") or 0.0),
        "gc_content": float(after.get("gc_content") or 0.0),
        "insert_size_peak": (report.get("insert_size", {}) or {}).get("peak"),
        "too_short_reads": int((report.get("filtering_result", {}) or {}).get("too_short_reads") or 0),
        "low_quality_reads": int((report.get("filtering_result", {}) or {}).get("low_quality_reads") or 0),
    }


def resolve_scfv_pairing(declared, stats_by_sample, scfv_min_merged_length):
    """Decide whether an scFv library's VH/VL pairing actually survived sequencing.

    Returns (resolved, reason). `declared` is node 01's value: 'yes' for VHH, 'no' for Fab, and
    'measured_at_qc' for scFv, which is the only case this function decides.
    """
    if declared != "measured_at_qc":
        return declared, "declared by library format"

    merged = [s for s in stats_by_sample.values() if s.get("merge_rate") is not None]
    if not merged:
        return "no", "no paired-end samples, so no merged read can span the linker"

    lengths = sorted(s["mean_length"] for s in merged)
    median_length = lengths[len(lengths) // 2]
    if median_length >= scfv_min_merged_length:
        return "yes", f"median merged length {median_length:.0f} nt spans the linker"
    return (
        "no",
        f"median merged length {median_length:.0f} nt is below {scfv_min_merged_length} nt, so "
        "merged reads do not span the VH-linker-VL construct",
    )


def main():
    os.makedirs("./outputs/qc", exist_ok=True)

    min_length = int(os.environ.get("PARAM_MIN_LENGTH", "150"))
    cdr3_min_read_length = int(os.environ.get("PARAM_CDR3_MIN_READ_LENGTH", "40"))
    min_merge_rate = float(os.environ.get("PARAM_MIN_MERGE_RATE", "0.5"))
    threads = int(os.environ.get("PARAM_THREADS", "0"))
    scfv_min_merged_length = int(os.environ.get("PARAM_SCFV_MIN_MERGED_LENGTH", "600"))

    if not shutil.which("fastp"):
        fail("fastp is not on PATH. It is installed in the image; this node cannot run without it.")

    campaign = read_campaign()

    # The length floor is mode-dependent, and getting it wrong is silent: a 150 nt floor applied
    # to a 76 nt CDR3 amplicon discards every read and fastp still exits 0, so the run would
    # reach node 04 with empty FASTQs. The mode was decided by node 01 and is read, not guessed.
    annotation_mode = campaign.get("annotation_mode", "vdj")
    if annotation_mode == "cdr3":
        length_floor = cdr3_min_read_length
        floor_reason = (
            f"annotation_mode=cdr3, so the floor is cdr3_min_read_length ({cdr3_min_read_length} "
            "nt): a CDR3 amplicon is shorter than a variable domain by design"
        )
    else:
        length_floor = min_length
        floor_reason = (
            f"annotation_mode=vdj, so the floor is min_length ({min_length} nt): a read below it "
            "cannot carry a full variable domain"
        )
    print(f"length floor: {length_floor} nt — {floor_reason}", flush=True)
    reads_root = resolve_reads_root(os.environ.get("PARAM_READS_DIR", "input_files/reads"))
    print(f"reads root: {reads_root}", flush=True)
    samples = campaign["samples"]
    stats_by_sample = {}
    failures = []

    for sample in samples:
        sid = sample["sample_id"]
        r1_path, r2_path = sample_read_paths(sample, reads_root)
        sample = dict(sample, r1_path=r1_path, r2_path=r2_path)
        out_path = f"./outputs/qc/{sid}.fastq.gz"
        report_path = f"./outputs/qc/{sid}.fastp.json"
        cmd = fastp_command(sample, out_path, report_path, length_floor, threads)
        print(f"[{sid}] {' '.join(cmd)}", flush=True)

        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            tail = (result.stderr or "").strip().splitlines()[-5:]
            fail(f"[{sid}] fastp exited {result.returncode}: {' | '.join(tail)}")
        if not os.path.exists(report_path):
            fail(f"[{sid}] fastp wrote no JSON report at {report_path}")

        with open(report_path) as handle:
            stats = parse_fastp_report(json.load(handle), sample["paired"])
        stats["sample_id"] = sid
        stats["round"] = sample["round"]
        stats["arm"] = sample["arm"]
        stats["replicate"] = sample["replicate"]
        stats["paired"] = sample["paired"]
        stats["reads_file"] = out_path
        stats_by_sample[sid] = stats

        merge_note = (
            f", merge rate {stats['merge_rate']:.3f}" if stats["merge_rate"] is not None else ""
        )
        print(
            f"[{sid}] {stats['reads_in']} in -> {stats['reads_out']} out"
            f"{merge_note}, mean length {stats['mean_length']:.0f} nt",
            flush=True,
        )

        if stats["reads_out"] == 0:
            failures.append(f"{sid}: no reads survived QC")
        elif sample["paired"] and stats["merge_rate"] is not None and stats["merge_rate"] < min_merge_rate:
            failures.append(
                f"{sid}: merge rate {stats['merge_rate']:.3f} is below min_merge_rate "
                f"{min_merge_rate}"
            )

    if failures:
        for item in failures:
            print(f"ERROR: {item}", flush=True)
        fail(
            "one or more samples failed QC. A sample whose reads did not survive or did not "
            "merge cannot be compared against the others on frequency, so the run stops here "
            "rather than producing a ranking that silently under-counts it."
        )

    pairing_resolved, pairing_reason = resolve_scfv_pairing(
        campaign.get("pairing_recoverable", "no"), stats_by_sample, scfv_min_merged_length
    )
    if campaign.get("library_format") == "scfv":
        print(f"scFv pairing recoverable: {pairing_resolved} ({pairing_reason})", flush=True)
        if pairing_resolved == "no":
            warn(
                "VH/VL pairing is not recoverable from these reads. Node 07 will export "
                "single-chain panel rows; it will not invent a light chain."
            )

    qc = {
        "min_length": min_length,
        "cdr3_min_read_length": cdr3_min_read_length,
        "length_floor_applied": length_floor,
        "length_floor_reason": floor_reason,
        "annotation_mode": annotation_mode,
        "min_merge_rate": min_merge_rate,
        "scfv_min_merged_length": scfv_min_merged_length,
        "pairing_recoverable": pairing_resolved,
        "pairing_reason": pairing_reason,
        "total_reads_in": sum(s["reads_in"] for s in stats_by_sample.values()),
        "total_reads_out": sum(s["reads_out"] for s in stats_by_sample.values()),
        "samples": stats_by_sample,
    }
    with open("./outputs/qc.json", "w") as handle:
        json.dump(qc, handle, indent=2)

    fields = [
        "sample_id", "round", "arm", "replicate", "paired", "reads_in", "reads_out",
        "merge_rate", "mean_length", "q30_rate", "gc_content", "too_short_reads",
        "low_quality_reads", "reads_file",
    ]
    with open("./outputs/qc_summary.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for sid in sorted(stats_by_sample):
            writer.writerow(stats_by_sample[sid])

    print(
        f"QC complete: {qc['total_reads_in']} reads in, {qc['total_reads_out']} out across "
        f"{len(stats_by_sample)} samples",
        flush=True,
    )


if __name__ == "__main__":
    main()
