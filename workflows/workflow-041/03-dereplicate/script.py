#!/usr/bin/env python3
"""Node 03 — Dereplicate.

Collapse the QC-passed reads of every sample to unique nucleotide sequences carrying a count
per sample, so that annotation runs on uniques and the count matrix becomes an artifact in its
own right.

Why this is a node and not two lines inside node 04:

  * **Cost.** A campaign is 10-50 M reads across its samples and typically one to two orders of
    magnitude fewer distinct sequences. Annotating reads instead of uniques is the difference
    between minutes and hours for an identical answer.
  * **Provenance.** Every later node reads these counts rather than recomputing them from
    anything. There is exactly one place in this workflow where a read becomes a number, and
    this is it.
  * **Honest accounting.** Read-level loss and sequence-level loss are different quantities and
    get confused constantly. Reporting them separately means "we lost 60% of reads at QC" can
    never be mistaken for "we lost 60% of distinct sequences at annotation".

Dereplication is on the exact nucleotide string. Two reads of the same clone that differ by a
sequencing error, or that were merged in opposite orientations, become two records here. That
is deliberate: this node does no clustering and makes no similarity judgement. Node 05 re-joins
them by CDR3 amino acid sequence, which is where that decision belongs and where it is declared.
The cost is some wasted annotation, never a lost clone.
"""
import csv
import gzip
import json
import os
import sys

def fail(message):
    print(f"ERROR: {message}", flush=True)
    sys.exit(1)


def warn(message):
    print(f"WARNING: {message}", flush=True)


def read_json(path, label):
    if not os.path.exists(path):
        fail(f"{label} not found at {path}. The upstream node must run first.")
    with open(path) as handle:
        return json.load(handle)


def open_maybe_gzip(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def iter_fastq_sequences(path):
    """Yield sequence lines from a FASTQ, gzipped or not.

    Deliberately not Biopython: a four-line record needs no parser, and this runs over tens of
    millions of records. A truncated final record raises rather than being silently dropped.
    """
    with open_maybe_gzip(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline()
            plus = handle.readline()
            quality = handle.readline()
            if not quality:
                raise ValueError(f"{path}: truncated FASTQ record at the end of the file")
            if not header.startswith("@"):
                raise ValueError(f"{path}: expected a FASTQ header line, got {header[:40]!r}")
            if not plus.startswith("+"):
                raise ValueError(f"{path}: expected a '+' separator line, got {plus[:40]!r}")
            yield sequence.strip().upper()


def dereplicate(sample_files):
    """Collapse reads to unique sequences with a per-sample count vector.

    `sample_files` is an ordered mapping of sample_id -> FASTQ path. Returns
    (sequences, counts, per_sample) where `sequences` maps sequence_id -> nucleotide string and
    `counts` maps sequence_id -> {sample_id: count}.
    """
    ids_by_sequence = {}
    sequences = {}
    counts = {}
    per_sample = {}

    for sample_id, path in sample_files.items():
        total = 0
        distinct = set()
        for sequence in iter_fastq_sequences(path):
            if not sequence:
                continue
            total += 1
            sequence_id = ids_by_sequence.get(sequence)
            if sequence_id is None:
                sequence_id = f"seq{len(ids_by_sequence) + 1:08d}"
                ids_by_sequence[sequence] = sequence_id
                sequences[sequence_id] = sequence
                counts[sequence_id] = {}
            counts[sequence_id][sample_id] = counts[sequence_id].get(sample_id, 0) + 1
            distinct.add(sequence_id)
        per_sample[sample_id] = {"reads": total, "unique_sequences": len(distinct)}

    return sequences, counts, per_sample


def main():
    os.makedirs("./outputs", exist_ok=True)

    campaign = read_json("./inputs/campaign.json", "campaign.json")
    qc = read_json("./inputs/qc.json", "qc.json")

    sample_files = {}
    for sample in campaign["samples"]:
        sid = sample["sample_id"]
        stats = qc["samples"].get(sid)
        if not stats:
            fail(f"qc.json has no entry for sample {sid}. Node 02 and node 01 disagree.")
        staged = os.path.join("./inputs/qc", os.path.basename(stats["reads_file"]))
        if os.path.exists(staged):
            path = staged
        elif os.path.exists(stats["reads_file"]):
            path = stats["reads_file"]
        else:
            fail(
                f"QC reads for {sid} not found (looked for {staged} and {stats['reads_file']}). "
                "Node 02's outputs must be staged for this node."
            )
        sample_files[sid] = path

    print(f"dereplicating {len(sample_files)} samples", flush=True)
    try:
        sequences, counts, per_sample = dereplicate(sample_files)
    except ValueError as exc:
        fail(str(exc))

    if not sequences:
        fail("no reads survived into dereplication. Check node 02's QC summary.")

    total_reads = sum(s["reads"] for s in per_sample.values())
    for sid, stats in per_sample.items():
        expected = qc["samples"][sid]["reads_out"]
        if stats["reads"] != expected:
            warn(
                f"{sid}: counted {stats['reads']} reads but node 02 reported {expected} after "
                "filtering. The QC output may have been modified between nodes."
            )
        print(
            f"[{sid}] {stats['reads']} reads -> {stats['unique_sequences']} unique",
            flush=True,
        )

    with open("./outputs/unique_sequences.fasta", "w") as handle:
        for sequence_id in sorted(sequences):
            handle.write(f">{sequence_id}\n{sequences[sequence_id]}\n")

    with open("./outputs/counts.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sequence_id", "sample_id", "count"])
        for sequence_id in sorted(counts):
            for sample_id in sorted(counts[sequence_id]):
                writer.writerow([sequence_id, sample_id, counts[sequence_id][sample_id]])

    derep = {
        "total_reads": total_reads,
        "total_unique_sequences": len(sequences),
        "collapse_ratio": (total_reads / len(sequences)) if sequences else 0.0,
        "per_sample": per_sample,
    }
    with open("./outputs/derep.json", "w") as handle:
        json.dump(derep, handle, indent=2)

    with open("./outputs/derep_summary.csv", "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample_id", "reads", "unique_sequences"])
        for sid in sorted(per_sample):
            writer.writerow([sid, per_sample[sid]["reads"], per_sample[sid]["unique_sequences"]])

    print(
        f"dereplicated {total_reads} reads to {len(sequences)} unique sequences "
        f"({derep['collapse_ratio']:.1f}x)",
        flush=True,
    )


if __name__ == "__main__":
    main()
