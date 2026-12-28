#!/usr/bin/env python3
"""Node 04 — Annotate.

Run abstar over the unique sequences from node 03 and emit AIRR Rearrangement records: V, D and
J calls with their ties, the junction, the IMGT region boundaries, productivity and frame.

**The germline licensing boundary is enforced here, not just documented.**

abstar's bundled human database draws its IG V, D and J alleles from OGRDB — CC0, and stated by
the AIRR-C Germline Database WG to be free for commercial and non-commercial use — but its IG
constant-region and TCR alleles come from IMGT GENE-DB, whose terms are not cleared for
commercial redistribution. The database ships inside the abstar wheel either way; what this
workflow controls is whether any of its output derives from the IMGT-sourced part.

Three things make that a fact rather than an intention:

  1. **Only IG loci are annotated.** Node 01 refuses TR loci outright, so the IMGT-sourced TR
     alleles are never searched.
  2. **The constant-region columns are dropped before anything is written.** No `c_call`,
     `c_gene`, `c_score` or related field leaves this node, so no IMGT-derived value can reach
     a downstream artifact even if one were computed.
  3. **A constant-region match is treated as a failed assumption.** A display construct — VHH,
     scFv or Fab — carries no constant region, so a read that matches one is not what the
     manifest says it is. Measured against real abstar 1.1.0: a V(D)J-only read returns
     `c_call` null, and only a read containing constant-region nucleotides populates it. If
     more than `max_constant_fraction` of annotated sequences match a constant allele, this
     node fails, because at that point either the library format is misdeclared or the reads
     carry vector sequence, and both are worth stopping for.

Nothing is dropped silently. Sequences abstar could not annotate are counted, written to
`annotation_failures.csv` with abstar's own reason, and reported in the summary; they do not
reappear downstream, and the number that vanished here is recoverable from the artifacts.
"""
import json
import os
import sys

# Columns carried forward. The constant-region fields are deliberately absent — see the module
# docstring. `v_call_ties` and `j_call_ties` are kept because a synthetic library's scaffolds
# frequently sit equidistant from several germline alleles, and a single call would be a
# fabricated certainty.
KEEP_COLUMNS = [
    "sequence_id",
    "sequence",
    "locus",
    "rev_comp",
    "productive",
    "vj_in_frame",
    "stop_codon",
    "v_call",
    "d_call",
    "j_call",
    "v_call_ties",
    "j_call_ties",
    "v_gene",
    "d_gene",
    "j_gene",
    "v_identity",
    "junction",
    "junction_aa",
    "junction_length",
    "cdr1_aa",
    "cdr2_aa",
    "cdr3",
    "cdr3_aa",
    "cdr3_length",
    "sequence_vdj",
    "sequence_vdj_aa",
    "annotation_status",
    "failure_reason",
]

# Without these the rest of the pipeline cannot run, so their absence is a hard failure rather
# than a column of nulls discovered at node 07.
REQUIRED_COLUMNS = ["sequence_id", "locus", "v_call", "j_call", "cdr3_aa", "sequence_vdj_aa"]

CONSTANT_COLUMNS = ["c_call", "c_gene", "c_score", "c_identity", "c_species", "c_call_ties"]

# The value abstar 1.1.0 writes into `annotation_status` for a sequence it annotated. Read from
# a real run, not recalled — an earlier draft of this node assumed "success" and consequently
# reported every one of 1198 good annotations as a failure. The guard in `split_failures` exists
# so that an upstream change to this vocabulary fails loudly instead of repeating that.
SUCCESS_STATUS = "annotated"

# Columns abstar emits as List(String); CSV cannot hold nested data, so they are flattened to a
# semicolon-joined string on the way out. Ties matter here (a synthetic scaffold often sits
# equidistant from several alleles), so they are flattened rather than dropped.
LIST_COLUMNS = ["v_call_ties", "j_call_ties"]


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


def find_input_fasta():
    for candidate in ("./inputs/unique_sequences.fasta", "./unique_sequences.fasta"):
        if os.path.exists(candidate):
            return candidate
    fail("unique_sequences.fasta not found in ./inputs/. Node 03 must run first.")


def count_constant_matches(frame):
    """How many annotated rows carry a constant-region call, across whichever C columns exist."""
    present = [c for c in CONSTANT_COLUMNS if c in frame.columns]
    if not present:
        return 0, []
    import polars as pl

    expression = None
    for column in ("c_call", "c_gene"):
        if column in frame.columns:
            term = pl.col(column).is_not_null()
            expression = term if expression is None else (expression | term)
    if expression is None:
        # Constant-region columns exist but neither `c_call` nor `c_gene` is among them, so the
        # detection expression would be vacuous and this guard would silently pass. The guard
        # enforces the germline licensing boundary, so it fails rather than reporting a clean
        # zero that cannot be told apart from a genuinely constant-free library.
        raise ValueError(
            f"constant-region columns {present} are present but neither 'c_call' nor 'c_gene' "
            "is, so constant-region matches cannot be counted. abstar's column vocabulary has "
            "changed; update CONSTANT_COLUMNS and the detection in count_constant_matches."
        )
    return int(frame.filter(expression).height), present


def select_output_columns(frame):
    """Keep the columns we use, drop the constant-region ones, and never invent a missing one."""
    available = [c for c in KEEP_COLUMNS if c in frame.columns]
    missing_required = [c for c in REQUIRED_COLUMNS if c not in frame.columns]
    if missing_required:
        fail(
            f"abstar did not emit required column(s) {missing_required}. This workflow was built "
            f"against abstar 1.1.0's AIRR output; got columns {sorted(frame.columns)[:20]}..."
        )
    leaked = [c for c in CONSTANT_COLUMNS if c in available]
    if leaked:
        fail(f"internal error: constant-region columns {leaked} would have been written")
    return available


def flatten_list_columns(frame):
    """Join List(String) columns into semicolon-separated strings so CSV can hold them."""
    import polars as pl

    expressions = []
    for column in LIST_COLUMNS:
        if column in frame.columns and isinstance(frame.schema[column], pl.List):
            expressions.append(
                pl.col(column).list.join(";").fill_null("").alias(column)
            )
    return frame.with_columns(expressions) if expressions else frame


def split_failures(frame):
    """Separate annotation failures from successes, and refuse to believe an implausible answer.

    If *every* row looks like a failure, the far likelier explanation is that abstar's status
    vocabulary changed under us than that no sequence annotated — so that case fails the node
    rather than writing an empty result and a cheerful summary.
    """
    import polars as pl

    if "annotation_status" not in frame.columns:
        return frame.filter(pl.col("cdr3_aa").is_null()), {}

    counts = {
        row[0]: int(row[1])
        for row in frame.group_by("annotation_status").len().sort("annotation_status").iter_rows()
    }
    failures = frame.filter(pl.col("annotation_status").ne(SUCCESS_STATUS))
    if frame.height and failures.height == frame.height:
        usable = frame.filter(pl.col("cdr3_aa").is_not_null() & (pl.col("cdr3_aa") != ""))
        if usable.height:
            fail(
                f"every one of {frame.height} rows has annotation_status not equal to "
                f"{SUCCESS_STATUS!r} (observed: {counts}), yet {usable.height} of them carry a "
                "CDR3. abstar's status vocabulary has changed; this node must be updated rather "
                "than silently discarding good annotations."
            )
    return failures, counts


def summarise(frame, total_input):
    """Count what abstar actually annotated, not what it returned.

    abstar returns a row per input sequence whether or not it could annotate it, so
    `frame.height` is the input count and says nothing about success. Reporting it as
    `annotated` made a partial failure look total success: 100 real annotations out of 1000
    reads were summarised as "annotated: 1000, annotation_failed: 0". Only the separate
    no-CDR3 guard in main() stopped a *complete* failure getting the same treatment, and a
    library with a marginal amplicon fails partially, not completely. Successes are counted
    here by `annotation_status`, and the per-locus tally counts successes only, so a failed row
    no longer appears under a null locus.
    """
    import polars as pl

    if "annotation_status" in frame.columns:
        successes = frame.filter(pl.col("annotation_status").eq(SUCCESS_STATUS))
    else:
        # An abstar without the column: fall back to "carries a CDR3", and say so, rather than
        # assuming every returned row annotated.
        warn(
            "abstar returned no 'annotation_status' column; counting a sequence as annotated "
            "when it carries a CDR3. The counts below use that fallback."
        )
        successes = frame.filter(pl.col("cdr3_aa").is_not_null() & (pl.col("cdr3_aa") != ""))

    annotated = successes.height
    productive = (
        int(successes.filter(pl.col("productive").eq(True)).height)
        if "productive" in successes.columns
        else 0
    )
    with_cdr3 = int(
        successes.filter(pl.col("cdr3_aa").is_not_null() & (pl.col("cdr3_aa") != "")).height
    )
    by_locus = {}
    if "locus" in successes.columns:
        grouped = successes.group_by("locus").len().sort("locus")
        by_locus = {row[0]: int(row[1]) for row in grouped.iter_rows() if row[0] is not None}
    return {
        "input_sequences": total_input,
        "annotated": annotated,
        "annotation_failed": max(total_input - annotated, 0),
        "productive": productive,
        "with_cdr3_aa": with_cdr3,
        "by_locus": by_locus,
    }


def main():
    os.makedirs("./outputs", exist_ok=True)

    campaign = read_json("./inputs/campaign.json", "campaign.json")
    germline_db = campaign.get("germline_db", "human")
    loci = campaign.get("loci", ["IGH"])
    threads = int(os.environ.get("PARAM_THREADS", "0"))
    max_constant_fraction = float(os.environ.get("PARAM_MAX_CONSTANT_FRACTION", "0.01"))

    fasta = find_input_fasta()
    total_input = 0
    with open(fasta) as handle:
        for line in handle:
            if line.startswith(">"):
                total_input += 1
    if total_input == 0:
        fail(f"{fasta} contains no sequences. Node 03 produced nothing to annotate.")
    print(f"annotating {total_input} unique sequences from {fasta}", flush=True)
    print(f"germline_db={germline_db} loci={loci}", flush=True)

    try:
        import abstar
        import polars as pl
    except ImportError as exc:
        fail(f"abstar is not importable: {exc}. It is installed in the image.")

    try:
        frame = abstar.run(
            fasta,
            germline_db=germline_db,
            locus=list(loci),
            threads=(threads if threads and threads > 0 else None),
        )
    except Exception as exc:
        fail(f"abstar failed: {type(exc).__name__}: {exc}")

    if frame is None or frame.height == 0:
        fail(
            "abstar annotated nothing. Either the reads are not antibody sequences, or the loci "
            f"({loci}) do not match the library."
        )

    try:
        constant_matches, constant_columns_present = count_constant_matches(frame)
    except ValueError as exc:
        fail(str(exc))
    constant_fraction = constant_matches / frame.height if frame.height else 0.0
    if constant_matches:
        warn(
            f"{constant_matches} of {frame.height} sequences ({constant_fraction:.2%}) matched a "
            "constant-region allele. A display construct has none, so these reads carry vector "
            "or constant sequence."
        )
    if constant_fraction > max_constant_fraction:
        fail(
            f"{constant_fraction:.2%} of annotated sequences matched a constant-region allele, "
            f"above max_constant_fraction ({max_constant_fraction:.2%}). Either library_format "
            "is misdeclared or the reads include constant/vector sequence. Constant-region "
            "alleles in abstar's database are IMGT-sourced and this workflow does not build on "
            "them, so the run stops rather than quietly depending on them."
        )

    columns = select_output_columns(frame)
    output = frame.select(columns)
    output = flatten_list_columns(output)

    failures, status_counts = split_failures(output)
    if failures.height:
        failure_columns = [c for c in ("sequence_id", "annotation_status", "failure_reason", "locus") if c in failures.columns]
        failures.select(failure_columns).write_csv("./outputs/annotation_failures.csv")
        warn(f"{failures.height} sequences failed annotation; written to annotation_failures.csv")
    else:
        with open("./outputs/annotation_failures.csv", "w") as handle:
            handle.write("sequence_id,annotation_status,failure_reason,locus\n")

    usable = output.filter(pl.col("cdr3_aa").is_not_null() & (pl.col("cdr3_aa") != ""))
    if usable.height == 0:
        fail(
            "no sequence produced a CDR3. Nothing downstream can group reads into clonotypes. "
            "Check that the reads are full variable domains and that loci match the library."
        )

    output.write_csv("./outputs/annotations.tsv", separator="\t")

    summary = summarise(output, total_input)
    summary["annotation_status_counts"] = status_counts
    summary.update(
        {
            "germline_db": germline_db,
            "loci": loci,
            "constant_region_matches": constant_matches,
            "constant_region_fraction": constant_fraction,
            "constant_columns_dropped": constant_columns_present,
            "abstar_version": getattr(abstar, "__version__", "unknown"),
        }
    )
    with open("./outputs/annotation_summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)

    print(
        f"annotated {summary['annotated']}/{total_input} sequences; "
        f"{summary['productive']} productive, {summary['with_cdr3_aa']} with a CDR3; "
        f"by locus {summary['by_locus']}",
        flush=True,
    )


if __name__ == "__main__":
    main()
