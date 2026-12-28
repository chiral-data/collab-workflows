#!/usr/bin/env python3
"""Node 04 — Annotate.

Turn the unique sequences from node 03 into CDR3s. There are two ways to do that and the
campaign says which; `annotation_mode` was fixed by node 01 and is read here, never guessed.

**`vdj`** — the default. Run abstar over the sequences and emit AIRR Rearrangement records: V, D
and J calls with their ties, the junction, the IMGT region boundaries, productivity and frame.
This is the mode that produces a clone you can express, and it needs two things the data does
not always have: reads spanning the variable domain, and a germline database for the library's
species.

**`cdr3`** — cut the CDR3 out by its flanking motifs and consult no germline at all. This exists
because the first mode's two requirements rejected every public display campaign surveyed for
this workflow: one was chicken and one camelid, which abstar has no database for, and one
sequenced a 76-149 nt CDR3 amplicon that carries no FR1-FR3 to assign a V gene from. The price
is every germline-derived field — no V or J gene, no productivity, no variable domain, and so
no expressible construct for node 07 to export. What survives is the thing the pipeline is
actually for: which CDR3s rose round over round, with the same statistics behind them. The rule
and its honesty boundary are set out above `CODON_TABLE`.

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
import csv
import json
import os
import re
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


# --------------------------------------------------------------------------------------------
# CDR3 mode: cut the CDR3 out of the read by its flanking motifs, consult no germline.
#
# The 3' anchor is the J-region FR4 motif. Every functional IGHJ ends FR4 with Trp-Gly-x-Gly and
# every functional IGKJ/IGLJ with Phe-Gly-x-Gly; the CDR3 ends immediately before that Trp or
# Phe (IMGT position 118). The 5' anchor is the conserved second cysteine of FR3 (position 104),
# and the CDR3 begins immediately after it.
#
# A short CDR3 amplicon frequently has no 5' anchor at all: the forward primer sits in FR3 at or
# past the cysteine, so the read begins inside the CDR3. The segment is then bounded by the
# primer, not by the germline, and it is NOT a CDR3 — it is "whatever the primer left plus the
# CDR3". Such a segment is still a perfectly good unit for *enrichment*, because enrichment is a
# within-campaign comparison of identical strings and every sample was amplified with the same
# primer. It is not a CDR3 you may report as one, or hand to anything that expects an IMGT CDR3.
# So the two cases are extracted, counted and labelled separately, and `cdr3_anchor` travels
# with every row to the ranked table and the report.
#
# Nothing is guessed. Where two different segments both satisfy the rule the sequence is recorded
# as an ambiguous extraction failure rather than resolved by picking one.
# --------------------------------------------------------------------------------------------

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L",
    "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V",
    "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P",
    "CCC": "P", "CCA": "P", "CCG": "P", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*",
    "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "TGT": "C",
    "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G",
    "GGG": "G",
}

COMPLEMENT = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")

# Which FR4 motif belongs to which locus. `.` is any residue: IGHJ FR4 is W-G-x-G, with x most
# often Gln but Lys, Arg and others occur across alleles and species, so the position is left
# open rather than enumerated.
FR4_MOTIFS = {
    "IGH": "WG.G",
    "IGK": "FG.G",
    "IGL": "FG.G",
}

# Which chain a matched motif implies, taken from the motif the read actually carried: Trp at
# IMGT 118 is heavy, Phe is light. This is weaker evidence than a germline J call and is never
# written into `locus`.
MOTIF_CHAIN = {"W": "heavy", "F": "light"}


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def translate(nucleotides):
    """Translate in frame 0. An unknown codon (one containing N, or a truncated tail) is 'X'."""
    residues = []
    for index in range(0, len(nucleotides) - 2, 3):
        codon = nucleotides[index : index + 3].upper().replace("U", "T")
        residues.append(CODON_TABLE.get(codon, "X"))
    return "".join(residues)


def motifs_for_loci(loci):
    """The FR4 motifs to search, from the loci node 01 recorded. Deduplicated, order stable."""
    patterns = []
    for locus in loci:
        pattern = FR4_MOTIFS.get(str(locus).strip().upper())
        if pattern and pattern not in patterns:
            patterns.append(pattern)
    return patterns


def cdr3_candidates(nucleotides, patterns, min_length, max_length):
    """Every CDR3 the motif rule finds in this read, over both strands and all three frames.

    Returns a list of dicts. Each carries the segment, how its 5' end was bounded
    (`cys_trp` when the conserved cysteine was found, `frame_start` when the read began inside
    the CDR3), and where it came from, so an ambiguous read can be described rather than
    silently resolved.
    """
    found = []
    for strand, sequence in (("+", nucleotides), ("-", reverse_complement(nucleotides))):
        for frame in (0, 1, 2):
            residues = translate(sequence[frame:])
            for pattern in patterns:
                for match in re.finditer(pattern, residues):
                    end = match.start()
                    if end < min_length:
                        # Not enough translated sequence before the motif to hold a CDR3 of the
                        # minimum length, so this match cannot be the FR4 that follows one.
                        continue
                    # Rightmost cysteine that would leave a CDR3 within the length bounds.
                    window_start = max(0, end - max_length - 1)
                    cysteine = residues.rfind("C", window_start, end)
                    if cysteine != -1 and min_length <= (end - cysteine - 1) <= max_length:
                        start, anchor = cysteine + 1, "cys_trp"
                    else:
                        # No usable cysteine: the 5' boundary is wherever the read began. The
                        # segment is not truncated to max_length, because an over-long unanchored
                        # segment means the read *does* contain FR3 and the cysteine should have
                        # been found — so it is rejected by the length check below instead of
                        # being trimmed into looking plausible.
                        start, anchor = 0, "frame_start"
                    segment = residues[start:end]
                    if not (min_length <= len(segment) <= max_length):
                        continue
                    if "*" in segment or "X" in segment:
                        # A stop codon or an ambiguous base inside the segment means this is the
                        # wrong frame, or the read is bad. Either way it is not a CDR3.
                        continue
                    found.append(
                        {
                            "cdr3_aa": segment,
                            "cdr3_anchor": anchor,
                            "cdr3_frame": f"{strand}{frame + 1}",
                            "cdr3_motif": residues[match.start() : match.start() + 4],
                            "cdr3_nt": sequence[frame:][start * 3 : end * 3],
                        }
                    )
    return found


def extract_cdr3(nucleotides, patterns, min_length, max_length):
    """Resolve the candidates for one read to a single CDR3, or to a stated reason for not.

    Returns (record, reason). Exactly one is None. A cysteine-anchored segment beats an
    unanchored one, because its 5' boundary is germline-defined rather than primer-defined. Two
    different segments with equally good anchoring is genuine ambiguity and is refused.
    """
    candidates = cdr3_candidates(nucleotides, patterns, min_length, max_length)
    if not candidates:
        return None, "no_fr4_motif"

    anchored = [c for c in candidates if c["cdr3_anchor"] == "cys_trp"]
    pool = anchored if anchored else candidates
    distinct = sorted({c["cdr3_aa"] for c in pool})
    if len(distinct) > 1:
        kind = "cys_trp" if anchored else "unanchored"
        return None, f"ambiguous_{kind}:{len(distinct)}_segments"
    # One segment, possibly found in several frames; the first by frame order is representative
    # and the choice is deterministic because the frame order is fixed.
    chosen = sorted(pool, key=lambda c: c["cdr3_frame"])[0]
    return chosen, None


def annotate_by_motif(fasta_path, loci, min_length, max_length):
    """The cdr3-mode replacement for abstar. Returns (rows, failures, counts).

    Every germline-derived field is written empty rather than filled with a plausible value:
    there is no V gene, no J gene, no productivity call and no variable-domain sequence in this
    mode, and a reader who finds one of those columns populated would be entitled to believe a
    germline had been consulted.
    """
    patterns = motifs_for_loci(loci)
    if not patterns:
        fail(
            f"no FR4 motif is known for loci {loci}. cdr3 mode searches the heavy-chain W-G-x-G "
            f"and light-chain F-G-x-G motifs; declare loci among {sorted(FR4_MOTIFS)}."
        )
    # A locus is only recorded when the campaign declares exactly one, because a motif match is
    # weaker evidence than a J call and must not be dressed up as one. With IGH and IGK both
    # declared, which locus a bare CDR3 came from is not known, and the column stays empty.
    declared_locus = loci[0] if len(loci) == 1 else ""

    rows, failures = [], []
    counts = {"cys_trp": 0, "frame_start": 0}
    for sequence_id, sequence in iter_fasta(fasta_path):
        record, reason = extract_cdr3(sequence, patterns, min_length, max_length)
        if record is None:
            failures.append(
                {
                    "sequence_id": sequence_id,
                    "annotation_status": "extraction_failed",
                    "failure_reason": reason,
                    "locus": declared_locus,
                }
            )
            continue
        counts[record["cdr3_anchor"]] += 1
        rows.append(
            {
                "sequence_id": sequence_id,
                "sequence": sequence,
                "locus": declared_locus,
                "rev_comp": "true" if record["cdr3_frame"].startswith("-") else "false",
                "productive": "",
                "vj_in_frame": "",
                "stop_codon": "",
                "v_call": "",
                "d_call": "",
                "j_call": "",
                "v_call_ties": "",
                "j_call_ties": "",
                "v_gene": "",
                "d_gene": "",
                "j_gene": "",
                "v_identity": "",
                "junction": "",
                "junction_aa": "",
                "junction_length": "",
                "cdr1_aa": "",
                "cdr2_aa": "",
                "cdr3": record["cdr3_nt"],
                "cdr3_aa": record["cdr3_aa"],
                "cdr3_length": len(record["cdr3_aa"]),
                "sequence_vdj": "",
                "sequence_vdj_aa": "",
                "annotation_status": SUCCESS_STATUS,
                "failure_reason": "",
                "cdr3_anchor": record["cdr3_anchor"],
                "cdr3_frame": record["cdr3_frame"],
                "cdr3_motif": record["cdr3_motif"],
                "cdr3_motif_chain": MOTIF_CHAIN.get(record["cdr3_motif"][:1], ""),
            }
        )
    return rows, failures, counts


def iter_fasta(path):
    """Yield (id, sequence) pairs. Ids are the first whitespace-delimited token, as abstar does."""
    sequence_id, chunks = None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if sequence_id is not None:
                    yield sequence_id, "".join(chunks)
                sequence_id, chunks = line[1:].split()[0] if line[1:].split() else "", []
            else:
                chunks.append(line)
    if sequence_id is not None:
        yield sequence_id, "".join(chunks)


CDR3_MODE_COLUMNS = KEEP_COLUMNS + [
    "cdr3_anchor",
    "cdr3_frame",
    "cdr3_motif",
    "cdr3_motif_chain",
]


def run_cdr3_mode(fasta, total_input, loci, min_length, max_length):
    """Write node 04's three outputs from motif extraction instead of from abstar."""
    rows, failures, anchor_counts = annotate_by_motif(fasta, loci, min_length, max_length)

    with open("./outputs/annotation_failures.csv", "w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["sequence_id", "annotation_status", "failure_reason", "locus"]
        )
        writer.writeheader()
        for failure in failures:
            writer.writerow(failure)
    if failures:
        reasons = {}
        for failure in failures:
            # Ambiguity reasons carry a count suffix; group on the kind, not the instance.
            kind = failure["failure_reason"].split(":")[0]
            reasons[kind] = reasons.get(kind, 0) + 1
        warn(
            f"{len(failures)} of {total_input} sequences yielded no CDR3 ({reasons}); written to "
            "annotation_failures.csv"
        )

    if not rows:
        fail(
            f"no sequence yielded a CDR3. All {total_input} reads failed motif extraction, so "
            "nothing downstream can group reads into clonotypes. In cdr3 mode a read must carry "
            f"an FR4 motif for one of the declared loci ({loci}) with at least {min_length} "
            "residues before it. Check that the amplicon reaches FR4 and that the declared loci "
            "match the library."
        )

    with open("./outputs/annotations.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=CDR3_MODE_COLUMNS, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    anchored = anchor_counts["cys_trp"]
    unanchored = anchor_counts["frame_start"]
    if unanchored:
        warn(
            f"{unanchored} of {len(rows)} extracted segments have no 5' cysteine anchor, so "
            "their 5' boundary is where the read began, not where the germline CDR3 begins. "
            "They are comparable with each other across samples of this campaign and are NOT "
            "IMGT CDR3s. Rows carry cdr3_anchor='frame_start'."
        )
    if anchored and unanchored:
        warn(
            "this campaign mixes cysteine-anchored and unanchored segments. The same clone can "
            "appear as two clonotypes, one of each kind, because the strings differ. Expect the "
            "clonotype count to overstate the clone count."
        )

    summary = {
        "input_sequences": total_input,
        "annotated": len(rows),
        "annotation_failed": len(failures),
        "productive": 0,
        "with_cdr3_aa": len(rows),
        "by_locus": {},
        "annotation_status_counts": {
            SUCCESS_STATUS: len(rows),
            "extraction_failed": len(failures),
        },
        "annotation_mode": "cdr3",
        "germline_db": None,
        "germline_consulted": False,
        "loci": loci,
        "fr4_motifs_searched": motifs_for_loci(loci),
        "cdr3_min_length": min_length,
        "cdr3_max_length": max_length,
        "anchor_counts": anchor_counts,
        "cys_anchored_fraction": (anchored / len(rows)) if rows else 0.0,
        "constant_region_matches": 0,
        "constant_region_fraction": 0.0,
        "constant_columns_dropped": [],
        "abstar_version": None,
        "fields_not_available": [
            "v_call", "d_call", "j_call", "v_gene", "d_gene", "j_gene", "v_identity",
            "productive", "vj_in_frame", "stop_codon", "cdr1_aa", "cdr2_aa", "junction",
            "sequence_vdj", "sequence_vdj_aa",
        ],
    }
    with open("./outputs/annotation_summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)

    print(
        f"extracted {len(rows)}/{total_input} CDR3s by motif; {anchored} cysteine-anchored, "
        f"{unanchored} bounded by the read start; no germline consulted",
        flush=True,
    )


def main():
    os.makedirs("./outputs", exist_ok=True)

    campaign = read_json("./inputs/campaign.json", "campaign.json")
    germline_db = campaign.get("germline_db", "human")
    loci = campaign.get("loci", ["IGH"])
    annotation_mode = campaign.get("annotation_mode", "vdj")
    threads = int(os.environ.get("PARAM_THREADS", "0"))
    max_constant_fraction = float(os.environ.get("PARAM_MAX_CONSTANT_FRACTION", "0.01"))
    cdr3_min_length = int(os.environ.get("PARAM_CDR3_MIN_LENGTH", "5"))
    cdr3_max_length = int(os.environ.get("PARAM_CDR3_MAX_LENGTH", "40"))
    if cdr3_min_length < 1 or cdr3_max_length < cdr3_min_length:
        fail(
            f"cdr3_min_length ({cdr3_min_length}) and cdr3_max_length ({cdr3_max_length}) must "
            "satisfy 1 <= min <= max"
        )

    fasta = find_input_fasta()
    total_input = 0
    with open(fasta) as handle:
        for line in handle:
            if line.startswith(">"):
                total_input += 1
    if total_input == 0:
        fail(f"{fasta} contains no sequences. Node 03 produced nothing to annotate.")
    print(f"annotation_mode={annotation_mode} (fixed by node 01)", flush=True)
    print(f"annotating {total_input} unique sequences from {fasta}", flush=True)

    if annotation_mode == "cdr3":
        print(f"loci={loci}; no germline database is consulted in this mode", flush=True)
        run_cdr3_mode(fasta, total_input, loci, cdr3_min_length, cdr3_max_length)
        return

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
            "annotation_mode": "vdj",
            "germline_consulted": True,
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
