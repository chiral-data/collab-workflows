#!/usr/bin/env python3
"""Unit tests for the dependency-free logic in every node.

These run without fastp, abstar or any campaign data, so they can be run anywhere:

    python3 tests/test_logic.py

What they cover is the reasoning, not the plumbing: the rules that decide what a campaign can
claim, how reads become clonotypes, how enrichment and its statistics are computed, and how the
ranking orders them. The end-to-end behaviour against real tools is tested separately by
`run_pipeline.py` + `test_end_to_end.py`, which need abstar and fastp.

Every assertion that encodes a *decision* — rather than arithmetic — is written so that
breaking the decision breaks the test. See tests/README.md for which defects each one guards.
"""
import importlib.util
import io
import os
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

PASSED = 0
FAILED = []


def load(node):
    path = os.path.join(ROOT, node, "script.py")
    spec = importlib.util.spec_from_file_location(f"node_{node.replace('-', '_')}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_file(name):
    """Load a module from tests/ itself, for helpers the fixtures depend on."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), name)
    spec = importlib.util.spec_from_file_location(f"tests_{name[:-3]}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check(label, condition, detail=""):
    global PASSED
    if condition:
        PASSED += 1
    else:
        FAILED.append(f"{label}{(' — ' + detail) if detail else ''}")


def check_exits(label, callable_):
    """A node's fail() calls sys.exit(1). Assert that it does, with stdout muted."""
    stdout = sys.stdout
    sys.stdout = io.StringIO()
    try:
        callable_()
    except SystemExit as exc:
        sys.stdout = stdout
        check(label, exc.code != 0, f"exited {exc.code}, expected non-zero")
        return
    except Exception as exc:  # noqa: BLE001
        sys.stdout = stdout
        check(label, False, f"raised {type(exc).__name__} instead of exiting")
        return
    sys.stdout = stdout
    check(label, False, "did not exit")


# ---------------------------------------------------------------- node 01
n01 = load("01-ingest-campaign")

check("01 parse_loci splits and upper-cases", n01.parse_loci("igh, igk") == ["IGH", "IGK"])
check_exits("01 parse_loci refuses TR loci (licensing boundary)", lambda: n01.parse_loci("IGH,TRB"))
check_exits("01 parse_loci refuses an empty list", lambda: n01.parse_loci(""))
check("01 expected_loci_for_format vhh", n01.expected_loci_for_format("vhh") == ["IGH"])
check("01 expected_loci_for_format scfv", n01.expected_loci_for_format("scfv") == ["IGH", "IGK", "IGL"])

check("01 parse_round accepts 0", n01.parse_round("0", 2) == 0)
check("01 parse_round strips whitespace", n01.parse_round(" 3 ", 2) == 3)
check_exits("01 parse_round refuses a negative round", lambda: n01.parse_round("-1", 2))
check_exits("01 parse_round refuses a non-integer", lambda: n01.parse_round("first", 2))

check("01 validate_arm accepts naive at round 0", n01.validate_arm("naive", 0, 2) is None)
check("01 validate_arm accepts target at round 2", n01.validate_arm("target", 2, 2) is None)
check_exits("01 round 0 must be naive, not target", lambda: n01.validate_arm("target", 0, 2))
check_exits("01 naive is invalid after round 0", lambda: n01.validate_arm("naive", 1, 2))
check_exits("01 validate_arm refuses an unknown arm", lambda: n01.validate_arm("blank", 1, 2))

check("01 sample_id is the three axes", n01.sample_id(2, "target", "A") == "r2_target_A")

check(
    "01 specificity_evidence is control_arm when a control exists",
    n01.decide_specificity_evidence(["naive", "target", "control"], [0, 1, 2]) == "control_arm",
)
check(
    "01 specificity_evidence is round0_only without a control",
    n01.decide_specificity_evidence(["naive", "target"], [0, 1, 2]) == "round0_only",
)
check(
    "01 specificity_evidence is none without control or round 0",
    n01.decide_specificity_evidence(["target"], [1, 2]) == "none",
)
check(
    "01 a control arm outranks a missing round 0",
    n01.decide_specificity_evidence(["target", "control"], [1, 2]) == "control_arm",
)

def quietly(callable_):
    """Run something that prints warnings, without the warnings in the test output."""
    stdout = sys.stdout
    sys.stdout = io.StringIO()
    try:
        return callable_()
    finally:
        sys.stdout = stdout


_shape = [
    {"sample_id": "r0_naive_1", "round": 0, "arm": "naive"},
    {"sample_id": "r1_target_1", "round": 1, "arm": "target"},
]
check(
    "01 check_campaign_shape accepts rounds 0 and 1",
    quietly(lambda: n01.check_campaign_shape(_shape))[0] == [0, 1],
)
check_exits(
    "01 check_campaign_shape refuses a round-0-only campaign",
    lambda: n01.check_campaign_shape([{"sample_id": "a", "round": 0, "arm": "naive"}]),
)
check_exits(
    "01 check_campaign_shape refuses a single-round campaign",
    lambda: n01.check_campaign_shape([{"sample_id": "a", "round": 2, "arm": "target"}]),
)

# ---------------------------------------------------------------- node 02
n02 = load("02-qc-reads")

_paired = {"sample_id": "s", "paired": True, "r1_path": "a.fq", "r2_path": "b.fq"}
_single = {"sample_id": "s", "paired": False, "r1_path": "a.fq", "r2_path": ""}
_cmd_p = n02.fastp_command(_paired, "out.gz", "rep.json", 150, 4)
_cmd_s = n02.fastp_command(_single, "out.gz", "rep.json", 150, 0)
check("02 paired fastp merges", "--merge" in _cmd_p and "--merged_out" in _cmd_p)
check("02 paired fastp passes both mates", "-i" in _cmd_p and "-I" in _cmd_p)
check("02 single-end fastp does not merge", "--merge" not in _cmd_s)
check("02 single-end fastp writes -o", "-o" in _cmd_s)
check("02 threads passed when set", "--thread" in _cmd_p and _cmd_p[_cmd_p.index("--thread") + 1] == "4")
check("02 threads omitted when 0", "--thread" not in _cmd_s)
check("02 min_length is passed through", _cmd_p[_cmd_p.index("--length_required") + 1] == "150")

# Keys taken from a real fastp 1.4.0 report. In merge mode `before` counts both mates.
_report = {
    "summary": {
        "before_filtering": {"total_reads": 100},
        "after_filtering": {"total_reads": 40, "read1_mean_length": 383, "q30_rate": 0.98, "gc_content": 0.55},
    },
    "filtering_result": {"too_short_reads": 3, "low_quality_reads": 1},
    "insert_size": {"peak": 386},
}
_stats = n02.parse_fastp_report(_report, paired=True)
check("02 paired reads_in halves the mate count", _stats["reads_in"] == 50)
check("02 merge rate is merged over pairs in", abs(_stats["merge_rate"] - 0.8) < 1e-9)
check("02 single-end has no merge rate", n02.parse_fastp_report(_report, paired=False)["merge_rate"] is None)
check("02 single-end reads_in is not halved", n02.parse_fastp_report(_report, paired=False)["reads_in"] == 100)
check("02 mean length is read", _stats["mean_length"] == 383)
check("02 empty report does not divide by zero", n02.parse_fastp_report({}, paired=True)["merge_rate"] == 0.0)

check(
    "02 vhh pairing is declared, not measured",
    n02.resolve_scfv_pairing("yes", {}, 600)[0] == "yes",
)
check(
    "02 fab pairing is declared no",
    n02.resolve_scfv_pairing("no", {}, 600)[0] == "no",
)
_long = {"a": {"merge_rate": 0.9, "mean_length": 720.0}}
_short = {"a": {"merge_rate": 0.9, "mean_length": 380.0}}
check(
    "02 scfv pairing recoverable when merged reads span the linker",
    n02.resolve_scfv_pairing("measured_at_qc", _long, 600)[0] == "yes",
)
check(
    "02 scfv pairing refused when merged reads are too short",
    n02.resolve_scfv_pairing("measured_at_qc", _short, 600)[0] == "no",
)
check(
    "02 scfv pairing refused when nothing was paired",
    n02.resolve_scfv_pairing("measured_at_qc", {}, 600)[0] == "no",
)

# ---------------------------------------------------------------- node 03
n03 = load("03-dereplicate")


def _write_fastq(path, sequences):
    with open(path, "w") as handle:
        for index, sequence in enumerate(sequences):
            handle.write(f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")


with tempfile.TemporaryDirectory() as _tmp:
    _a = os.path.join(_tmp, "a.fastq")
    _b = os.path.join(_tmp, "b.fastq")
    _write_fastq(_a, ["AAAA", "AAAA", "CCCC"])
    _write_fastq(_b, ["AAAA", "GGGG"])
    check("03 iter_fastq_sequences yields every record", len(list(n03.iter_fastq_sequences(_a))) == 3)

    _seqs, _counts, _per = n03.dereplicate({"s1": _a, "s2": _b})
    check("03 dereplicate collapses duplicates", len(_seqs) == 3)
    _aaaa = [sid for sid, seq in _seqs.items() if seq == "AAAA"][0]
    check("03 counts are per sample", _counts[_aaaa] == {"s1": 2, "s2": 1})
    check("03 per-sample read totals are kept", _per["s1"]["reads"] == 3 and _per["s2"]["reads"] == 2)
    check("03 per-sample unique counts are kept", _per["s1"]["unique_sequences"] == 2)
    check("03 sequence ids are assigned in first-seen order", list(_seqs.keys()) == sorted(_seqs.keys()))

    _truncated = os.path.join(_tmp, "bad.fastq")
    with open(_truncated, "w") as handle:
        handle.write("@r0\nACGT\n+\n")
    try:
        list(n03.iter_fastq_sequences(_truncated))
        check("03 a truncated FASTQ raises", False, "no exception")
    except ValueError:
        check("03 a truncated FASTQ raises", True)

    _notfastq = os.path.join(_tmp, "bad2.fastq")
    with open(_notfastq, "w") as handle:
        handle.write(">r0\nACGT\n+\nIIII\n")
    try:
        list(n03.iter_fastq_sequences(_notfastq))
        check("03 a FASTA passed as FASTQ raises", False, "no exception")
    except ValueError:
        check("03 a FASTA passed as FASTQ raises", True)

# ---------------------------------------------------------------- node 04
n04 = load("04-annotate")

check("04 constant-region columns are never kept", not set(n04.CONSTANT_COLUMNS) & set(n04.KEEP_COLUMNS))
check("04 success status matches abstar 1.1.0", n04.SUCCESS_STATUS == "annotated")
check("04 tie columns are carried, not dropped", "v_call_ties" in n04.KEEP_COLUMNS and "j_call_ties" in n04.KEEP_COLUMNS)
check("04 tie columns are flattened for CSV", set(n04.LIST_COLUMNS) <= set(n04.KEEP_COLUMNS))
check("04 required columns are a subset of kept", set(n04.REQUIRED_COLUMNS) <= set(n04.KEEP_COLUMNS))

# ---- cdr3 mode: the motif rule --------------------------------------------------------------
check("04 translate reads the standard code", n04.translate("ATGTGGGGCCAAGGC") == "MWGQG")
check("04 translate marks stops", n04.translate("ATGTAA") == "M*")
check("04 translate marks an N codon X, not a guess", n04.translate("ATGNTG") == "MX")
check("04 translate ignores a partial trailing codon", n04.translate("ATGTG") == "M")
check("04 reverse_complement round-trips", n04.reverse_complement(n04.reverse_complement("ACGTN")) == "ACGTN")
check("04 reverse_complement is not just a reverse", n04.reverse_complement("AAAA") == "TTTT")
check("04 IGH searches the Trp motif", n04.motifs_for_loci(["IGH"]) == ["WG.G"])
check("04 light loci collapse to one Phe motif", n04.motifs_for_loci(["IGK", "IGL"]) == ["FG.G"])
check("04 both chains search both motifs", n04.motifs_for_loci(["IGH", "IGK"]) == ["WG.G", "FG.G"])
check("04 an unknown locus contributes no motif", n04.motifs_for_loci(["TRB"]) == [])

# The real read that defeated vdj mode: SRR7726452 (SRP158510, E1_R1 target), 76 nt of CDR H3
# plus FR4 with no FR1-FR3. vdj mode annotated 0 of 2000 such reads; this is the case the mode
# exists for, so the expected CDR3 is written out in full rather than described.
_real = "NGTATATTGCGCGCGTGACCCGGGTCATCAGACTGACTGGGCTGACTGGGACGACTTCGACTACTGGGGTCAAGGC"
_rec, _why = n04.extract_cdr3(_real, ["WG.G"], 5, 40)
check(
    "04 the real SRR7726452 read yields its CDR H3",
    _rec is not None and _rec["cdr3_aa"] == "ARDPGHQTDWADWDDFDY",
    f"got {_rec and _rec['cdr3_aa']!r}, reason {_why!r}",
)
check(
    "04 that read's 5' boundary is the conserved cysteine",
    _rec is not None and _rec["cdr3_anchor"] == "cys_trp",
    f"got {_rec and _rec['cdr3_anchor']!r}",
)
check("04 the matched motif is recorded", _rec is not None and _rec["cdr3_motif"] == "WGQG")
check(
    "04 the CDR3 nucleotides are the segment, not the whole read",
    _rec is not None and n04.translate(_rec["cdr3_nt"]) == "ARDPGHQTDWADWDDFDY",
)

# A read with no FR4 motif at all is a stated failure, not an empty success.
_none, _why = n04.extract_cdr3("ATGATGATGATGATGATGATGATG", ["WG.G"], 5, 40)
check("04 no FR4 motif is a named reason", _none is None and _why == "no_fr4_motif", f"got {_why!r}")

# A light-chain read is invisible unless its motif was asked for — node 01 warns about exactly
# this when a Fab campaign declares IGH alone.
_light_nt = "TGTCAGCAGTATGATAATCTGCCGCTGACCTTTGGCCAGGGC"   # C QQYDNLPLT FGQG
_hit_h, _ = n04.extract_cdr3(_light_nt, ["WG.G"], 5, 40)
_hit_l, _ = n04.extract_cdr3(_light_nt, ["FG.G"], 5, 40)
check("04 a light-chain read is missed by the heavy motif", _hit_h is None)
check(
    "04 a light-chain read is found by the Phe motif",
    _hit_l is not None and _hit_l["cdr3_aa"] == "QQYDNLPLT",
    f"got {_hit_l and _hit_l['cdr3_aa']!r}",
)

# No cysteine in range: the segment is bounded by the read, and says so.
_unanchored_nt = "GATAATCTGCCGCTGACCTGGGGCCAAGGC"   # DNLPLT WGQG, no C upstream
_ua, _ = n04.extract_cdr3(_unanchored_nt, ["WG.G"], 5, 40)
check(
    "04 a read with no cysteine is anchored at the read start",
    _ua is not None and _ua["cdr3_anchor"] == "frame_start" and _ua["cdr3_aa"] == "DNLPLT",
    f"got {_ua and (_ua['cdr3_aa'], _ua['cdr3_anchor'])}",
)

# An unanchored segment longer than max_length is refused rather than trimmed to look plausible:
# a read that long does contain FR3, so the cysteine should have been found.
_long, _why = n04.extract_cdr3("GAT" * 30 + "TGGGGCCAAGGC", ["WG.G"], 5, 10)
check(
    "04 an over-long unanchored segment is refused, not truncated",
    _long is None, f"got {_long and _long['cdr3_aa']!r}",
)

# Two different cysteine-anchored segments is genuine ambiguity. Picking one would be the
# fabricated certainty this node exists to avoid.
_amb_nt = "TGTGATAATCTGTGGGGCCAAGGC" + "TGTGCGCGTTATTATTGGGGCAAAGGC"
_ambig, _why = n04.extract_cdr3(_amb_nt, ["WG.G"], 3, 40)
check(
    "04 two different anchored segments are refused as ambiguous",
    _ambig is None and _why.startswith("ambiguous_"),
    f"got {_ambig and _ambig['cdr3_aa']!r}, reason {_why!r}",
)

# A stop codon inside the candidate means the wrong frame, so that frame contributes nothing.
check(
    "04 a segment containing a stop codon is not a CDR3",
    all("*" not in c["cdr3_aa"] for c in n04.cdr3_candidates(_real, ["WG.G"], 5, 40)),
)
check(
    "04 cdr3 mode declares the fields it cannot fill",
    set(n04.CDR3_MODE_COLUMNS) > set(n04.KEEP_COLUMNS) and "cdr3_anchor" in n04.CDR3_MODE_COLUMNS,
)

# ---------------------------------------------------------------- node 05
n05 = load("05-clonotype")

_row = {"cdr3_aa": "ARWGY", "v_gene": "IGHV3-23", "j_gene": "IGHJ4"}
check("05 cdr3_aa_vj keys on CDR3 plus V and J", n05.clonotype_key(_row, "cdr3_aa_vj") == ("ARWGY", "IGHV3-23", "IGHJ4"))
check("05 cdr3_aa keys on CDR3 alone", n05.clonotype_key(_row, "cdr3_aa") == ("ARWGY",))
check("05 an empty anchor is empty, not invented", n05.resolve_anchor([{"cdr3_anchor": ""}]) == "")
check(
    "05 a single anchor value carries through",
    n05.resolve_anchor([{"cdr3_anchor": "cys_trp"}, {"cdr3_anchor": "cys_trp"}]) == "cys_trp",
)
check(
    "05 disagreeing members are 'mixed', not the majority",
    n05.resolve_anchor(
        [{"cdr3_anchor": "cys_trp"}, {"cdr3_anchor": "cys_trp"}, {"cdr3_anchor": "frame_start"}]
    ) == "mixed",
)
check("05 a missing CDR3 has no key", n05.clonotype_key({"cdr3_aa": ""}, "cdr3_aa") is None)
check("05 CDR3 is upper-cased before keying", n05.clonotype_key({"cdr3_aa": "arw"}, "cdr3_aa") == ("ARW",))
check(
    "05 different V genes split under cdr3_aa_vj",
    n05.clonotype_key(_row, "cdr3_aa_vj") != n05.clonotype_key({**_row, "v_gene": "IGHV1-2"}, "cdr3_aa_vj"),
)
check(
    "05 different V genes merge under cdr3_aa",
    n05.clonotype_key(_row, "cdr3_aa") == n05.clonotype_key({**_row, "v_gene": "IGHV1-2"}, "cdr3_aa"),
)

check("05 entropy of one clone is zero", n05.shannon_entropy([10]) == 0.0)
check("05 entropy of an empty sample is zero", n05.shannon_entropy([]) == 0.0)
check("05 entropy rises with evenness", n05.shannon_entropy([5, 5]) > n05.shannon_entropy([9, 1]))
check("05 evenness of a flat sample is 1", abs(n05.evenness([4, 4, 4]) - 1.0) < 1e-9)
check("05 evenness of one clone is 0", n05.evenness([7]) == 0.0)
check("05 top1_fraction", abs(n05.top_fraction([7, 3], 1) - 0.7) < 1e-9)
check("05 top_fraction of an empty sample is 0", n05.top_fraction([], 1) == 0.0)

_annotations = [
    {"sequence_id": "s1", "cdr3_aa": "ARWGY", "v_gene": "V1", "j_gene": "J1", "locus": "IGH",
     "sequence_vdj_aa": "QVQ", "sequence_vdj": "CAG", "productive": "True"},
    {"sequence_id": "s2", "cdr3_aa": "ARWGY", "v_gene": "V1", "j_gene": "J1", "locus": "IGH",
     "sequence_vdj_aa": "QVQ", "sequence_vdj": "CAA", "productive": "True"},
    {"sequence_id": "s3", "cdr3_aa": "KKTTY", "v_gene": "V2", "j_gene": "J1", "locus": "IGH",
     "sequence_vdj_aa": "EVE", "sequence_vdj": "GAG", "productive": "False"},
    {"sequence_id": "s4", "cdr3_aa": "", "v_gene": "V2", "j_gene": "J1", "locus": "IGH",
     "sequence_vdj_aa": "", "sequence_vdj": "", "productive": "False"},
]
_seq_counts = {"s1": {"A": 10}, "s2": {"A": 90}, "s3": {"A": 5}, "s4": {"A": 1}}
_clones, _skipped = n05.build_clonotypes(_annotations, _seq_counts, "cdr3_aa_vj")
check("05 error-split records re-join at clonotyping", len(_clones) == 2)
check("05 a CDR3-less annotation is skipped and counted", _skipped == 1)
check("05 clonotypes sort by total count", _clones[0]["total_count"] == 100)
check(
    "05 the representative is the most abundant member",
    _clones[0]["representative"]["sequence_id"] == "s2",
)
check("05 member count is kept", _clones[0]["n_sequences"] == 2)
check("05 productive members are counted separately", _clones[1]["n_productive_sequences"] == 0)
check("05 clonotype ids are assigned in rank order", _clones[0]["clonotype_id"] == "clone000001")

_diversity = n05.per_sample_diversity(_clones, ["A"])
check("05 diversity counts only present clonotypes", _diversity["A"]["n_clonotypes"] == 2)
check("05 diversity reads match the counts", _diversity["A"]["reads"] == 105)

# a deterministic representative when counts tie
_tie = [
    {"sequence_id": "zz", "cdr3_aa": "AA", "v_gene": "V", "j_gene": "J", "locus": "IGH",
     "sequence_vdj_aa": "A", "sequence_vdj": "A", "productive": "True"},
    {"sequence_id": "aa", "cdr3_aa": "AA", "v_gene": "V", "j_gene": "J", "locus": "IGH",
     "sequence_vdj_aa": "A", "sequence_vdj": "A", "productive": "True"},
]
_tied, _ = n05.build_clonotypes(_tie, {"zz": {"S": 5}, "aa": {"S": 5}}, "cdr3_aa_vj")
check("05 tied representatives break on sequence id", _tied[0]["representative"]["sequence_id"] == "aa")

# ---------------------------------------------------------------- node 06
n06 = load("06-enrichment")

check("06 smoothed frequency adds one to both sides", n06.smoothed_frequency(0, 0) == 1.0)
check("06 smoothed frequency is monotone in count", n06.smoothed_frequency(5, 100) > n06.smoothed_frequency(4, 100))
check("06 smoothed frequency falls as depth grows", n06.smoothed_frequency(5, 1000) < n06.smoothed_frequency(5, 100))

check("06 BH on an empty list", n06.benjamini_hochberg([]) == [])
_bh = n06.benjamini_hochberg([0.01, 0.02, 0.03, 0.9])
check("06 BH preserves input order", len(_bh) == 4)
check("06 BH never lowers a p-value", all(a >= b for a, b in zip(_bh, [0.01, 0.02, 0.03, 0.9])))
check("06 BH is monotone in rank", _bh[0] <= _bh[1] <= _bh[2] <= _bh[3])
check("06 BH caps at 1", all(value <= 1.0 for value in n06.benjamini_hochberg([0.9, 0.95, 0.99])))
check("06 BH of a single p-value is itself", abs(n06.benjamini_hochberg([0.04])[0] - 0.04) < 1e-12)

check("06 Fisher finds a clear enrichment", n06.fisher_greater(50, 50, 1, 99) < 0.001)
check("06 Fisher finds nothing in a balanced table", n06.fisher_greater(50, 50, 50, 50) > 0.1)
check("06 Fisher is one-sided", n06.fisher_greater(1, 99, 50, 50) > 0.9)

_campaign = {
    "has_round0": True,
    "selected_rounds": [1, 2],
    "final_round": 2,
    "samples": [
        {"sample_id": "r0_naive_1", "round": 0, "arm": "naive"},
        {"sample_id": "r2_target_1", "round": 2, "arm": "target"},
        {"sample_id": "r2_target_2", "round": 2, "arm": "target"},
        {"sample_id": "r2_control_1", "round": 2, "arm": "control"},
    ],
}
check("06 baseline is round 0 when one exists", n06.choose_enrichment_basis(_campaign) == (0, "vs_round0"))
check(
    "06 baseline falls back to the first selected round, and says so",
    n06.choose_enrichment_basis({**_campaign, "has_round0": False}) == (1, "vs_round1"),
)
check("06 samples_for filters by arm", len(n06.samples_for(_campaign, round_number=2, arm="target")) == 2)
check("06 samples_for filters by round", len(n06.samples_for(_campaign, round_number=0)) == 1)

_counts = {"c1": {"r0_naive_1": 1, "r2_target_1": 60, "r2_target_2": 2}}
_totals = {"r0_naive_1": 100, "r2_target_1": 100, "r2_target_2": 100}
_base = [{"sample_id": "r0_naive_1"}]
_final = [{"sample_id": "r2_target_1"}, {"sample_id": "r2_target_2"}]
check(
    "06 concordance catches a one-replicate burst",
    n06.replicate_concordance(_counts, _totals, "c1", _base, _final) == 0.5,
)
check(
    "06 concordance is None with a single replicate",
    n06.replicate_concordance(_counts, _totals, "c1", _base, [{"sample_id": "r2_target_1"}]) is None,
)
# A final replicate that produced no assigned reads must not vote "enriched". Before the fix
# its smoothed frequency was (0+1)/(0+1) = 1.0, which beat any baseline by more than the fold
# threshold, so a dead replicate counted as enriched for every clonotype and flipped a
# one-replicate burst to "reproducible". See tests/README.md.
_dead_totals = {"r0_naive_1": 10000, "r2_target_1": 10000, "r2_target_2": 10000}
_dead_final = _final + [{"sample_id": "r2_target_3"}]
_dead_counts = {"c3": {"r0_naive_1": 0, "r2_target_1": 50, "r2_target_2": 0}}
_dead_result = quietly(
    lambda: n06.replicate_concordance(_dead_counts, _dead_totals, "c3", _base, _dead_final)
)
check(
    "06 a replicate with no assigned reads is excluded from concordance",
    _dead_result == 0.5,
    f"got {_dead_result}, expected 0.5 (1 of 2 usable replicates, not 2 of 3)",
)
check(
    "06 concordance is None when fewer than two replicates survive the filter",
    quietly(
        lambda: n06.replicate_concordance(
            _dead_counts,
            {"r0_naive_1": 10000, "r2_target_1": 10000},
            "c3",
            _base,
            _dead_final,
        )
    )
    is None,
)

_both = {"c2": {"r0_naive_1": 1, "r2_target_1": 60, "r2_target_2": 55}}
check(
    "06 concordance is 1.0 when every replicate agrees",
    n06.replicate_concordance(_both, _totals, "c2", _base, _final) == 1.0,
)

# ---------------------------------------------------------------- node 07
n07 = load("07-rank-and-export")

check("07 IGH is heavy", n07.chain_for_locus("IGH") == "heavy")
check("07 IGK and IGL are light", n07.chain_for_locus("IGK") == "light" and n07.chain_for_locus("IGL") == "light")
# This returned "light" for anything that was not IGH, which turned cdr3 mode's deliberately
# empty locus into a light-chain claim on every ranked row.
check("07 an empty locus is unknown, not light", n07.chain_for_locus("") == "unknown")
check("07 an unrecognised locus is unknown, not light", n07.chain_for_locus("IGZ") == "unknown")

check(
    "07 a dead replicate does not make a one-replicate burst reproducible",
    not n07.is_reproducible({"replicate_concordance": _dead_result}),
    f"concordance {_dead_result} must not read as reproducible",
)

check("07 heavy locus maps to vh", n07.chain_for_locus("IGH") == "heavy")
check("07 kappa maps to vl", n07.chain_for_locus("IGK") == "light")
check("07 lambda maps to vl", n07.chain_for_locus("IGL") == "light")

check("07 a full-concordance clone is reproducible", n07.is_reproducible({"replicate_concordance": "1.0"}))
check("07 a half-concordance clone is not reproducible", not n07.is_reproducible({"replicate_concordance": "0.5"}))
check("07 a zero-concordance clone is not reproducible", not n07.is_reproducible({"replicate_concordance": "0"}))
check("07 an untested single replicate is not held against a clone", n07.is_reproducible({"replicate_concordance": ""}))


def _row_for(**kwargs):
    base = {
        "clonotype_id": "c", "ranked": "True", "control_significant": "False",
        "control_contrast_q": "1", "enrichment": "1", "replicate_concordance": "1.0",
        "final_target_count": "10",
    }
    base.update(kwargs)
    return base


check(
    "07 above the count floor outranks below it",
    n07.rank_key(_row_for(ranked="True"), True) < n07.rank_key(_row_for(ranked="False", enrichment="999"), True),
)
check(
    "07 control significance outranks raw enrichment",
    n07.rank_key(_row_for(control_significant="True", enrichment="2"), True)
    < n07.rank_key(_row_for(control_significant="False", enrichment="900"), True),
)
check(
    "07 a reproducible significant clone outranks a non-reproducible one",
    n07.rank_key(_row_for(control_significant="True", replicate_concordance="1.0"), True)
    < n07.rank_key(_row_for(control_significant="True", replicate_concordance="0.5", enrichment="900"), True),
)
check(
    "07 enrichment breaks ties among equals",
    n07.rank_key(_row_for(enrichment="50"), True) < n07.rank_key(_row_for(enrichment="5"), True),
)
check(
    "07 significance is ignored where there is no control arm",
    n07.rank_key(_row_for(control_significant="True", enrichment="1"), False)
    > n07.rank_key(_row_for(control_significant="False", enrichment="9"), False),
)
check(
    "07 clonotype id makes the order deterministic",
    n07.rank_key(_row_for(clonotype_id="a"), True) < n07.rank_key(_row_for(clonotype_id="b"), True),
)

_panel = n07.panel_row(
    _row_for(clonotype_id="clone1", specificity_evidence="round0_only"),
    {"locus": "IGH", "representative_vdj_aa": "QVQLV"},
    1,
)
check("07 a heavy chain fills vh", _panel["vh"] == "QVQLV")
check("07 a heavy chain leaves vl empty", _panel["vl"] == "")
check("07 the panel carries the specificity declaration", _panel["specificity_evidence"] == "round0_only")
check("07 the panel uses 039's clone_id key", "clone_id" in _panel and _panel["clone_id"] == "clone1")
_light = n07.panel_row(_row_for(), {"locus": "IGK", "representative_vdj_aa": "DIQMT"}, 1)
check("07 a light chain fills vl and not vh", _light["vl"] == "DIQMT" and _light["vh"] == "")
check("07 039's three required columns lead the panel", n07.PANEL_FIELDS[:3] == ["clone_id", "vh", "vl"])
check("07 the panel never invents a partner chain", not (_panel["vh"] and _panel["vl"]))

# ---------------------------------------------------------------- node 08
n08 = load("08-report")

check("08 esc escapes HTML", n08.esc("<b>&</b>") == "&lt;b&gt;&amp;&lt;/b&gt;")
check("08 esc handles None", n08.esc(None) == "")
check("08 an empty chart degrades to a message", "No data" in n08.line_chart([]))
_svg = n08.line_chart([("a", [(0, 0.1), (1, 0.5)])])
check("08 a chart renders SVG", _svg.startswith("<svg") and "polyline" in _svg)
check("08 a log chart does not divide by zero", "<svg" in n08.line_chart([("a", [(0, 0.0), (1, 0.5)])], log_y=True))
check("08 a flat series still renders", "<svg" in n08.line_chart([("a", [(0, 1.0), (1, 1.0)])]))
check("08 table escapes its cells", "&lt;x&gt;" in n08.table(["h"], [["<x>"]]))
check("08 every evidence level has text", set(n08.EVIDENCE_TEXT) == {"control_arm", "round0_only", "none"})
check(
    "08 the no-control banner is a warning",
    n08.EVIDENCE_TEXT["round0_only"][0] == "warn" and n08.EVIDENCE_TEXT["none"][0] == "warn",
)
check("08 the control-arm banner is not a warning", n08.EVIDENCE_TEXT["control_arm"][0] == "ok")

_samples = [
    {"sample_id": "r0_naive_1", "round": 0, "arm": "naive"},
    {"sample_id": "r1_target_1", "round": 1, "arm": "target"},
]
_div = {
    "r0_naive_1": {"evenness": 0.9, "n_clonotypes": 100},
    "r1_target_1": {"evenness": 0.3, "n_clonotypes": 10},
}
_even, _rich = n08.build_diversity_series(_div, _samples)
check("08 diversity series are grouped by arm", len(_even) == 2 and len(_rich) == 2)
_traj = n08.build_trajectories(
    [{"clonotype_id": "c1", "sample_id": "r1_target_1", "count": "5"}], _samples, ["c1"]
)
check("08 trajectories are built per clonotype", _traj and _traj[0][0] == "c1")

# ---------------------------------------------------------------- the fixture builder
# The CDR3-amplicon cutter decides what scenario D is actually testing, so a silent bug in it
# would quietly turn that scenario into a test of something else. It is pure and needs no abstar.
_mc = load_file("make_campaign.py")
check(
    "fixture the amplicon spans cysteine, CDR3 and FR4",
    _mc.cdr3_amplicon("AAACCCTGTGCGCGTGATTATTGGGGCCAAGGCACC", "GCGCGTGATTAT")
    == "TGTGCGCGTGATTATTGGGGCCAAGGC",
)
check(
    "fixture a CDR3 that is not in the sequence yields no amplicon",
    _mc.cdr3_amplicon("AAACCCTGTGCGCGT", "TTTTTT") is None,
)
check(
    "fixture a CDR3 too close to an end yields no amplicon, not a truncated one",
    _mc.cdr3_amplicon("TGTGCGCGT", "GCGCGT") is None,
)

# ---------------------------------------------------------------- report
print()
for failure in FAILED:
    print(f"FAIL: {failure}")
print(f"\n{PASSED} checks passed, {len(FAILED)} failed")
sys.exit(1 if FAILED else 0)
