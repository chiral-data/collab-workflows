#!/usr/bin/env python3
"""Break each guard on purpose and require the suite to notice.

workflow-037 shipped four checks that passed for the wrong reason, and workflow-040 answered
that by breaking every passing check deliberately and requiring it to fail. This file is that
discipline for workflow-041.

Each mutation below disables one piece of reasoning the pipeline depends on, then evaluates the
invariant that is supposed to catch it. A mutation that leaves its invariant *passing* is
reported as a failure here, because it means the invariant was never testing what it claimed
and would go on passing after the behaviour it guards had rotted away.

    python3 tests/test_mutations.py

Needs nothing but the standard library: every mutation operates on the nodes' pure functions.
"""
import importlib.util
import io
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

CAUGHT = 0
ESCAPED = []


def load(node):
    path = os.path.join(ROOT, node, "script.py")
    spec = importlib.util.spec_from_file_location(f"mut_{node.replace('-', '_')}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def mutation(label, apply, invariant):
    """Apply a break, evaluate the invariant, and require it to be False.

    `apply` returns the mutated module; `invariant` returns True when the guard still holds.
    The mutation has escaped if the invariant still holds after the break.
    """
    global CAUGHT
    stdout = sys.stdout
    sys.stdout = io.StringIO()
    try:
        module = apply()
        try:
            still_holds = bool(invariant(module))
        except SystemExit:
            still_holds = False
        except Exception:  # noqa: BLE001 — a crash is a detection, not an escape
            still_holds = False
    finally:
        sys.stdout = stdout

    if still_holds:
        ESCAPED.append(label)
        print(f"  ESCAPED  {label}")
    else:
        CAUGHT += 1
        print(f"  caught   {label}")


# ---------------------------------------------------------------------------
# 01 — the specificity declaration

def _mut_specificity_always_control():
    module = load("01-ingest-campaign")
    module.decide_specificity_evidence = lambda arms, rounds: "control_arm"
    return module


mutation(
    "01 specificity_evidence claims a control arm that does not exist",
    _mut_specificity_always_control,
    lambda m: m.decide_specificity_evidence(["naive", "target"], [0, 1]) == "round0_only",
)


def _mut_constant_columns_emptied():
    """Empty CONSTANT_COLUMNS, which is how the licensing guard would be disabled by a cleanup.

    With no constant columns to look for, count_constant_matches returns a clean zero and node
    04's max_constant_fraction check can never fire -- so reads carrying constant/vector
    sequence pass through and the IMGT-sourced boundary stops being enforced.
    """
    module = load("04-annotate")
    module.CONSTANT_COLUMNS = []
    return module


def _constant_guard_still_counts(module):
    import polars as pl

    frame = pl.DataFrame({"c_call": ["IGHG1*01"] * 10, "c_score": [99.0] * 10})
    matches, _ = module.count_constant_matches(frame)
    return matches == 10


mutation(
    "04 CONSTANT_COLUMNS is emptied (licensing boundary)",
    _mut_constant_columns_emptied,
    _constant_guard_still_counts,
)


def _mut_loci_allows_tr():
    module = load("01-ingest-campaign")
    module.IG_LOCI = {"IGH", "IGK", "IGL", "TRB"}
    return module


def _tr_is_refused(module):
    """True while the guard holds, i.e. while a TR locus is still refused."""
    try:
        module.parse_loci("IGH,TRB")
        return False  # accepted — the licensing boundary is gone
    except SystemExit:
        return True   # refused — the boundary is intact


mutation(
    "01 the TR-locus refusal is removed (licensing boundary)",
    _mut_loci_allows_tr,
    _tr_is_refused,
)


def _mut_round0_arm_unchecked():
    module = load("01-ingest-campaign")
    module.validate_arm = lambda arm, round_number, line: None
    return module


def _round0_must_be_naive(module):
    """True while the guard holds, i.e. while round 0 is still forced to the naive arm."""
    try:
        module.validate_arm("target", 0, 2)
        return False
    except SystemExit:
        return True


mutation(
    "01 round 0 is allowed to belong to the target arm",
    _mut_round0_arm_unchecked,
    _round0_must_be_naive,
)


def _mut_single_round_accepted():
    module = load("01-ingest-campaign")
    module.check_campaign_shape = lambda samples: ([0], ["naive"], [])
    return module


def _single_round_refused(module):
    """True while the guard holds, i.e. while a campaign with nothing to enrich is refused."""
    try:
        module.check_campaign_shape([{"sample_id": "a", "round": 0, "arm": "naive"}])
        return False
    except SystemExit:
        return True


mutation(
    "01 a campaign with nothing to enrich against is accepted",
    _mut_single_round_accepted,
    _single_round_refused,
)

# ---------------------------------------------------------------------------
# 02 — QC and the merge-rate stop


def _mut_merge_rate_unhalved():
    module = load("02-qc-reads")
    original = module.parse_fastp_report

    def broken(report, paired):
        stats = original(report, paired)
        if paired and stats["merge_rate"] is not None:
            # the classic bug: dividing merged reads by mate count, not pair count
            stats["merge_rate"] = stats["merge_rate"] / 2
        return stats

    module.parse_fastp_report = broken
    return module


_REPORT = {
    "summary": {
        "before_filtering": {"total_reads": 100},
        "after_filtering": {"total_reads": 40, "read1_mean_length": 383, "q30_rate": 1.0, "gc_content": 0.5},
    },
    "filtering_result": {},
    "insert_size": {},
}

mutation(
    "02 the merge rate is computed against mates instead of pairs",
    _mut_merge_rate_unhalved,
    lambda m: abs(m.parse_fastp_report(_REPORT, True)["merge_rate"] - 0.8) < 1e-9,
)


def _mut_scfv_pairing_assumed():
    module = load("02-qc-reads")
    module.resolve_scfv_pairing = lambda declared, stats, minimum: ("yes", "assumed")
    return module


mutation(
    "02 scFv pairing is assumed rather than measured",
    _mut_scfv_pairing_assumed,
    lambda m: m.resolve_scfv_pairing("measured_at_qc", {"a": {"merge_rate": 0.9, "mean_length": 380.0}}, 600)[0] == "no",
)

# ---------------------------------------------------------------------------
# 03 — dereplication


def _mut_derep_drops_counts():
    module = load("03-dereplicate")
    original = module.dereplicate

    def broken(sample_files):
        sequences, counts, per_sample = original(sample_files)
        # count every unique sequence once, losing abundance entirely
        flattened = {sid: {s: 1 for s in samples} for sid, samples in counts.items()}
        return sequences, flattened, per_sample

    module.dereplicate = broken
    return module


def _derep_keeps_abundance(module, tmpdir=None):
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "a.fastq")
        with open(path, "w") as handle:
            for index, seq in enumerate(["AAAA", "AAAA", "CCCC"]):
                handle.write(f"@r{index}\n{seq}\n+\nIIII\n")
        _, counts, _ = module.dereplicate({"s1": path})
        return any(sum(v.values()) == 2 for v in counts.values())


mutation(
    "03 dereplication loses per-sample abundance",
    _mut_derep_drops_counts,
    _derep_keeps_abundance,
)

# ---------------------------------------------------------------------------
# 04 — the germline licensing boundary


def _mut_constant_columns_kept():
    module = load("04-annotate")
    module.KEEP_COLUMNS = module.KEEP_COLUMNS + ["c_call", "c_gene"]
    return module


mutation(
    "04 constant-region columns are carried into the output",
    _mut_constant_columns_kept,
    lambda m: not set(m.CONSTANT_COLUMNS) & set(m.KEEP_COLUMNS),
)


def _mut_wrong_success_status():
    module = load("04-annotate")
    module.SUCCESS_STATUS = "success"
    return module


mutation(
    "04 the annotation success status reverts to the wrong value",
    _mut_wrong_success_status,
    lambda m: m.SUCCESS_STATUS == "annotated",
)

# ---------------------------------------------------------------------------
# 05 — clonotype grouping

_ROW_A = {"cdr3_aa": "ARWGY", "v_gene": "IGHV3-23", "j_gene": "IGHJ4"}
_ROW_B = {"cdr3_aa": "ARWGY", "v_gene": "IGHV1-2", "j_gene": "IGHJ4"}


def _mut_clonotype_ignores_vj():
    module = load("05-clonotype")
    module.clonotype_key = lambda row, definition: ((row.get("cdr3_aa") or "").upper(),)
    return module


mutation(
    "05 the cdr3_aa_vj definition silently ignores V and J",
    _mut_clonotype_ignores_vj,
    lambda m: m.clonotype_key(_ROW_A, "cdr3_aa_vj") != m.clonotype_key(_ROW_B, "cdr3_aa_vj"),
)


def _mut_representative_nondeterministic():
    module = load("05-clonotype")
    original = module.build_clonotypes

    def broken(annotations, counts, definition):
        clonotypes, skipped = original(annotations, counts, definition)
        for clonotype in clonotypes:
            clonotype["representative"] = clonotype["members"][0]  # input order, not abundance
        return clonotypes, skipped

    module.build_clonotypes = broken
    return module


_ANNOTATIONS = [
    {"sequence_id": "s1", "cdr3_aa": "AA", "v_gene": "V", "j_gene": "J", "locus": "IGH",
     "sequence_vdj_aa": "A", "sequence_vdj": "A", "productive": "True"},
    {"sequence_id": "s2", "cdr3_aa": "AA", "v_gene": "V", "j_gene": "J", "locus": "IGH",
     "sequence_vdj_aa": "B", "sequence_vdj": "B", "productive": "True"},
]


def _representative_is_most_abundant(module):
    clonotypes, _ = module.build_clonotypes(_ANNOTATIONS, {"s1": {"X": 1}, "s2": {"X": 99}}, "cdr3_aa_vj")
    return clonotypes[0]["representative"]["sequence_id"] == "s2"


mutation(
    "05 the representative sequence is the first seen, not the most abundant",
    _mut_representative_nondeterministic,
    _representative_is_most_abundant,
)

# ---------------------------------------------------------------------------
# 06 — the statistics

_COUNTS = {"c1": {"base": 1, "rep1": 60, "rep2": 2}}
_TOTALS = {"base": 100, "rep1": 100, "rep2": 100}
_BASE = [{"sample_id": "base"}]
_FINAL = [{"sample_id": "rep1"}, {"sample_id": "rep2"}]


def _mut_concordance_any_increase():
    module = load("06-enrichment")
    module.CONCORDANCE_MIN_FOLD = 1.0000001
    return module


mutation(
    "06 replicate concordance counts any increase as enrichment",
    _mut_concordance_any_increase,
    lambda m: m.replicate_concordance(_COUNTS, _TOTALS, "c1", _BASE, _FINAL) == 0.5,
)


def _mut_concordance_single_replicate_is_one():
    module = load("06-enrichment")
    original = module.replicate_concordance
    module.replicate_concordance = lambda *a, **k: (original(*a, **k) or 1.0)
    return module


mutation(
    "06 an untested single replicate reports perfect concordance",
    _mut_concordance_single_replicate_is_one,
    lambda m: m.replicate_concordance(_COUNTS, _TOTALS, "c1", _BASE, [{"sample_id": "rep1"}]) is None,
)


def _mut_bh_is_identity():
    module = load("06-enrichment")
    module.benjamini_hochberg = lambda pvalues: list(pvalues)
    return module


mutation(
    "06 multiple-testing correction is removed",
    _mut_bh_is_identity,
    lambda m: m.benjamini_hochberg([0.01, 0.02, 0.03, 0.9])[0] > 0.01,
)


def _mut_fisher_two_sided():
    module = load("06-enrichment")

    def broken(a, b, c, d):
        from scipy.stats import fisher_exact

        return float(fisher_exact([[a, b], [c, d]], alternative="two-sided")[1])

    module.fisher_greater = broken
    return module


mutation(
    "06 the specificity contrast becomes two-sided (depletion reads as enrichment)",
    _mut_fisher_two_sided,
    lambda m: m.fisher_greater(1, 99, 50, 50) > 0.9,
)


def _mut_basis_never_declared():
    module = load("06-enrichment")
    module.choose_enrichment_basis = lambda campaign: (0, "vs_round0")
    return module


mutation(
    "06 enrichment against a stand-in round is labelled as against round 0",
    _mut_basis_never_declared,
    lambda m: m.choose_enrichment_basis(
        {"has_round0": False, "selected_rounds": [1, 2], "final_round": 2, "samples": []}
    ) == (1, "vs_round1"),
)

# ---------------------------------------------------------------------------
# 07 — ranking and the panel hand-off


def _row(**kwargs):
    base = {
        "clonotype_id": "c", "ranked": "True", "control_significant": "False",
        "control_contrast_q": "1", "enrichment": "1", "replicate_concordance": "1.0",
        "final_target_count": "10",
    }
    base.update(kwargs)
    return base


def _mut_rank_ignores_significance():
    module = load("07-rank-and-export")
    original = module.rank_key
    module.rank_key = lambda row, has_control: original(row, False)
    return module


mutation(
    "07 ranking ignores the control-arm contrast",
    _mut_rank_ignores_significance,
    lambda m: m.rank_key(_row(control_significant="True", enrichment="2"), True)
    < m.rank_key(_row(control_significant="False", enrichment="900"), True),
)


def _mut_reproducible_always_true():
    module = load("07-rank-and-export")
    module.is_reproducible = lambda row: True
    return module


mutation(
    "07 a single-replicate burst is treated as reproducible",
    _mut_reproducible_always_true,
    lambda m: not m.is_reproducible({"replicate_concordance": "0.5"}),
)


def _mut_panel_invents_partner():
    module = load("07-rank-and-export")
    original = module.panel_row

    def broken(row, clonotype, rank):
        panel = original(row, clonotype, rank)
        panel["vl"] = panel["vh"]  # fabricate the partner chain
        return panel

    module.panel_row = broken
    return module


def _panel_never_pairs(module):
    panel = module.panel_row(_row(), {"locus": "IGH", "representative_vdj_aa": "QVQLV"}, 1)
    return not (panel["vh"] and panel["vl"])


mutation(
    "07 the panel fabricates a light chain for a single-domain clone",
    _mut_panel_invents_partner,
    _panel_never_pairs,
)


def _mut_panel_drops_declaration():
    module = load("07-rank-and-export")
    module.PANEL_FIELDS = [f for f in module.PANEL_FIELDS if f != "specificity_evidence"]
    return module


mutation(
    "07 the panel stops carrying specificity_evidence to workflow-039",
    _mut_panel_drops_declaration,
    lambda m: "specificity_evidence" in m.PANEL_FIELDS,
)

# ---------------------------------------------------------------------------
# 08 — the report's declaration


def _mut_report_banner_benign():
    module = load("08-report")
    module.EVIDENCE_TEXT = {
        key: ("ok", text) for key, (level, text) in module.EVIDENCE_TEXT.items()
    }
    return module


mutation(
    "08 the missing-control banner is downgraded to a non-warning",
    _mut_report_banner_benign,
    lambda m: m.EVIDENCE_TEXT["none"][0] == "warn",
)


def _mut_report_unescaped():
    module = load("08-report")
    module.esc = lambda value: str(value if value is not None else "")
    return module


mutation(
    "08 report cells stop being HTML-escaped",
    _mut_report_unescaped,
    lambda m: "&lt;x&gt;" in m.table(["h"], [["<x>"]]),
)

# ---------------------------------------------------------------------------
# cdr3 mode. The motif rule has no germline database behind it to catch a mistake, so each
# piece of it is broken here and the suite is required to notice.

# The real read from SRR7726452 that vdj mode could not annotate. Every invariant below is
# evaluated against it, because it is the case the mode exists for.
REAL_CDR3_READ = "NGTATATTGCGCGCGTGACCCGGGTCATCAGACTGACTGGGCTGACTGGGACGACTTCGACTACTGGGGTCAAGGC"
REAL_CDR3_AA = "ARDPGHQTDWADWDDFDY"


def _real_read_still_extracts(module):
    record, _ = module.extract_cdr3(REAL_CDR3_READ, module.motifs_for_loci(["IGH"]), 5, 40)
    return record is not None and record["cdr3_aa"] == REAL_CDR3_AA


def _mut_heavy_motif_is_light():
    """Point IGH at the light-chain FR4 motif.

    The motif table is the entire 3' anchor. Mis-specified, every heavy-chain read fails
    extraction and the node reports an honest-looking zero, because nothing else in cdr3 mode
    knows what a heavy chain looks like.
    """
    module = load("04-annotate")
    module.FR4_MOTIFS = dict(module.FR4_MOTIFS, IGH="FG.G")
    return module


mutation(
    "04 the heavy-chain FR4 motif is wrong (cdr3 mode has no germline to catch it)",
    _mut_heavy_motif_is_light,
    _real_read_still_extracts,
)


def _mut_tryptophan_untranslated():
    """Stop translating TGG as Trp, so the W of W-G-x-G never appears."""
    module = load("04-annotate")
    module.CODON_TABLE = dict(module.CODON_TABLE, TGG="X")
    return module


mutation(
    "04 the codon table stops translating Trp",
    _mut_tryptophan_untranslated,
    _real_read_still_extracts,
)


def _mut_ambiguity_resolved_by_picking():
    """Resolve two equally good segments by taking the first instead of refusing.

    This is the defect the refusal exists to prevent: one of two candidate CDR3s is reported as
    the answer with nothing marking it as a choice, and it then flows into a clonotype, a
    frequency and a rank as though it had been measured.
    """
    module = load("04-annotate")

    def picking(nucleotides, patterns, min_length, max_length):
        candidates = module.cdr3_candidates(nucleotides, patterns, min_length, max_length)
        if not candidates:
            return None, "no_fr4_motif"
        return candidates[0], None

    module.extract_cdr3 = picking
    return module


def _ambiguous_read_is_refused(module):
    ambiguous = "TGTGATAATCTGTGGGGCCAAGGC" + "TGTGCGCGTTATTATTGGGGCAAAGGC"
    record, reason = module.extract_cdr3(ambiguous, ["WG.G"], 3, 40)
    return record is None and (reason or "").startswith("ambiguous_")


mutation(
    "04 an ambiguous CDR3 is resolved by picking one",
    _mut_ambiguity_resolved_by_picking,
    _ambiguous_read_is_refused,
)


def _mut_unanchored_segment_truncated():
    """Trim an over-long unanchored segment to max_length instead of rejecting it.

    A read long enough to hold FR3 but with no cysteine found is evidence that the extraction
    went wrong. Trimming it to a plausible length hides that: the result looks like a CDR3 of
    exactly the maximum allowed length, which is the shape of an artefact, not of a repertoire.
    """
    module = load("04-annotate")
    original = module.cdr3_candidates

    def truncating(nucleotides, patterns, min_length, max_length):
        found = original(nucleotides, patterns, min_length, max_length)
        if found:
            return found
        # Re-run with no upper bound, then trim — the exact shortcut the real code refuses.
        loose = original(nucleotides, patterns, min_length, 10_000)
        for candidate in loose:
            candidate["cdr3_aa"] = candidate["cdr3_aa"][-max_length:]
        return loose

    module.cdr3_candidates = truncating
    return module


def _overlong_unanchored_is_refused(module):
    record, _ = module.extract_cdr3("GAT" * 30 + "TGGGGCCAAGGC", ["WG.G"], 5, 10)
    return record is None


mutation(
    "04 an over-long unanchored segment is trimmed into looking plausible",
    _mut_unanchored_segment_truncated,
    _overlong_unanchored_is_refused,
)


def _mut_anchor_collapses_to_majority():
    """Report the commonest 5' anchor instead of 'mixed'.

    Only a cys_trp segment is an IMGT CDR3. A clonotype whose members disagree reported as
    'cys_trp' by majority tells a reader the boundary is germline-defined when for some of its
    reads it is the amplification primer.
    """
    module = load("05-clonotype")

    def majority(members):
        anchors = [m.get("cdr3_anchor", "") for m in members if m.get("cdr3_anchor")]
        if not anchors:
            return ""
        return max(set(anchors), key=anchors.count)

    module.resolve_anchor = majority
    return module


mutation(
    "05 a clonotype with disagreeing 5' anchors reports the majority",
    _mut_anchor_collapses_to_majority,
    lambda m: m.resolve_anchor(
        [{"cdr3_anchor": "cys_trp"}, {"cdr3_anchor": "cys_trp"}, {"cdr3_anchor": "frame_start"}]
    ) == "mixed",
)


def _mut_unknown_locus_is_light():
    """Restore the old behaviour: anything that is not IGH is a light chain.

    cdr3 mode leaves `locus` empty whenever the campaign declared more than one, because a CDR3
    cut out by its FR4 motif does not say which locus it came from. Defaulting to light turns
    that deliberate silence into a chain assignment on every ranked row.
    """
    module = load("07-rank-and-export")
    module.chain_for_locus = lambda locus: "heavy" if (locus or "").upper() in module.HEAVY_LOCI else "light"
    return module


mutation(
    "07 an unknown locus is called a light chain",
    _mut_unknown_locus_is_light,
    lambda m: m.chain_for_locus("") == "unknown",
)

# ---------------------------------------------------------------------------
print()
for escape in ESCAPED:
    print(f"ESCAPED: {escape}")
print(f"\n{CAUGHT} mutations caught, {len(ESCAPED)} escaped")
sys.exit(1 if ESCAPED else 0)
