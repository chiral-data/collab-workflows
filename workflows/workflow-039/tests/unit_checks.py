#!/usr/bin/env python3
"""Dependency-free unit tests for workflow-039's node logic.

These cover the parts that can be checked without ANARCI, ImmuneBuilder, AbLang2, promb,
biotite or biopython installed: CDR and anchor derivation, liability motif scanning, the
hydrophobicity normalization, the TAP pair sums on hand-built geometry, salt-bridge detection,
every Table 2 flag boundary, the mutation re-screen rules, and the ranking order.

They are not a substitute for running the pipeline — see the verification plan in
antibody_triage_pipeline.md for what still needs a built image. What they do catch is the
arithmetic and the boundary conditions, which is where a reimplementation of someone else's
published metric goes wrong quietly.

Run standalone, or as the suite's `unit` section:

    python3 -I tests/unit_checks.py             # print the table
    python3 -I tests/unit_checks.py out.json    # also write {unit: {status, detail}}

The JSON form is what check_fixtures.py reads, so a failure here lands in the same table as
everything else rather than as a traceback in a different format. The unit names are the ones
`fixtures.json` names in its `unit` section; a check that belongs to no unit is a harness
defect and is reported as such, because a check nothing attributes is a check nobody reads.

These are NOT a gate, and the distinction is the whole reason the rest of the suite exists.
They build residues in memory and call the nodes' own functions on them, so they share every
assumption with the code under test. Not one of them would notice a wrong file format, a
mis-staged input, or a model whose residues were renumbered on the way in. Gate A needs the
nodes run over a tree on disk and judged by probes that parse it by hand.
"""
import importlib.util
import math
import os
import sys
import types

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

FAILURES = []
CHECKS = [0]

# Which unit the checks being run right now belong to. fixtures.json names these, and
# check_fixtures.py reports them, so the names here and there have to be the same strings --
# unit_unknown is what catches a check that drifted out of every unit.
CURRENT = ["unit_unattributed"]
UNITS = {}


def begin_unit(name):
    """Open a unit. Every check() after this attributes itself here, until the next one."""
    CURRENT[0] = name
    UNITS.setdefault(name, {"checks": 0, "failures": []})


def record_failure(message):
    """A failure belongs to the unit that was open when it happened, and to the run."""
    FAILURES.append(message)
    UNITS.setdefault(CURRENT[0], {"checks": 0, "failures": []})["failures"].append(message)


def load(node, name):
    """Import a node's script.py under its own module name."""
    path = os.path.join(ROOT, node, "script.py")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def check(label, actual, expected):
    CHECKS[0] += 1
    UNITS.setdefault(CURRENT[0], {"checks": 0, "failures": []})["checks"] += 1
    ok = actual == expected
    if not ok:
        record_failure(f"{label}: expected {expected!r}, got {actual!r}")
    print(f"{'ok  ' if ok else 'FAIL'} {label}")


def check_close(label, actual, expected, tolerance=1e-9):
    CHECKS[0] += 1
    UNITS.setdefault(CURRENT[0], {"checks": 0, "failures": []})["checks"] += 1
    ok = actual is not None and abs(actual - expected) <= tolerance
    if not ok:
        record_failure(f"{label}: expected {expected!r} +/- {tolerance}, got {actual!r}")
    print(f"{'ok  ' if ok else 'FAIL'} {label}")


def install_fake_biopython():
    """Minimal stand-ins so node 03/05 logic can be imported without biopython.

    The Kyte & Doolittle values here are only a fixture for testing the normalization maths;
    the real nodes read the scale from Bio.SeqUtils.ProtParamData so the numbers are the
    library's, not ours.
    """
    bio = types.ModuleType("Bio")
    sequtils = types.ModuleType("Bio.SeqUtils")
    protparamdata = types.ModuleType("Bio.SeqUtils.ProtParamData")
    protparamdata.kd = {
        "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
        "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
        "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
        "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
    }
    isoelectric = types.ModuleType("Bio.SeqUtils.IsoelectricPoint")

    class IsoelectricPoint:
        def __init__(self, sequence):
            self.sequence = sequence

        def pi(self):
            return 7.0

    isoelectric.IsoelectricPoint = IsoelectricPoint
    sequtils.ProtParamData = protparamdata
    sequtils.IsoelectricPoint = isoelectric
    bio.SeqUtils = sequtils
    sys.modules.setdefault("Bio", bio)
    sys.modules.setdefault("Bio.SeqUtils", sequtils)
    sys.modules.setdefault("Bio.SeqUtils.ProtParamData", protparamdata)
    sys.modules.setdefault("Bio.SeqUtils.IsoelectricPoint", isoelectric)


def residue(aa, coordinates, **extra):
    """A node-03-shaped residue dict with the derived geometry filled in."""
    entry = {
        "chain": extra.get("chain", "H"),
        "res_id": extra.get("res_id", 1),
        "insertion": extra.get("insertion", ""),
        "aa": aa,
        "atoms": list(coordinates),
        "named_atoms": extra.get("named_atoms", {}),
        "region": extra.get("region", "FR1"),
        "is_anchor": extra.get("is_anchor", False),
        "exposed": extra.get("exposed", True),
        "charge": extra.get("charge", 0.0),
        "hydrophobicity": extra.get("hydrophobicity", 1.0),
        "salt_bridged": extra.get("salt_bridged", False),
    }
    entry["abs_charge"] = abs(entry["charge"])
    count = len(entry["atoms"])
    entry["centroid"] = (
        sum(point[0] for point in entry["atoms"]) / count,
        sum(point[1] for point in entry["atoms"]) / count,
        sum(point[2] for point in entry["atoms"]) / count,
    )
    entry["radius"] = max(math.dist(entry["centroid"], point) for point in entry["atoms"])
    return entry


# --------------------------------------------------------------------------- node 01


def test_annotate(annotate):
    print("\n== node 01: regions, anchors, motifs ==")

    imgt = annotate.borders_for("imgt", "H")
    # The border tables, the regions they imply, and the anchors that flank each CDR.
    begin_unit("unit_region_borders")
    check("imgt borders are scheme-wide", imgt, [27, 39, 56, 66, 105, 118, 129])
    check(
        "kabat borders differ by chain",
        (annotate.borders_for("kabat", "H"), annotate.borders_for("kabat", "K")),
        ([31, 36, 50, 66, 95, 103, 114], [24, 35, 50, 57, 89, 98, 108]),
    )
    check(
        "north is defined on chothia numbering",
        annotate.CDR_DEFINITION_SCHEME["north"],
        "chothia",
    )

    regions, anchors = annotate.regions_from_borders(imgt)
    check("IMGT CDR1 starts at 27", regions[27], "CDR1")
    check("IMGT CDR1 ends at 38", regions[38], "CDR1")
    check("IMGT 39 is framework", regions[39], "FR2")
    check("IMGT CDR3 spans 105-117", (regions[105], regions[117]), ("CDR3", "CDR3"))
    check("IMGT 118 is framework", regions[118], "FR4")
    # TAP's CDR vicinity includes "CDR and anchor residues"; anchors flank each CDR.
    check("IMGT anchors are the flanking positions", anchors, [26, 39, 55, 66, 104, 118])

    rows = []
    sequence = "QVQLNGSCDPMWNAT"
    for index, aa in enumerate(sequence):
        rows.append(
            {"seq_index": index, "aa": aa, "position": 27 + index, "insertion": ""}
        )
    hits = annotate.scan_liabilities(
        "c1", "VH", rows, annotate.DEFAULT_MOTIFS, regions
    )
    names = sorted({hit["motif"] for hit in hits})
    # Motif scanning, including the overlaps and the unpaired-cysteine rule.
    begin_unit("unit_liability_motifs")
    # The fixture deliberately contains overlapping motifs: NGS and NAT are sequons, NG is
    # a deamidation site, NA is a slower one, SC is a fragmentation motif, DP is acid-labile,
    # and the single cysteine is unpaired. All of them should be reported.
    check(
        "planted motifs are all found, including the overlapping ones",
        names,
        sorted(
            {
                "n_glycosylation",
                "deamidation_ng",
                "deamidation_ns",
                "fragmentation_cleavage",
                "acid_cleavage_dp",
                "oxidation_met",
                "oxidation_trp",
                "unpaired_cysteine",
            }
        ),
    )
    glyco = [hit for hit in hits if hit["motif"] == "n_glycosylation"]
    check("two N-X-S/T sequons (NGS and NAT)", len(glyco), 2)
    check("sequon is reported at its numbered position", glyco[0]["position"], "31")
    check("sequon is reported in its region", glyco[0]["region"], "CDR1")
    check("CDR membership is flagged", glyco[0]["in_cdr"], True)

    even = [
        {"seq_index": i, "aa": aa, "position": 27 + i, "insertion": ""}
        for i, aa in enumerate("CAAC")
    ]
    paired = annotate.scan_liabilities("c2", "VH", even, [], regions)
    check("an even cysteine count is not flagged", paired, [])
    odd = [
        {"seq_index": i, "aa": aa, "position": 27 + i, "insertion": ""}
        for i, aa in enumerate("CAA")
    ]
    unpaired = annotate.scan_liabilities("c3", "VH", odd, [], regions)
    check("an odd cysteine count is flagged once", len(unpaired), 1)
    check("and flagged as unpaired", unpaired[0]["motif"], "unpaired_cysteine")

    # The join key: numbered position back to an index in the input sequence.
    begin_unit("unit_sequence_index_mapping")
    # The sequence-index mapping is what joins two numbering schemes and the structure.
    table = annotate.residue_table(
        ([((1, " "), "E"), ((2, " "), "V"), ((3, " "), "-"), ((4, " "), "Q")], 2, 5),
        "XXEVQ",
    )
    check(
        "numbering maps back onto input indices, skipping gaps",
        [(row["seq_index"], row["aa"], row["position"]) for row in table],
        [(2, "E", 1), (3, "V", 2), (4, "Q", 4)],
    )


# --------------------------------------------------------------------------- node 03


def test_developability(dev):
    print("\n== node 03: TAP-style metrics ==")

    hydrophobicity = dev.normalized_hydrophobicity()
    # Kyte-Doolittle rescaled into [1, 2], which is what PSH sums products of.
    begin_unit("unit_hydrophobicity_normalisation")
    check_close("most hydrophilic residue normalizes to 1.0", hydrophobicity["R"], 1.0)
    check_close("most hydrophobic residue normalizes to 2.0", hydrophobicity["I"], 2.0)
    check("every normalized value is inside [1, 2]",
          all(1.0 <= value <= 2.0 for value in hydrophobicity.values()), True)
    # Glycine's value is what salt-bridged residues inherit, per the paper.
    check_close(
        "glycine normalizes as expected",
        hydrophobicity["G"],
        1.0 + (-0.4 - -4.5) / (4.5 - -4.5),
    )

    # D/E -1, K/R +1, H +0.1, and 0 for a salt-bridged residue.
    begin_unit("unit_charge_table")
    check("charges match the paper's table",
          (dev.RESIDUE_CHARGE["D"], dev.RESIDUE_CHARGE["E"], dev.RESIDUE_CHARGE["K"],
           dev.RESIDUE_CHARGE["R"], dev.RESIDUE_CHARGE["H"]),
          (-1.0, -1.0, 1.0, 1.0, 0.1))

    # PSH/PPC/PNC over a geometry whose answer is arithmetic a reader can check.
    begin_unit("unit_pair_sums")
    # PSH on a hand-built geometry: two single-atom residues 3 A apart.
    first = residue("I", [(0.0, 0.0, 0.0)], hydrophobicity=2.0)
    second = residue("L", [(3.0, 0.0, 0.0)], hydrophobicity=1.5)
    total, pairs = dev.pair_sum([first, second], [0, 1], "hydrophobicity")
    check_close("PSH of one pair is H1*H2/r^2", total, (2.0 * 1.5) / 9.0)
    check("and counts one contributing pair", pairs, 1)

    far = residue("L", [(8.0, 0.0, 0.0)], hydrophobicity=1.5)
    total_far, pairs_far = dev.pair_sum([first, far], [0, 1], "hydrophobicity")
    check("pairs beyond 7.5 A contribute nothing", (total_far, pairs_far), (0.0, 0))

    # Three residues: the sum runs over all pairs within the cutoff.
    third = residue("V", [(0.0, 4.0, 0.0)], hydrophobicity=1.8)
    total_three, pairs_three = dev.pair_sum(
        [first, second, third], [0, 1, 2], "hydrophobicity"
    )
    expected = (2.0 * 1.5) / 9.0 + (2.0 * 1.8) / 16.0 + (1.5 * 1.8) / 25.0
    check_close("PSH sums every pair inside the cutoff", total_three, expected)
    check("and counts three pairs", pairs_three, 3)

    # PPC/PNC use |Q| and are restricted by sign.
    lysine = residue("K", [(0.0, 0.0, 0.0)], charge=1.0)
    arginine = residue("R", [(3.0, 0.0, 0.0)], charge=1.0)
    aspartate = residue("D", [(0.0, 3.0, 0.0)], charge=-1.0)
    residues = [lysine, arginine, aspartate]
    ppc, ppc_pairs = dev.pair_sum(residues, [0, 1, 2], "abs_charge", require_positive=True)
    check_close("PPC counts only the positive pair", ppc, 1.0 / 9.0)
    check("PPC pair count", ppc_pairs, 1)
    pnc, pnc_pairs = dev.pair_sum(residues, [0, 1, 2], "abs_charge", require_positive=False)
    check("PNC needs two negatives, so a lone aspartate scores 0", (pnc, pnc_pairs), (0.0, 0))

    glutamate = residue("E", [(0.0, 5.0, 0.0)], charge=-1.0)
    pnc_two, pnc_two_pairs = dev.pair_sum(
        [aspartate, glutamate], [0, 1], "abs_charge", require_positive=False
    )
    check_close("PNC of two negatives 2 A apart", pnc_two, 1.0 / 4.0)
    check("PNC pair count", pnc_two_pairs, 1)

    # The 3.2 A cutoff, and that only side-chain N+/O- atoms count.
    begin_unit("unit_salt_bridges")
    # Salt bridges: K/R N+ to D/E O- within 3.2 A.
    bridged_k = residue("K", [(0.0, 0.0, 0.0)], named_atoms={"NZ": (0.0, 0.0, 0.0)})
    bridged_d = residue("D", [(3.0, 0.0, 0.0)], named_atoms={"OD1": (3.0, 0.0, 0.0)})
    indices, bridges = dev.find_salt_bridges([bridged_k, bridged_d])
    check("a 3.0 A N+-O- contact is a salt bridge", sorted(indices), [0, 1])
    check_close("and its distance is recorded", bridges[0]["distance"], 3.0)

    distant_d = residue("D", [(3.3, 0.0, 0.0)], named_atoms={"OD1": (3.3, 0.0, 0.0)})
    indices_far, bridges_far = dev.find_salt_bridges([bridged_k, distant_d])
    check("3.3 A is beyond the 3.2 A cutoff", (sorted(indices_far), bridges_far), ([], []))

    # Wrong atoms: a lysine backbone N does not make a bridge.
    wrong_atom = residue("K", [(0.0, 0.0, 0.0)], named_atoms={"N": (0.0, 0.0, 0.0)})
    indices_wrong, _ = dev.find_salt_bridges([wrong_atom, bridged_d])
    check("only side-chain N+ atoms count", sorted(indices_wrong), [])

    # Vicinity membership: exposed CDR and anchor residues, plus exposed neighbours within 4 A.
    begin_unit("unit_cdr_vicinity")
    # CDR vicinity: exposed CDR/anchor residues plus exposed residues within 4 A.
    cdr = residue("Y", [(0.0, 0.0, 0.0)], region="CDR3", exposed=True)
    near = residue("S", [(3.0, 0.0, 0.0)], region="FR3", exposed=True)
    far_fr = residue("S", [(9.0, 0.0, 0.0)], region="FR3", exposed=True)
    buried = residue("L", [(3.2, 0.0, 0.0)], region="FR3", exposed=False)
    anchor = residue("W", [(20.0, 0.0, 0.0)], region="FR2", exposed=True, is_anchor=True)
    pool = [cdr, near, far_fr, buried, anchor]
    exposed_indices = [0, 1, 2, 4]
    vicinity, seeds = dev.build_cdr_vicinity(pool, exposed_indices)
    check("vicinity seeds are the CDR and anchor residues", seeds, [0, 4])
    check("vicinity adds the exposed neighbour within 4 A", vicinity, [0, 1, 4])
    check("a buried neighbour is excluded", 3 in vicinity, False)
    check("a distant framework residue is excluded", 2 in vicinity, False)

    print("\n== node 03: Table 2 flag boundaries ==")
    # Every Table 2 boundary, on the correct side, plus the constants they are read from.
    begin_unit("unit_flag_boundaries")
    # Total CDR length: amber 54-60 inclusive, red above 60.
    for value, expected in [
        (53.0, "green"), (54.0, "amber"), (60.0, "amber"), (60.1, "red"), (61.0, "red")
    ]:
        check(f"total_cdr_length {value} -> {expected}",
              dev.flag_for("total_cdr_length", value), expected)
    # PSH has two amber bands and red on both sides.
    for value, expected in [
        (83.83, "red"), (83.84, "amber"), (100.71, "amber"), (100.72, "green"),
        (123.30, "green"), (156.19, "green"), (156.20, "amber"), (173.85, "amber"),
        (173.86, "red"),
    ]:
        check(f"psh {value} -> {expected}", dev.flag_for("psh_cdr_vicinity", value), expected)
    for value, expected in [(1.24, "green"), (1.25, "amber"), (3.16, "amber"), (3.17, "red")]:
        check(f"ppc {value} -> {expected}", dev.flag_for("ppc_cdr_vicinity", value), expected)
    for value, expected in [(1.83, "green"), (1.84, "amber"), (3.50, "amber"), (3.51, "red")]:
        check(f"pnc {value} -> {expected}", dev.flag_for("pnc_cdr_vicinity", value), expected)
    # SFvCSP is flagged on the low side only.
    for value, expected in [
        (-20.41, "red"), (-20.40, "amber"), (-6.30, "amber"), (-6.29, "green"), (10.0, "green")
    ]:
        check(f"sfvcsp {value} -> {expected}", dev.flag_for("sfvcsp", value), expected)
    check("an unavailable value is not flagged", dev.flag_for("sfvcsp", None), "")

    check(
        "Tien reference covers all twenty residues",
        len(dev.TIEN_THEORETICAL_MAX_ASA),
        20,
    )
    check(
        "exposure threshold is the paper's 7.5%",
        dev.EXPOSURE_THRESHOLD,
        0.075,
    )
    check("vicinity radius is 4 A", dev.VICINITY_RADIUS, 4.0)
    check("pair cutoff is 7.5 A", dev.PAIR_CUTOFF, 7.5)
    check("salt-bridge cutoff is 3.2 A", dev.SALT_BRIDGE_CUTOFF, 3.2)


# --------------------------------------------------------------------------- node 05


def test_mutate_scan(scan):
    print("\n== node 05: proposal re-screening ==")

    motifs = [
        {"name": "n_glycosylation", "pattern": "N[^P][ST]"},
        {"name": "deamidation_ng", "pattern": "NG"},
    ]
    # Node 05's re-screen: introduced motifs, the cysteine asymmetry, and scan regions.
    begin_unit("unit_rescreen_rules")
    # G -> N completes N-S-T, which matches N[^P][ST].
    check(
        "a substitution completing a sequon is caught",
        scan.introduced_motifs("AAGSTA", "AANSTA", motifs),
        ["n_glycosylation"],
    )
    check(
        "a harmless substitution introduces nothing",
        scan.introduced_motifs("AAGSAA", "AAGSAV", motifs),
        [],
    )
    check(
        "a motif already present is not counted as introduced",
        scan.introduced_motifs("ANGSAA", "ANGSAV", motifs),
        [],
    )
    check(
        "NG created by the mutation is caught",
        scan.introduced_motifs("AAGAA", "ANGAA", motifs),
        ["deamidation_ng"],
    )
    # The case the name-only comparison let through, and the reason this screen exists:
    # the chain already carries a sequon at offset 1, and the substitution completes a
    # second one nine residues away. Comparing names alone returned [] here and the
    # proposal was kept.
    check(
        "a SECOND hit of a motif the chain already carries is caught",
        scan.introduced_motifs("ANGSAAAAAGSTA", "ANGSAAAAANSTA", motifs),
        ["n_glycosylation"],
    )
    check(
        "a substitution that only leaves an existing hit standing is not caught",
        scan.introduced_motifs("ANGSAAAAAAAAA", "ANGSAAAAAAAAV", motifs),
        [],
    )
    check(
        "destroying a hit introduces nothing",
        scan.introduced_motifs("ANGSAAAAAAAAA", "APGSAAAAAAAAA", motifs),
        [],
    )

    check(
        "introducing a lone cysteine is caught",
        scan.creates_unpaired_cysteine("AAA", "ACA"),
        True,
    )
    check(
        "pairing up an already-unpaired cysteine is allowed, not blocked",
        scan.creates_unpaired_cysteine("ACA", "CCA"),
        False,
    )
    check(
        "removing a cysteine from an even count is caught",
        scan.creates_unpaired_cysteine("ACCA", "ACAA"),
        True,
    )

    kd = {"K": -3.9, "A": 1.8, "D": -3.5, "I": 4.5, "S": -0.8}
    check(
        "adding positive charge is refused on a PPC-flagged clone",
        scan.developability_direction("A", "K", {"ppc_cdr_vicinity": "amber"}, kd) is not None,
        True,
    )
    check(
        "removing positive charge is allowed on a PPC-flagged clone",
        scan.developability_direction("K", "A", {"ppc_cdr_vicinity": "amber"}, kd),
        None,
    )
    check(
        "adding negative charge is refused on a PNC-flagged clone",
        scan.developability_direction("A", "D", {"pnc_cdr_vicinity": "red"}, kd) is not None,
        True,
    )
    check(
        "adding hydrophobicity is refused on a PSH-red clone",
        scan.developability_direction("S", "I", {"psh_cdr_vicinity": "red"}, kd) is not None,
        True,
    )
    check(
        "the same substitution is allowed when PSH is only amber",
        scan.developability_direction("S", "I", {"psh_cdr_vicinity": "amber"}, kd),
        None,
    )
    check(
        "an unflagged clone is unconstrained",
        scan.developability_direction("A", "K", {}, kd),
        None,
    )

    residues = [
        {"region": "FR1"}, {"region": "CDR1"}, {"region": "FR2"},
        {"region": "CDR3"}, {"region": "FR4"},
    ]
    check("scan_region=cdr selects the CDRs",
          scan.scannable_positions("VH", residues, "cdr"), [1, 3])
    check("scan_region=cdrh3 selects only heavy CDR3",
          scan.scannable_positions("VH", residues, "cdrh3"), [3])
    check("scan_region=cdrh3 selects nothing on the light chain",
          scan.scannable_positions("VL", residues, "cdrh3"), [])
    check("scan_region=all selects everything",
          scan.scannable_positions("VH", residues, "all"), [0, 1, 2, 3, 4])


# --------------------------------------------------------------------------- node 06


def test_rank(rank):
    print("\n== node 06: ranking order ==")

    # The documented ranking policy and the sort key have to be the same thing; they were
    # not, and these checks are what decided which of the two was wrong.
    begin_unit("unit_rank_order")

    rows = [
        {"clone_id": "amber_only", "status": "ok", "n_red_flags": "0",
         "n_exposed_high_liabilities": "0", "n_amber_flags": "2",
         "mean_peptide_content": "0.80"},
        {"clone_id": "clean_less_human", "status": "ok", "n_red_flags": "0",
         "n_exposed_high_liabilities": "0", "n_amber_flags": "0",
         "mean_peptide_content": "0.50"},
        {"clone_id": "clean_more_human", "status": "ok", "n_red_flags": "0",
         "n_exposed_high_liabilities": "0", "n_amber_flags": "0",
         "mean_peptide_content": "0.90"},
        {"clone_id": "red_flag", "status": "ok", "n_red_flags": "1",
         "n_exposed_high_liabilities": "0", "n_amber_flags": "0",
         "mean_peptide_content": "0.99"},
        {"clone_id": "exposed_liability", "status": "ok", "n_red_flags": "0",
         "n_exposed_high_liabilities": "2", "n_amber_flags": "0",
         "mean_peptide_content": "0.95"},
        {"clone_id": "failed_clone", "status": "failed", "n_red_flags": "",
         "n_exposed_high_liabilities": "", "n_amber_flags": "",
         "mean_peptide_content": ""},
    ]
    ordered = [row["clone_id"] for row in sorted(rows, key=rank.main_sort_key)]
    check(
        "red flags then exposed liabilities then amber; failures last overall",
        ordered,
        [
            "clean_more_human",
            "clean_less_human",
            "amber_only",
            "exposed_liability",
            "red_flag",
            "failed_clone",
        ],
    )
    check("to_int tolerates blanks", rank.to_int("", 99), 99)
    check("to_float tolerates blanks", rank.to_float(""), None)
    check("to_float parses numbers", rank.to_float("1.5"), 1.5)

    # The same blank, read two ways in one file: 99 in the sort key, which sinks an
    # unmeasured clone, and 0 in clean_clones, which reported it as carrying no risk.
    begin_unit("unit_a_blank_is_not_a_measured_zero")

    check("a measured zero is zero", rank.measured_zero("0"), True)
    check("a blank is not a zero", rank.measured_zero(""), False)
    check("a missing column is not a zero", rank.measured_zero(None), False)
    check("a measured one is not a zero", rank.measured_zero("1"), False)
    # The two readings of a blank must now agree on which clone is clean: the sort key
    # already sinks the unmeasured clone, so clean_clones must not list it.
    unmeasured = {
        "clone_id": "no_metrics", "status": "ok", "n_red_flags": "",
        "n_exposed_high_liabilities": "", "n_amber_flags": "",
        "mean_peptide_content": "0.90",
    }
    measured = {
        "clone_id": "scored", "status": "ok", "n_red_flags": "0",
        "n_exposed_high_liabilities": "0", "n_amber_flags": "0",
        "mean_peptide_content": "0.10",
    }
    check(
        "an unmeasured clone sorts below a measured clean one despite being more human",
        [row["clone_id"] for row in sorted([unmeasured, measured], key=rank.main_sort_key)],
        ["scored", "no_metrics"],
    )
    check(
        "and it is not one of the clean clones",
        [
            row["clone_id"]
            for row in (measured, unmeasured)
            if rank.measured_zero(row["n_red_flags"])
            and rank.measured_zero(row["n_amber_flags"])
            and rank.measured_zero(row["n_exposed_high_liabilities"])
        ],
        ["scored"],
    )



# --------------------------------------------------------- nodes 03 and 07: missing models


def test_missing_models(dev, report):
    print("\n== nodes 03 and 07: what a missing models directory is called ==")

    # A message that fits every cause distinguishes none of them. Node 07's guard used to
    # require models to be PRESENT before warning, so the one state that mattered -- the
    # directory never staged -- was the one it stayed silent for (§D1).
    begin_unit("unit_missing_models_is_diagnosed")

    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        absent = os.path.join(tmp, "nothing-here")
        empty = os.path.join(tmp, "empty")
        os.makedirs(empty)

        state, reason, warning = dev.classify_models(absent)
        check("node 03 names an unstaged directory as not-staged", state, "not-staged")
        check(
            "and does not blame node 02 for it",
            "node 02's output did not reach this node" in reason,
            True,
        )
        check("and warns", bool(warning), True)

        state, reason, warning = dev.classify_models(empty)
        check("node 03 calls a present directory staged", state, "staged")
        check(
            "and then the reason is about this clone",
            "for this clone" in reason,
            True,
        )
        check("and does not warn", warning, None)

        # Node 07's four states. The two middle ones are the pair the old guard conflated.
        state, note, warning = report.classify_models(absent, 0, 0)
        check("node 07: absent directory is not-staged", state, "not-staged")
        check(
            "and the page says it is a wiring problem",
            "wiring problem" in note,
            True,
        )
        check("and it warns", bool(warning), True)

        state, note, warning = report.classify_models(empty, 0, 0)
        check("node 07: staged but empty is its own state", state, "staged-empty")
        check("and the page says node 02 modelled nothing", "produced no model" in note, True)

        state, note, warning = report.classify_models(empty, 3, 0)
        check("node 07: staged with none shortlisted is its own state",
              state, "none-shortlisted")
        check(
            "and the page says it is about the shortlist, not node 02",
            "none belongs to a shortlisted clone" in note,
            True,
        )

        state, note, warning = report.classify_models(empty, 3, 2)
        check("node 07: models embedded is ok", state, "ok")
        check("and there is nothing to say", (note, warning), (None, None))

        # The regression the old guard was: three distinct causes, one message.
        states = {
            report.classify_models(absent, 0, 0)[0],
            report.classify_models(empty, 0, 0)[0],
            report.classify_models(empty, 3, 0)[0],
        }
        check("the three empty-viewer causes have three different names", len(states), 3)
        notes = {
            report.classify_models(absent, 0, 0)[1],
            report.classify_models(empty, 0, 0)[1],
            report.classify_models(empty, 3, 0)[1],
        }
        check("and three different sentences on the page", len(notes), 3)


# ------------------------------------------------------ node 07: what reaches the page


def test_humanness_coverage(humanness):
    print("\n== node 04: a mean says which chains it covers ==")

    # The divisor is the number of chains that SCORED. Right for a nanobody; wrong in silence
    # for a paired clone whose light chain raised, whose row read ok with a VH-only mean.
    begin_unit("unit_a_mean_says_which_chains_it_covers")

    check(
        "a paired clone with both chains scored is ok",
        humanness.chain_coverage(["VH", "VL"], {"VH": 0.9, "VL": 0.8}),
        ("ok", ""),
    )
    check(
        "a nanobody with its one chain scored is ok, not partial",
        humanness.chain_coverage(["VH"], {"VH": 0.9}),
        ("ok", ""),
    )
    status, reason = humanness.chain_coverage(["VH", "VL"], {"VH": 0.9})
    check("a paired clone missing a chain is partial", status, "partial")
    check("and the reason names the chain that failed", "VL" in reason, True)
    check("and says what the mean does cover", "covers VH only" in reason, True)


def test_rank_input_states(rank):
    print("\n== node 06: which inputs arrived ==")

    # Nodes 03 and 07 each classify their models directory; node 06 classified nothing, so an
    # absent developability.csv and one that scored no clone produced the same table.
    begin_unit("unit_which_inputs_arrived_is_recorded")

    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        absent = os.path.join(tmp, "nothing.csv")
        empty = os.path.join(tmp, "empty.csv")
        present = os.path.join(tmp, "present.csv")
        with open(empty, "w") as handle:
            handle.write("clone_id,n_red\n")
        with open(present, "w") as handle:
            handle.write("clone_id,n_red\nclone_01,0\n")

        check("a file that never arrived is absent", rank.classify_input(absent), "absent")
        check("a header with no rows is empty", rank.classify_input(empty), "empty")
        check("a file with rows is present", rank.classify_input(present), "present")
        check(
            "the three states have three different names",
            len({rank.classify_input(p) for p in (absent, empty, present)}),
            3,
        )

    # Node 04 can report a clone as partial, and reading only "failed" here turned that into
    # an ok row carrying a mean over half the clone.
    begin_unit("unit_a_partial_stage_is_not_a_clean_stage")

    every_stage_ok = {"annotate": "ok", "model": "ok", "developability": "ok",
                      "humanness": "ok"}
    check(
        "every stage ok is an ok clone",
        rank.clone_status(every_stage_ok),
        ("ok", []),
    )
    check(
        "a partial humanness stage makes the clone partial, not ok",
        rank.clone_status({**every_stage_ok, "humanness": "partial"}),
        ("partial", ["humanness"]),
    )
    check(
        "a failed modelling stage makes the clone partial",
        rank.clone_status({**every_stage_ok, "model": "failed"}),
        ("partial", ["model"]),
    )
    check(
        "a failed annotation makes the clone failed, whatever else says",
        rank.clone_status({**every_stage_ok, "annotate": "failed", "model": "failed"})[0],
        "failed",
    )
    check(
        "a stage that reported nothing is not a degraded stage",
        rank.clone_status({"annotate": "ok", "model": "", "developability": "",
                           "humanness": ""}),
        ("ok", []),
    )


def test_report_escaping(report):
    print("\n== node 07: nothing from the panel reaches the page unescaped ==")

    # A clone id is whatever the user's panel CSV said it was. json.dumps does not escape
    # '<', so the embedded data block used to be closeable from an input file.
    begin_unit("unit_the_data_block_cannot_be_closed_from_the_panel")

    import json as json_module

    hostile = {"panel": [{"clone_id": "x</script><img src=x onerror=alert(1)>"}]}
    embedded = report.embed_json(hostile)
    check("no '<' survives into the script block", "<" in embedded, False)
    check("no '>' survives either", ">" in embedded, False)
    check("so the closing tag cannot appear", "</script" in embedded.lower(), False)
    check(
        "and the data is unchanged once parsed",
        json_module.loads(embedded),
        hostile,
    )
    check(
        "a line separator valid in JSON but not in JavaScript is escaped",
        "\u2028" in report.embed_json({"a": "x\u2028y"}),
        False,
    )
    check(
        "markup in a value is escaped where it reaches the page as markup",
        report.escape("<img src=x onerror=\"alert('1')\">"),
        "&lt;img src=x onerror=&quot;alert(&#39;1&#39;)&quot;&gt;",
    )


def main():
    install_fake_biopython()
    annotate = load("01-annotate", "wf039_annotate")
    dev = load("03-developability", "wf039_developability")
    scan = load("05-mutate-scan", "wf039_scan")
    rank = load("06-rank", "wf039_rank")
    humanness = load("04-humanness", "wf039_humanness")
    report = load("07-report", "wf039_report")

    test_annotate(annotate)
    test_developability(dev)
    test_mutate_scan(scan)
    test_rank(rank)
    test_missing_models(dev, report)
    test_humanness_coverage(humanness)
    test_rank_input_states(rank)
    test_report_escaping(report)

    # The unit names fixtures.json expects. A name here with no unit is a check that was
    # never written; a unit here with no name is one that drifted out of the fixtures. Both
    # are harness defects and both are reported, because a suite is code too (§D13).
    declared = declared_units()
    reported = set(UNITS)
    results = {}
    for name in sorted(reported | declared):
        unit = UNITS.get(name)
        if unit is None:
            # fixtures.json may already say the capability does not exist, via `needs`. That
            # is a recorded gap, not a failure -- the distinction 037 set and 038 kept: a
            # known, documented absence reports as GAP; an undocumented one is a fail.
            need = needs_for(name)
            results[name] = (
                ("gap", f"not built yet: needs {need}")
                if need
                else (
                    "fail",
                    "fixtures.json names this unit and no check in this file is attributed "
                    "to it, and does not say what it is waiting for",
                )
            )
        elif name not in declared:
            results[name] = (
                "fail",
                f"{unit['checks']} check(s) ran under a unit fixtures.json does not name, "
                f"so the suite would never report them",
            )
        elif unit["failures"]:
            results[name] = (
                "fail",
                f"{len(unit['failures'])} of {unit['checks']} check(s) failed: "
                + "; ".join(unit["failures"]),
            )
        else:
            results[name] = ("pass", f"{unit['checks']} check(s)")

    print(f"\n== units ==")
    for name, (status, detail) in results.items():
        print(f"  {status.upper():<4} {name}  {detail}")

    print(f"\n{CHECKS[0]} check(s) run in {len(UNITS)} unit(s)")
    if FAILURES:
        print(f"{len(FAILURES)} FAILURE(S):")
        for failure in FAILURES:
            print(f"  - {failure}")

    if len(sys.argv) > 1:
        import json

        with open(sys.argv[1], "w") as handle:
            json.dump(
                {k: {"status": v[0], "detail": v[1]} for k, v in results.items()},
                handle,
                indent=2,
            )
        print(f"wrote {sys.argv[1]}")

    # Gaps do not fail the run; that is the contract fixtures.json states and the rest of
    # the suite honours.
    return 1 if any(status == "fail" for status, _ in results.values()) else 0


def needs_for(check_name):
    """What fixtures.json says a not-yet-built unit is waiting for, or None."""
    import json

    try:
        with open(os.path.join(HERE, "fixtures.json")) as handle:
            payload = json.load(handle)
    except (OSError, ValueError):
        return None
    for entry in payload.get("unit") or []:
        for spec in entry.get("expect") or []:
            if spec.get("check") == check_name:
                return entry.get("needs")
    return None


def declared_units():
    """The unit names fixtures.json expects, read from the file rather than restated.

    A second copy of this list here is a second place for it to disagree with the file the
    checker reads -- the same rule the harness follows for job.toml output globs (§D7).
    """
    import json

    path = os.path.join(HERE, "fixtures.json")
    try:
        with open(path) as handle:
            payload = json.load(handle)
    except (OSError, ValueError) as exc:
        print(f"WARNING: could not read {path}: {exc}", flush=True)
        return set()
    names = set()
    for entry in payload.get("unit") or []:
        for spec in entry.get("expect") or []:
            if spec.get("check"):
                names.add(spec["check"])
    return names


if __name__ == "__main__":
    sys.exit(main())
