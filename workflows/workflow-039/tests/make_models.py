#!/usr/bin/env python3
"""Synthetic Fv models whose TAP answer is known by construction.

Nodes 06 and 07 read structured output, so `make_metrics.py` can reach them with a
hand-written table. Node 03 reads a *structure*, and that is the one node whose arithmetic
nothing else in this suite can check: its numbers come out of coordinates, and until this
file existed the only models available were ImmuneBuilder's, whose correct PSH nobody knows.

So this builds PDBs with hand-placed atoms and states the answer independently.

Why the answer is knowable
--------------------------
Three facts, each measured in the image rather than assumed, make the construction sound:

1. **A residue carrying a single heavy atom is parsed, and is not NaN.** biotite's
   `sasa(..., vdw_radii="ProtOr")` assigns a radius to a lone `CA`/`NZ`/`OD1` atom and
   returns a real number for it. An isolated one measures 135.19 A^2, which is 1.048 of
   alanine's Tien reference.
2. **Everything placed more than ~3 A from its neighbours is comfortably exposed.** The
   threshold is 7.5% of the Tien maximum. Measured: single atoms 5 A apart sit at 0.80-0.92
   relative, a K/D pair 3 A apart at 0.38. Nothing in these models is near the boundary
   except the residues deliberately put there.
3. **Exposure can be driven to a chosen value, and to exactly zero.** A residue caged by
   twelve others on a Fibonacci sphere is fully occluded at radius 4.0 (SASA exactly 0.00)
   and crosses 7.5% between radius 5.3490 and 5.3550 -- 71 sphere points of area against 72,
   which is the finest step the measurement has. That is what the boundary case uses.

Because every residue here carries one atom, the closest-heavy-atom distance between two
residues is the distance between two points, so every pair term is exact arithmetic over
numbers this file chose.

What makes it an independent check
----------------------------------
The metric values in `expected.json` are computed **here**, by the implementations below,
from a Kyte-Doolittle table and a charge table transcribed from the literature rather than
imported from the node or from biopython. Node 03 reads its scale out of
`Bio.SeqUtils.ProtParamData.kd`; if the library's numbers ever stop being Kyte & Doolittle's
published ones, these cases say so instead of agreeing.

The one assumption this file makes rather than computes is **which residues are exposed**:
it asserts that every residue is exposed except the ones it deliberately buries. That
assumption is not hidden -- `expected.json` records the exposed set it assumed, and
`check_fixtures.py` compares it against the node's own per-residue report, so a construction
that stops holding fails loudly instead of quietly moving the expected answer.

What it does NOT establish
--------------------------
That the formula is TAP's. Every number here is checked against this file's reading of the
formula, and both could be wrong in the same way. Only controls `D1` and `D4` compare
anything to the outside world, and both are Gate B's and unrun.

Usage:
  make_models.py <outdir> --case <name> [--models staged] [--top-n N]
  make_models.py --list
"""

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
WF = os.path.dirname(HERE)

# run_fixtures invokes generators with `python3 -I`, which (3.11+) does not put the script's
# own directory on sys.path. The header-reading helper lives in make_metrics and must not be
# copied here -- a second copy of "which columns does node 01 write" is the drift this suite
# exists to prevent -- so the path is restored explicitly for that one import.
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from make_metrics import fields_for  # noqa: E402

# --------------------------------------------------------------------------- the scales
#
# Transcribed from the papers, NOT imported from the node or from biopython. That is the
# whole point: an expectation computed through the code under test shares its bugs.

# Kyte & Doolittle (1982) J Mol Biol 157:105-132, Table 2 (the "hydropathy index").
KYTE_DOOLITTLE = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Tien et al. (2013) PLoS ONE 8:e80635, theoretical Ala-X-Ala maximum ASA.
TIEN_MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

CHARGE = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}

ONE_TO_THREE = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}

# The atom this file gives each residue. Cation/anion names matter: node 03 measures salt
# bridges between named atoms only, so a LYS whose only atom is CB would never bridge.
ATOM_FOR = {
    "A": ("CA", "C"), "I": ("CA", "C"), "G": ("CA", "C"), "S": ("CA", "C"),
    "K": ("NZ", "N"), "R": ("NE", "N"), "D": ("OD1", "O"), "E": ("OE1", "O"),
}

CATION_ATOMS = {"K": {"NZ"}, "R": {"NE", "NH1", "NH2"}}
ANION_ATOMS = {"D": {"OD1", "OD2"}, "E": {"OE1", "OE2"}}

SALT_BRIDGE_CUTOFF = 3.2
EXPOSURE_THRESHOLD = 0.075
VICINITY_RADIUS = 4.0
PAIR_CUTOFF = 7.5

# Measured in antibody-triage:2026_11_11 by scanning the cage radius. SASA is quantised at
# 0.13519 A^2 -- one point of a 1000-point sphere around a lone carbon -- which is 0.001048
# of alanine's Tien reference, so these are adjacent measurable values rather than a
# continuum, and the threshold falls between the first two.
#
# CAGE_AT is the interesting one: its true relative exposure is 0.075457, which node 03
# reports rounded to three decimals as exactly 0.075. A reader of developability.json sees
# a residue sitting on the threshold, so whether it is in the exposed set is the question
# the output itself raises.
CAGE_BELOW = 5.3490   # 71 points, true 0.074409, reported 0.074 -- below
CAGE_AT    = 5.3550   # 72 points, true 0.075457, reported 0.075 -- the threshold as printed
CAGE_ABOVE = 5.3600   # 75 points, true 0.078601, reported 0.079 -- clear of it

# What the three radii measure, taken from the image rather than recomputed here. Listed so
# a drift in biotite shows up as a named mismatch instead of a moved expectation.
CAGE_MEASURED = {
    CAGE_BELOW: {"points": 71, "true": 0.074409, "reported": 0.074, "exposed": False},
    CAGE_AT: {"points": 72, "true": 0.075457, "reported": 0.075, "exposed": True},
    CAGE_ABOVE: {"points": 75, "true": 0.078601, "reported": 0.079, "exposed": True},
}


def hydrophobicity():
    """Kyte-Doolittle linearly rescaled to [1, 2], which is what TAP's PSH weights are."""
    low, high = min(KYTE_DOOLITTLE.values()), max(KYTE_DOOLITTLE.values())
    span = high - low
    return {aa: 1.0 + (value - low) / span for aa, value in KYTE_DOOLITTLE.items()}


H = hydrophobicity()


# --------------------------------------------------------------- the geometry, our own
#
# Re-implemented here rather than imported. These are the same rules node 03 applies, read
# off the paper and its own documented constants, and the agreement of two independent
# implementations is the entire claim these cases make.


def residue(chain, position, aa, region, point, is_anchor=False):
    name, element = ATOM_FOR[aa]
    return {
        "chain": chain, "position": position, "insertion": "", "aa": aa,
        "region": region, "is_anchor": is_anchor,
        "atoms": {name: tuple(float(v) for v in point)},
        "element": element,
    }


def label(res):
    return f"{res['chain']}{res['position']}{res['insertion']}"


def closest_distance(one, other):
    return min(math.dist(a, b)
               for a in one["atoms"].values() for b in other["atoms"].values())


def find_salt_bridges(residues):
    """Cation-atom to anion-atom within 3.2 A. Returns (bridged index set, pair list)."""
    bridged, pairs = set(), []
    for i, cation in enumerate(residues):
        if cation["aa"] not in CATION_ATOMS:
            continue
        cation_points = [p for n, p in cation["atoms"].items()
                         if n in CATION_ATOMS[cation["aa"]]]
        if not cation_points:
            continue
        for j, anion in enumerate(residues):
            if anion["aa"] not in ANION_ATOMS:
                continue
            anion_points = [p for n, p in anion["atoms"].items()
                            if n in ANION_ATOMS[anion["aa"]]]
            if not anion_points:
                continue
            closest = min(math.dist(a, b) for a in cation_points for b in anion_points)
            if closest <= SALT_BRIDGE_CUTOFF:
                bridged.add(i)
                bridged.add(j)
                pairs.append({"cation": f"{label(cation)}({cation['aa']})",
                              "anion": f"{label(anion)}({anion['aa']})",
                              "distance": round(closest, 2)})
    return bridged, pairs


def weights(residues, bridged):
    """Per-residue hydrophobicity and charge, after the salt-bridge substitution."""
    out = []
    for index, res in enumerate(residues):
        if index in bridged:
            out.append({"hydrophobicity": H["G"], "charge": 0.0})
        else:
            out.append({"hydrophobicity": H.get(res["aa"], 1.0),
                        "charge": CHARGE.get(res["aa"], 0.0)})
    return out


def build_vicinity(residues, exposed):
    """Exposed CDR/anchor residues, plus exposed residues within 4 A of one of them."""
    seeds = [i for i in exposed
             if residues[i]["region"].startswith("CDR") or residues[i]["is_anchor"]]
    vicinity = set(seeds)
    for i in exposed:
        if i in set(seeds):
            continue
        for seed in seeds:
            if closest_distance(residues[i], residues[seed]) <= VICINITY_RADIUS:
                vicinity.add(i)
                break
    return sorted(vicinity), sorted(seeds)


def pair_sum(residues, w, indices, key, sign=None):
    """Sum w_i*w_j / d^2 over pairs closer than 7.5 A. Returns (total, n_pairs, terms)."""
    members = []
    for i in indices:
        if sign is True and w[i]["charge"] <= 0:
            continue
        if sign is False and w[i]["charge"] >= 0:
            continue
        value = abs(w[i]["charge"]) if key == "abs_charge" else w[i][key]
        if value == 0:
            continue
        members.append(i)

    total, count, terms = 0.0, 0, []
    for position, i in enumerate(members):
        for j in members[position + 1:]:
            d = closest_distance(residues[i], residues[j])
            if d >= PAIR_CUTOFF or d <= 0:
                continue
            wi = abs(w[i]["charge"]) if key == "abs_charge" else w[i][key]
            wj = abs(w[j]["charge"]) if key == "abs_charge" else w[j][key]
            term = (wi * wj) / (d * d)
            total += term
            count += 1
            terms.append({"pair": f"{label(residues[i])}-{label(residues[j])}",
                          "distance": round(d, 4), "w1": round(wi, 6),
                          "w2": round(wj, 6), "term": round(term, 8)})
    return total, count, terms


def measure(residues, buried=()):
    """Every number node 03 should report for one clone, computed here."""
    buried = set(buried)
    exposed = [i for i in range(len(residues)) if i not in buried]
    bridged, bridge_pairs = find_salt_bridges(residues)
    w = weights(residues, bridged)
    vicinity, seeds = build_vicinity(residues, exposed)

    psh, psh_pairs, psh_terms = pair_sum(residues, w, vicinity, "hydrophobicity")
    ppc, ppc_pairs, _ = pair_sum(residues, w, vicinity, "abs_charge", sign=True)
    pnc, pnc_pairs, _ = pair_sum(residues, w, vicinity, "abs_charge", sign=False)

    heavy = sum(w[i]["charge"] for i in exposed if residues[i]["chain"] == "H")
    light = sum(w[i]["charge"] for i in exposed if residues[i]["chain"] == "L")
    return {
        "psh_cdr_vicinity": psh,
        "ppc_cdr_vicinity": ppc,
        "pnc_cdr_vicinity": pnc,
        "pair_counts": {"psh": psh_pairs, "ppc": ppc_pairs, "pnc": pnc_pairs},
        "psh_terms": psh_terms,
        "n_residues": len(residues),
        "n_exposed": len(exposed),
        "exposed": [label(residues[i]) for i in exposed],
        "assumed_buried": [label(residues[i]) for i in sorted(buried)],
        "cdr_vicinity": [label(residues[i]) for i in vicinity],
        "cdr_vicinity_seeds": [label(residues[i]) for i in seeds],
        "n_cdr_vicinity": len(vicinity),
        "salt_bridges": bridge_pairs,
        "n_salt_bridges": len(bridge_pairs),
        "bridged_residues": sorted(label(residues[i]) for i in bridged),
        "chain_surface_charge": {"H": heavy, "L": light},
    }


# ------------------------------------------------------------------------ file writing


def pdb_text(residues, note):
    lines = [f"REMARK  synthetic fixture model, not a prediction; see tests/make_models.py\n",
             f"REMARK  {note}\n"]
    serial = 1
    for res in residues:
        for name, (x, y, z) in res["atoms"].items():
            padded = (" " + name) if len(name) < 4 else name
            lines.append(
                "ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00 50.00          %2s\n"
                % (serial, padded, ONE_TO_THREE[res["aa"]], res["chain"],
                   res["position"], x, y, z, res["element"]))
            serial += 1
    lines.append("TER\nEND\n")
    return "".join(lines)


def chain_record(chain_label, residues):
    """Node 01's per-chain shape, for the residues this file placed in that chain."""
    rows = [
        {"seq_index": index, "aa": res["aa"], "position": res["position"],
         "insertion": res["insertion"], "region": res["region"],
         "is_anchor": res["is_anchor"]}
        for index, res in enumerate(residues)
    ]
    sequence = "".join(res["aa"] for res in residues)
    cdrs, lengths = {}, {}
    for name in ("CDR1", "CDR2", "CDR3"):
        picked = "".join(r["aa"] for r in residues if r["region"] == name)
        if picked:
            cdrs[name] = picked
            lengths[name] = len(picked)
    return {
        "chain": chain_label,
        "chain_type": "H" if chain_label == "VH" else "K",
        "species": "synthetic",
        "bitscore": None,
        "numbering_scheme": "imgt",
        "cdr_definition": "imgt",
        "cdr_definition_scheme": "imgt",
        "input_length": len(sequence),
        "domain_length": len(rows),
        "domain_start_index": 0,
        "domain_end_index": max(0, len(rows) - 1),
        "domain_sequence": sequence,
        "v_gene": None, "v_identity": None, "j_gene": None, "j_identity": None,
        "cdr_lengths": lengths,
        "cdrs": cdrs,
        "n_cysteines": 0,
        "anchor_positions": [r["position"] for r in residues if r["is_anchor"]],
        "liabilities": [],
        "residues": rows,
    }


def annotations_for(clones, receptor_types):
    """node 01's annotations.json, carrying exactly the residues that are in the models."""
    records = []
    for clone_id, residues in clones.items():
        chains = {}
        for chain_label, letter in (("VH", "H"), ("VL", "L")):
            picked = [r for r in residues if r["chain"] == letter]
            if picked:
                chains[chain_label] = chain_record(chain_label, picked)
        total = sum(sum(chain["cdr_lengths"].values()) for chain in chains.values())
        records.append({
            "clone_id": clone_id,
            "receptor_type": receptor_types[clone_id],
            "total_cdr_length": total,
            "extras": {},
            "chains": chains,
        })
    return {
        "settings": {
            "receptor_type": "auto", "numbering_scheme": "imgt", "cdr_definition": "imgt",
            "cdr_definition_scheme": "imgt", "allowed_species": ["synthetic"],
            "liability_motifs": "default", "panel_file": "make_models.py",
        },
        # Node 05 warns when this list is empty, and the dry-run case must reach the real
        # resolution path rather than a degraded one, so a motif set is always present.
        "motifs": [
            {"name": "n_glycosylation", "pattern": "N[^P][ST]", "severity": "high",
             "note": "N-X-S/T sequon (X not proline)"},
            {"name": "deamidation_ns", "pattern": "N[SG]", "severity": "medium",
             "note": "NS/NG deamidation motif"},
        ],
        "cys_rule": {"name": "unpaired_cysteine", "severity": "high",
                     "note": "Odd number of cysteines in the domain"},
        "clones": records,
        "failures": [],
    }


def write_inputs(outdir, clones, receptor_types, liabilities, note):
    inputs = os.path.join(outdir, "inputs")
    models = os.path.join(inputs, "models")
    os.makedirs(models, exist_ok=True)

    for clone_id, residues in clones.items():
        with open(os.path.join(models, f"{clone_id}.pdb"), "w") as handle:
            handle.write(pdb_text(residues, f"{note} -- clone {clone_id}"))

    with open(os.path.join(inputs, "annotations.json"), "w") as handle:
        json.dump(annotations_for(clones, receptor_types), handle, indent=2)

    # Header read out of node 01's own writer, so a renamed column stops this generator
    # rather than producing a table with yesterday's shape.
    header = fields_for("liabilities.csv")
    with open(os.path.join(inputs, "liabilities.csv"), "w", newline="") as handle:
        handle.write(",".join(header) + "\n")
        for hit in liabilities:
            handle.write(",".join(str(hit.get(column, "")) for column in header) + "\n")

    with open(os.path.join(inputs, "model_summary.csv"), "w", newline="") as handle:
        handle.write("clone_id,model_file,status\n")
        for clone_id in clones:
            handle.write(f"{clone_id},models/{clone_id}.pdb,ok\n")


# ------------------------------------------------------------------------------- cases


def case_psh_construction(outdir, models_state, top_n):
    """Five residues whose CDR-vicinity PSH is four pair terms, each written out.

    Laid out so that every rule the vicinity has is exercised by exactly one residue:
    three CDR3 seeds in a row 5 A apart (so the outer two are 10 A apart and their pair is
    excluded by the 7.5 A cutoff), one framework residue 3.5 A off a seed (pulled in by the
    4 A rule), and one framework residue 200 A away (exposed, and still not in the vicinity).
    Drop the 4 A rule and the answer loses two terms; drop the 7.5 A cutoff and it gains one.
    """
    heavy = [
        residue("H", 107, "A", "CDR3", (0.0, 0.0, 0.0)),
        residue("H", 108, "I", "CDR3", (5.0, 0.0, 0.0)),
        residue("H", 109, "A", "CDR3", (10.0, 0.0, 0.0)),
        residue("H", 1, "A", "FR1", (0.0, 3.5, 0.0)),
        residue("H", 2, "I", "FR1", (200.0, 0.0, 0.0)),
    ]
    light = [
        residue("L", 1, "A", "FR1", (300.0, 0.0, 0.0)),
        residue("L", 2, "A", "FR1", (305.0, 0.0, 0.0)),
    ]
    clones = {"psh_known": heavy + light}
    types = {"psh_known": "antibody"}
    # One liability on an exposed residue, so the exposed-liability join has something to do
    # and n_exposed_liabilities is a number this file chose.
    liabilities = [{"clone_id": "psh_known", "chain": "VH", "position": "107",
                    "motif": "deamidation_ns", "severity": "medium", "region": "CDR3",
                    "residues": "AI"}]
    write_inputs(outdir, clones, types, liabilities, "PSH known by construction")

    expect = {clone: measure(res) for clone, res in clones.items()}
    return {
        "case": "psh_construction", "top_n": top_n,
        "clones": expect,
        "n_exposed_liabilities": {"psh_known": 1},
        "how_the_expectation_was_made": (
            "Five heavy-chain residues and two light-chain residues, each a single heavy "
            "atom, at coordinates this file chose. Every residue is assumed exposed (the "
            "closest pair is 3.5 A apart and a lone atom measures 1.048 of its Tien "
            "reference, so nothing is near the 7.5% threshold) and that assumption is "
            "listed per clone as `exposed` for the judge to check against node 03's own "
            "per-residue report. PSH is then four pair terms over the four vicinity "
            "residues, each term written out in `psh_terms` with its distance and weights, "
            "summed with a Kyte-Doolittle table transcribed from the 1982 paper rather than "
            "read from the node or from biopython."),
    }


def case_exposure_boundary(outdir, models_state, top_n):
    """Three clones straddling the 7.5% threshold, the closest pair one sphere point apart.

    A residue caged by twelve others crosses the threshold between cage radius 5.3490 and
    5.3550: 71 sphere points of solvent-accessible area against 72, which is the finest step
    the measurement has. `boundary_below` and `boundary_at` are that adjacent pair, and
    `boundary_above` sits clear of the threshold so the case does not rest entirely on the
    tightest measurement.

    `boundary_at` is the one that matters. Its true relative exposure is 0.075457, and node
    03 reports relative exposure rounded to three decimals -- so what appears in
    developability.json is a residue at exactly **0.075**, the threshold itself. Whether
    that residue is in the exposed set is the question a reader of the output would ask, and
    this case answers it from the tree.

    What it still cannot settle is whether the code says `>=` or `>`: the comparison runs on
    the unrounded 0.075457, which is above the threshold either way. No cage radius puts
    alanine's exposure on 0.075 exactly, because SASA here is quantised, so that residual is
    recorded in tests/README.md rather than papered over.
    """
    clones, types = {}, {}
    for clone_id, radius in (("boundary_below", CAGE_BELOW), ("boundary_at", CAGE_AT),
                             ("boundary_above", CAGE_ABOVE)):
        placed = [residue("H", 107, "A", "CDR3", (0.0, 0.0, 0.0))]
        for index in range(12):
            phi = math.acos(1 - 2 * (index + 0.5) / 12)
            theta = math.pi * (1 + 5 ** 0.5) * (index + 0.5)
            placed.append(residue("H", 10 + index, "I", "FR1", (
                radius * math.sin(phi) * math.cos(theta),
                radius * math.sin(phi) * math.sin(theta),
                radius * math.cos(phi))))
        clones[clone_id] = placed
        types[clone_id] = "antibody"
    write_inputs(outdir, clones, types, [], "exposure threshold bracket")

    # The caged residue is buried in one clone and exposed in the other. That is the whole
    # construction, so it is stated rather than derived.
    expect = {
        "boundary_below": measure(clones["boundary_below"], buried=[0]),
        "boundary_at": measure(clones["boundary_at"]),
        "boundary_above": measure(clones["boundary_above"]),
    }
    sides = []
    for clone_id, radius in (("boundary_below", CAGE_BELOW), ("boundary_at", CAGE_AT),
                             ("boundary_above", CAGE_ABOVE)):
        measured = CAGE_MEASURED[radius]
        sides.append({
            "clone_id": clone_id, "cage_radius": radius,
            "sphere_points": measured["points"],
            "relative_exposure": measured["true"],
            "reported_relative_exposure": measured["reported"],
            "must_be_exposed": measured["exposed"],
        })
    return {
        "case": "exposure_boundary", "top_n": top_n,
        "clones": expect,
        "boundary": {
            "threshold": EXPOSURE_THRESHOLD,
            "caged_residue": "H107",
            "sides": sides,
            "quantum": round(0.13519 / TIEN_MAX_ASA["A"], 6),
            # Node 03 rounds relative_exposure to three decimals in its report, so nothing
            # finer than this is observable from the tree, and a reported value inside this
            # band of the threshold cannot be judged either way.
            "reporting_precision": 0.001,
            "tightest_pair": ["boundary_below", "boundary_at"],
        },
        "how_the_expectation_was_made": (
            "One alanine at the origin caged by twelve isoleucines on a Fibonacci sphere, at "
            "three radii measured in the image: 5.3490 gives 71 sphere points of SASA (true "
            "relative exposure 0.074409, reported 0.074), 5.3550 gives 72 (0.075457, "
            "reported as exactly 0.075) and 5.3600 gives 75 (0.078601, reported 0.079). The "
            "first two are adjacent measurable values with the threshold between them. "
            "Everything else about the three clones is identical, so the only thing that can "
            "move the exposed set, the vicinity and every sum built on it is the threshold "
            "comparison."),
    }


def case_salt_bridge_pair(outdir, models_state, top_n):
    """Two clones 0.3 A apart across the 3.2 A salt-bridge cutoff.

    Four charged residues at the corners of a 3.0 x 5.0 rectangle: K-D along one short edge,
    R-E along the other. At 3.0 A both pairs bridge, so all four residues take glycine's
    hydrophobicity and zero charge -- which raises PSH (glycine outranks lysine and aspartate
    on the normalised scale) and collapses PPC and PNC to zero, because a zero weight is
    dropped from the sum. At 3.3 A neither pair bridges, so the charges come back and PPC and
    PNC each pick up their one same-sign pair at 5.0 A. All three metrics move, in opposite
    directions, from a 0.3 A edit.
    """
    clones, types = {}, {}
    for clone_id, gap in (("bridge_3_0", 3.0), ("bridge_3_3", 3.3)):
        clones[clone_id] = [
            residue("H", 107, "K", "CDR3", (0.0, 0.0, 0.0)),
            residue("H", 108, "D", "CDR3", (gap, 0.0, 0.0)),
            residue("H", 109, "R", "CDR3", (0.0, 5.0, 0.0)),
            residue("H", 110, "E", "CDR3", (gap, 5.0, 0.0)),
        ]
        types[clone_id] = "antibody"
    write_inputs(outdir, clones, types, [], "salt-bridge cutoff bracket")

    expect = {clone: measure(res) for clone, res in clones.items()}
    return {
        "case": "salt_bridge_pair", "top_n": top_n,
        "clones": expect,
        "bridged_clone": "bridge_3_0",
        "unbridged_clone": "bridge_3_3",
        "cutoff": SALT_BRIDGE_CUTOFF,
        "must_differ": ["psh_cdr_vicinity", "ppc_cdr_vicinity", "pnc_cdr_vicinity",
                        "n_salt_bridges"],
        "how_the_expectation_was_made": (
            "Lysine NZ, aspartate OD1, arginine NE and glutamate OE1 at the corners of a "
            "rectangle, 3.0 A apart in one clone and 3.3 A in the other, with the 5.0 A "
            "edge the same in both. The cutoff is 3.2 A, so the first clone has two salt "
            "bridges and the second has none, and every metric is recomputed here from the "
            "literature tables under each outcome."),
    }


def case_sfvcsp_signs(outdir, models_state, top_n):
    """Four clones covering both signs, and the relabelling that must change nothing.

    SFvCSP is a product of two chain sums, so two things can be wrong independently: the
    sign, and which chain is which. Every clone here is built to |6| -- two charges on one
    chain, three on the other -- so magnitude cannot mask a sign error, and `h_pos_l_neg`
    and `h_neg_l_pos` are the same clone with the chain labels exchanged, which a product
    must not notice. The chains are 50 A apart so no cross-chain pair can form a salt bridge
    and quietly neutralise the charges the case is about.
    """
    layout = {
        "h_pos_l_pos": (("K", 2), ("R", 3), +6.0),
        "h_pos_l_neg": (("K", 2), ("D", 3), -6.0),
        "h_neg_l_pos": (("D", 3), ("K", 2), -6.0),
        "h_neg_l_neg": (("D", 2), ("D", 3), +6.0),
    }
    clones, types, expected_sfvcsp = {}, {}, {}
    for clone_id, ((heavy_aa, n_heavy), (light_aa, n_light), product) in layout.items():
        placed = []
        for index in range(n_heavy):
            placed.append(residue("H", 107 + index, heavy_aa, "CDR3",
                                  (10.0 * index, 0.0, 0.0)))
        for index in range(n_light):
            placed.append(residue("L", 107 + index, light_aa, "CDR3",
                                  (10.0 * index, 0.0, 50.0)))
        clones[clone_id] = placed
        types[clone_id] = "antibody"
        expected_sfvcsp[clone_id] = product
    write_inputs(outdir, clones, types, [], "SFvCSP sign and relabelling")

    expect = {clone: measure(res) for clone, res in clones.items()}
    for clone_id in expect:
        charge = expect[clone_id]["chain_surface_charge"]
        expect[clone_id]["sfvcsp"] = charge["H"] * charge["L"]
    return {
        "case": "sfvcsp_signs", "top_n": top_n,
        "clones": expect,
        "sfvcsp": expected_sfvcsp,
        "relabelled_pair": ["h_pos_l_neg", "h_neg_l_pos"],
        "how_the_expectation_was_made": (
            "Each clone carries two like charges on one chain and three on the other, "
            "10 A apart within a chain and 50 A between chains, so every residue is "
            "exposed, no salt bridge can form, and each chain sum is an integer this file "
            "chose. The product is then +6 or -6 by hand: +6 when the chains agree in sign "
            "and -6 when they do not."),
    }


def case_nanobody_sfvcsp(outdir, models_state, top_n):
    """A nanobody, whose SFvCSP must be undefined rather than the product of an absent chain.

    A missing light chain sums to zero, and zero sits inside SFvCSP's green band, so a
    nanobody reported as 0 passes the gate for the worst possible reason. The heavy chain
    here carries a real net charge, so a node that multiplied by the absent chain would
    report exactly 0.0 and a node that reports `None` cannot be confused with it.
    """
    clones = {"nanobody_only_vhh": [
        residue("H", 107, "K", "CDR3", (0.0, 0.0, 0.0)),
        residue("H", 108, "K", "CDR3", (10.0, 0.0, 0.0)),
        residue("H", 109, "R", "CDR3", (20.0, 0.0, 0.0)),
    ]}
    types = {"nanobody_only_vhh": "nanobody"}
    write_inputs(outdir, clones, types, [], "nanobody SFvCSP undefined")

    expect = {clone: measure(res) for clone, res in clones.items()}
    return {
        "case": "nanobody_sfvcsp", "top_n": top_n,
        "clones": expect,
        "sfvcsp_must_be": None,
        "sfvcsp_must_not_be": 0.0,
        "heavy_surface_charge": 3.0,
        "thresholds_calibrated": "no",
        "how_the_expectation_was_made": (
            "Three positively charged residues on a single VH chain and no light chain at "
            "all, with receptor_type 'nanobody' in the annotation. The heavy chain sums to "
            "+3, so the product against an absent chain would be exactly 0.0 -- a value "
            "inside the green band -- and `null` is the only other answer available."),
    }


def case_dry_run_minimal(outdir, models_state, top_n):
    """The smallest panel that gets node 05 a real developability.json to resolve against.

    Node 05's --dry-run is how this suite reaches nodes 06 and 07 without AbLang2, so the
    settings it resolves have to be the settings the real path resolves. This case stages a
    model, lets node 03 produce a genuine developability.json from it, and then runs node 05
    in dry-run mode: it must print the resolved settings, honour PARAM_SCAN_REGION, and
    write nothing at all, because writing anything would mean it did work it claimed to skip.
    """
    clones = {"dry_run_clone": [
        residue("H", 107, "A", "CDR3", (0.0, 0.0, 0.0)),
        residue("H", 108, "I", "CDR3", (5.0, 0.0, 0.0)),
        residue("L", 107, "A", "CDR3", (50.0, 0.0, 0.0)),
    ]}
    types = {"dry_run_clone": "antibody"}
    write_inputs(outdir, clones, types, [], "node 05 dry run")

    expect = {clone: measure(res) for clone, res in clones.items()}
    return {
        "case": "dry_run_minimal", "top_n": top_n,
        "clones": expect,
        "dry_run": {
            "scan_region": "cdrh3",
            "must_write_nothing": True,
            "settings_keys": ["mutate_scan", "scan_region", "scan_stepwise_masking",
                              "max_mutants_per_clone", "seed", "model",
                              "ablang2_version", "n_clones", "n_motifs"],
            "n_clones": 1,
            "n_motifs": 2,
        },
        "how_the_expectation_was_made": (
            "Three residues, one clone, two motifs in the annotation. The expectation is "
            "not a number: it is that node 05's dry run resolves the same nine settings "
            "the real path records in scan_manifest.json, with scan_region taking the "
            "value the case passes in, and that it leaves ./outputs empty."),
    }


CASES = {
    "psh_construction": case_psh_construction,
    "exposure_boundary": case_exposure_boundary,
    "salt_bridge_pair": case_salt_bridge_pair,
    "sfvcsp_signs": case_sfvcsp_signs,
    "nanobody_sfvcsp": case_nanobody_sfvcsp,
    "dry_run_minimal": case_dry_run_minimal,
}


def main(argv):
    if "--list" in argv:
        for name in CASES:
            print(name)
        return 0
    positional = [a for a in argv[1:] if not a.startswith("--")]
    if not positional:
        print("make_models: an output directory is required", file=sys.stderr)
        return 2
    outdir = positional[0]

    case, models_state, top_n = "psh_construction", "staged", 10
    for index, argument in enumerate(argv):
        if argument == "--case" and index + 1 < len(argv):
            case = argv[index + 1]
        if argument == "--models" and index + 1 < len(argv):
            models_state = argv[index + 1]
        if argument == "--top-n" and index + 1 < len(argv):
            top_n = int(argv[index + 1])
    if case not in CASES:
        print(f"make_models: unknown case {case!r}; known: {', '.join(CASES)}",
              file=sys.stderr)
        return 2

    os.makedirs(outdir, exist_ok=True)
    expected = CASES[case](outdir, models_state, top_n)
    with open(os.path.join(outdir, "expected.json"), "w") as handle:
        json.dump(expected, handle, indent=2)
    print(f"{case}: wrote {outdir}/inputs and expected.json "
          f"({len(expected['clones'])} clone(s))")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
