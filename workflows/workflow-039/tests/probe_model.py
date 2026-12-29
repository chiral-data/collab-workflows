#!/usr/bin/env python3
"""Measure a PDB by hand, so the suite does not check the code with the code.

`ATOM`/`HETATM` records are read off the fixed columns of the PDB specification here -- no
biotite, no Biopython, no numpy, and nothing imported from any node. Node 03's numbers all
come out of biotite's `sasa` and its structure object; a probe that went through the same
library would share its conventions, and when the two agreed we would not know whether that
meant the node was right (§D11).

What it reports, chosen for the quantities node 03 actually derives:

* `chains` -- residues and atoms per chain, and the residue numbering as written. Node 02
  writes the model, node 03 joins it back to node 01's numbering, and that join is the defect
  class CLAUDE.md names: if the residue ids drift, a liability is read off the wrong residue
  and nothing fails.
* `salt_bridge_candidates` -- every cation-N to anion-O pair within the 3.2 A cutoff, with its
  distance. This is the only way to falsify node 03's salt-bridge set from outside, and the
  substitution it triggers (glycine's hydrophobicity, zero charge) moves PSH, PPC and PNC
  together.
* `pairs_within` -- how many residue pairs fall inside a given centre-to-centre cutoff, so the
  pair count node 03 reports for PSH can be checked against a count taken another way.
* `neighbours_within` -- the 4 A adjacency that grows the CDR vicinity out from its seeds.
* `b_factors` -- node 02 writes the per-residue error estimate into the B-factor column, and
  the report is required to show it beside any structure-derived metric. If the column is all
  zeros or all the same, that requirement is being met vacuously.

Distances are computed between the atoms themselves, in double precision, with no cutoff
acceleration -- it is O(n^2) over a few hundred atoms and the clarity is worth more than the
speed here.

Run standalone to print the table:

    python3 -I tests/probe_model.py <pdb-file-or-dir> [...]
"""
import json
import math
import os
import sys

# The atoms that carry the charge, by residue and atom name. Written out here rather than
# imported from node 03's CATION_ATOMS/ANION_ATOMS, because agreeing with the node's table is
# not evidence that the table is right.
CATION_ATOMS = {"LYS": {"NZ"}, "ARG": {"NE", "NH1", "NH2"}}
ANION_ATOMS = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}}
SALT_BRIDGE_CUTOFF = 3.2


def parse_pdb(path):
    """Residues in file order, each with its atoms. Fixed columns, per the PDB spec."""
    residues, index = [], {}
    with open(path) as handle:
        for line in handle:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            atom_name = line[12:16].strip()
            res_name = line[17:20].strip()
            chain = line[21:22].strip() or " "
            res_seq = line[22:26].strip()
            icode = line[26:27].strip()
            try:
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            except ValueError:
                continue
            try:
                bfactor = float(line[60:66])
            except ValueError:
                bfactor = None
            key = (chain, res_seq, icode)
            if key not in index:
                index[key] = len(residues)
                residues.append(
                    {
                        "chain": chain,
                        "res_seq": res_seq,
                        "insertion_code": icode,
                        "res_name": res_name,
                        "atoms": [],
                        "b_factors": [],
                    }
                )
            residues[index[key]]["atoms"].append({"name": atom_name, "xyz": (x, y, z)})
            if bfactor is not None:
                residues[index[key]]["b_factors"].append(bfactor)
    return residues


def distance(a, b):
    return math.sqrt(sum((p - q) ** 2 for p, q in zip(a, b)))


def centroid(residue):
    atoms = residue["atoms"]
    if not atoms:
        return (0.0, 0.0, 0.0)
    return tuple(sum(a["xyz"][i] for a in atoms) / len(atoms) for i in range(3))


def min_atom_distance(one, two):
    return min(
        (distance(a["xyz"], b["xyz"]) for a in one["atoms"] for b in two["atoms"]),
        default=float("inf"),
    )


def salt_bridge_candidates(residues):
    """Cation-N to anion-O within the cutoff. Reported as pairs with their distance."""
    found = []
    for i, one in enumerate(residues):
        cations = CATION_ATOMS.get(one["res_name"], set())
        if not cations:
            continue
        for j, two in enumerate(residues):
            anions = ANION_ATOMS.get(two["res_name"], set())
            if not anions:
                continue
            best = None
            for a in one["atoms"]:
                if a["name"] not in cations:
                    continue
                for b in two["atoms"]:
                    if b["name"] not in anions:
                        continue
                    d = distance(a["xyz"], b["xyz"])
                    if best is None or d < best[0]:
                        best = (d, a["name"], b["name"])
            if best and best[0] <= SALT_BRIDGE_CUTOFF:
                found.append(
                    {
                        "cation": f"{one['res_name']}{one['res_seq']}{one['insertion_code']}",
                        "cation_atom": best[1],
                        "anion": f"{two['res_name']}{two['res_seq']}{two['insertion_code']}",
                        "anion_atom": best[2],
                        "distance": round(best[0], 4),
                        "indices": [i, j],
                    }
                )
    return found


def pairs_within(residues, cutoff):
    """Residue pairs whose centroids fall inside a cutoff, and the same by closest atom.

    Both, because node 03 uses a centroid pre-filter and then a closest-atom test, and a
    pre-filter that is too tight silently drops pairs the real test would have kept.
    """
    by_centroid, by_atom = 0, 0
    centroids = [centroid(r) for r in residues]
    for i in range(len(residues)):
        for j in range(i + 1, len(residues)):
            if distance(centroids[i], centroids[j]) <= cutoff:
                by_centroid += 1
            if min_atom_distance(residues[i], residues[j]) <= cutoff:
                by_atom += 1
    return {"cutoff": cutoff, "by_centroid": by_centroid, "by_closest_atom": by_atom}


def neighbours_within(residues, cutoff):
    out = {}
    for i in range(len(residues)):
        near = [
            j
            for j in range(len(residues))
            if j != i and min_atom_distance(residues[i], residues[j]) <= cutoff
        ]
        if near:
            out[i] = near
    return out


def probe(path):
    residues = parse_pdb(path)
    chains = {}
    for residue in residues:
        entry = chains.setdefault(
            residue["chain"], {"n_residues": 0, "n_atoms": 0, "res_seqs": []}
        )
        entry["n_residues"] += 1
        entry["n_atoms"] += len(residue["atoms"])
        entry["res_seqs"].append(residue["res_seq"] + residue["insertion_code"])

    all_b = [b for r in residues for b in r["b_factors"]]
    return {
        "path": path,
        "n_residues": len(residues),
        "n_atoms": sum(len(r["atoms"]) for r in residues),
        "chains": {
            name: {
                "n_residues": entry["n_residues"],
                "n_atoms": entry["n_atoms"],
                "first_res_seq": entry["res_seqs"][0] if entry["res_seqs"] else None,
                "last_res_seq": entry["res_seqs"][-1] if entry["res_seqs"] else None,
                "numbering_is_contiguous": is_contiguous(entry["res_seqs"]),
            }
            for name, entry in sorted(chains.items())
        },
        "sequence_by_chain": {
            name: "".join(
                three_to_one(r["res_name"]) for r in residues if r["chain"] == name
            )
            for name in sorted(chains)
        },
        "salt_bridge_candidates": salt_bridge_candidates(residues),
        "pairs_within_7_5": pairs_within(residues, 7.5),
        "neighbours_within_4": neighbours_within(residues, 4.0),
        "b_factors": {
            "n": len(all_b),
            "min": round(min(all_b), 4) if all_b else None,
            "max": round(max(all_b), 4) if all_b else None,
            "all_identical": bool(all_b) and len(set(all_b)) == 1,
        },
    }


def is_contiguous(res_seqs):
    """True when the numbering steps by one with no insertion codes and no gaps."""
    try:
        numbers = [int(s) for s in res_seqs]
    except ValueError:
        return False
    return all(b - a == 1 for a, b in zip(numbers, numbers[1:]))


THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def three_to_one(name):
    return THREE_TO_ONE.get(name.upper(), "X")


def main():
    if len(sys.argv) < 2:
        print(__doc__.strip(), file=sys.stderr)
        return 2
    paths = []
    for arg in sys.argv[1:]:
        if os.path.isdir(arg):
            paths += [
                os.path.join(arg, n) for n in sorted(os.listdir(arg)) if n.endswith(".pdb")
            ]
        else:
            paths.append(arg)
    out = [probe(p) for p in paths]
    for record in out:
        print(f"\n== {record['path']} ==")
        print(f"  {record['n_residues']} residues, {record['n_atoms']} atoms")
        for name, chain in record["chains"].items():
            flag = "" if chain["numbering_is_contiguous"] else "  NUMBERING NOT CONTIGUOUS"
            print(
                f"  chain {name}: {chain['n_residues']} residues "
                f"{chain['first_res_seq']}..{chain['last_res_seq']}, "
                f"{chain['n_atoms']} atoms{flag}"
            )
        bridges = record["salt_bridge_candidates"]
        print(f"  salt-bridge candidates within {SALT_BRIDGE_CUTOFF} A: {len(bridges)}")
        for b in bridges:
            print(
                f"    {b['cation']}:{b['cation_atom']} - {b['anion']}:{b['anion_atom']}"
                f"  {b['distance']} A"
            )
        pw = record["pairs_within_7_5"]
        print(
            f"  pairs within 7.5 A: {pw['by_closest_atom']} by closest atom, "
            f"{pw['by_centroid']} by centroid"
        )
        bf = record["b_factors"]
        note = "  ALL IDENTICAL -- carries no per-residue error" if bf["all_identical"] else ""
        print(f"  B-factors: n={bf['n']} min={bf['min']} max={bf['max']}{note}")
    if os.environ.get("PROBE_JSON"):
        with open(os.environ["PROBE_JSON"], "w") as handle:
            json.dump(out, handle, indent=2)
        print(f"\nwrote {os.environ['PROBE_JSON']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
