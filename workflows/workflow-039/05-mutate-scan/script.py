#!/usr/bin/env python3
"""Node 05 — Mutation Scan.

Propose point mutants with AbLang2, then re-screen every proposal so none trades one risk for
another.

How the model is used: `ablang2.pretrained(model_to_use='ablang2-paired')` called with
`mode='probability'` returns, per clone, an array of shape [len(formatted), vocab] of softmax
probabilities over the amino acid at each position. Vocabulary indices come from
`ablang.tokenizer.aa_to_token`, not from a hardcoded order.

The input is a **`[heavy, light]` pair**, not a joined string, and the rows are indexed against
the string AbLang2 builds from that pair internally -- `"<VH>|<VL>"`, or `"<VH>|"` for a
nanobody -- which is four characters longer than `"VH|VL"`. Both of those were documented the
other way round here for this node's whole history, and the code implemented what this
paragraph said: it passed `["VH|VL"]`, which AbLang2 wraps in a one-element list and then
unpacks into two names, so the node raised on every clone it was ever given. The offsets it
carried for the row-to-residue map (`{"VH": 0, "VL": len(VH) + 1}`) were wrong by one in VH and
by three in VL, and that second defect would have survived fixing the first one in silence --
the rows exist, the probabilities are real, and every proposal would simply have named the
wrong residue. So the offsets are now read off AbLang2's own `add_extra_tokens` and then
**verified** against each chain's annotated sequence before a single position is scored; a
clone whose mapping cannot be verified is failed, never guessed at.

With `scan_stepwise_masking=true` each scanned position is masked before scoring, which is the
more standard way to ask a masked language model what belongs at a position, at the cost of one
forward pass per position instead of one per clone.

A proposal is kept when:
  * the alternative residue scores higher than the wild-type residue at that position, and
  * the mutated sequence introduces no new liability motif, and
  * the substitution does not worsen the sequence-level charge and hydrophobicity picture in
    the direction the clone is already flagged for.

The second and third rules are the point of the node. A language model will happily suggest an
asparagine that completes an N-glycosylation sequon, or a lysine that deepens a positive patch
on a clone already flagged for PPC. Dropped proposals are written out with the reason, so the
screen is auditable rather than invisible.

**These are likelihood-based proposals, not affinity predictions.** No antigen is considered
anywhere in this workflow, so nothing here can speak to binding. A high-probability mutant is
one that looks like a natural antibody. Treat every row as a bench hypothesis.

The motif definitions come from node 01's annotations.json rather than being redeclared here,
so a custom motif set configured in node 01 governs the re-screen too.

Supports --dry-run: resolve and print every setting, then exit 0 without loading weights.
"""
import csv
import json
import os
import re
import sys
import time

os.environ.setdefault("HF_HUB_OFFLINE", "1")

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
SCAN_REGIONS = {"cdr", "cdrh3", "all"}

# Kyte & Doolittle comes from biopython at runtime; this is only the charge table, which the
# TAP paper specifies directly.
RESIDUE_CHARGE = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}


def fail(message):
    print(f"ERROR: {message}", flush=True)
    sys.exit(1)


def warn(message):
    print(f"WARNING: {message}", flush=True)


def read_json(path, label, required=True):
    if not os.path.exists(path):
        if required:
            fail(f"{label} not found: {path}. The upstream node must run first.")
        return {}
    try:
        with open(path) as handle:
            return json.load(handle)
    except Exception as exc:
        fail(f"Could not read {label} ('{path}'): {exc}")


def package_version(name):
    try:
        from importlib.metadata import version

        return version(name)
    except Exception:
        return "unknown"


def write_empty(settings, reason):
    """Every declared output is always written: an empty table plus an explicit disabled flag."""
    with open("./outputs/proposals.csv", "w", newline="") as handle:
        csv.DictWriter(handle, fieldnames=PROPOSAL_FIELDS).writeheader()
    with open("./outputs/scan_manifest.json", "w") as handle:
        json.dump(
            {"enabled": False, "reason": reason, "settings": settings, "n_proposals": 0},
            handle,
            indent=2,
        )
    print(f"Scan not run: {reason}", flush=True)


PROPOSAL_FIELDS = [
    "clone_id",
    "chain",
    "position",
    "region",
    "wild_type",
    "mutant",
    "wt_probability",
    "mutant_probability",
    "probability_gain",
    "rank",
    "verdict",
    "reason",
]


def find_motif_hits(sequence, motifs):
    """Set of (motif name, start offset) hits, for before/after comparison."""
    hits = set()
    for motif in motifs:
        for match in re.finditer(f"(?={motif['pattern']})", sequence):
            hits.add((motif["name"], match.start()))
    return hits


def introduced_motifs(original, mutated, motifs):
    """Motif names hit at a position the substitution newly put them at.

    Compared as (name, offset) pairs rather than as bare names. Comparing names alone made
    this screen inert for the one case the node exists to catch: once a chain carried an
    N-X-S/T sequon anywhere -- and most do, as the default set also includes the
    near-ubiquitous M and N[SHAT] motifs -- a substitution that completed a *second* sequon
    reported as introducing nothing, because the name was already in the before-set, and
    the proposal was kept. A point substitution does not change the sequence's length, so
    the offsets of the two hit sets line up exactly and the coordinate that makes the
    comparison precise was being discarded.

    A substitution that destroys a hit and creates one of the same name elsewhere is
    therefore caught, and one that merely leaves an existing hit standing is not.
    """
    before = find_motif_hits(original, motifs)
    after = find_motif_hits(mutated, motifs)
    return sorted({name for name, _ in after - before})


def creates_unpaired_cysteine(original, mutated):
    """True when the substitution leaves an odd cysteine count where there was an even one.

    Deliberately asymmetric. Any *change* of parity would also block a substitution that
    removes an already-unpaired cysteine, which is a repair rather than a risk — and repairing
    an unpaired thiol is one of the more useful things this scan could suggest.
    """
    return mutated.count("C") % 2 == 1 and original.count("C") % 2 == 0


def developability_direction(wild_type, mutant, flags, hydrophobicity):
    """Reject a substitution that pushes a clone further in a direction it is flagged for.

    This is a sequence-level guard, not a recomputation of the structural metrics: node 03's
    metrics need a structure, and the mutant has none. It uses node 03's flags to decide which
    direction is dangerous for this particular clone.
    """
    wt_charge = RESIDUE_CHARGE.get(wild_type, 0.0)
    mutant_charge = RESIDUE_CHARGE.get(mutant, 0.0)
    charge_delta = mutant_charge - wt_charge
    hydrophobicity_delta = hydrophobicity.get(mutant, 0.0) - hydrophobicity.get(wild_type, 0.0)

    if flags.get("ppc_cdr_vicinity") in {"amber", "red"} and charge_delta > 0:
        return (
            f"clone is flagged {flags['ppc_cdr_vicinity']} for positive-charge patches and this "
            "substitution adds positive charge in a CDR"
        )
    if flags.get("pnc_cdr_vicinity") in {"amber", "red"} and charge_delta < 0:
        return (
            f"clone is flagged {flags['pnc_cdr_vicinity']} for negative-charge patches and this "
            "substitution adds negative charge in a CDR"
        )
    if flags.get("psh_cdr_vicinity") == "red" and hydrophobicity_delta > 0:
        return (
            "clone is flagged red for surface hydrophobicity and this substitution is more "
            "hydrophobic"
        )
    return None


def scannable_positions(chain_label, residues, scan_region):
    """Indices into the chain's domain sequence that the scan may vary.

    These are positions in the residues list, and that is deliberately the right coordinate:
    node 01 builds `domain_sequence` as "".join(row["aa"] for row in rows), so
    domain_sequence[i] is rows[i] by construction. The neighbouring `seq_index` field is a
    different coordinate -- an offset into the clone's original input sequence, which starts
    wherever ANARCI found the domain -- so indexing domain_sequence with it would be wrong for
    any clone carrying a leader or constant region. Do not "fix" this to use seq_index.
    """
    selected = []
    for index, row in enumerate(residues):
        region = row.get("region", "")
        if scan_region == "all":
            keep = True
        elif scan_region == "cdr":
            keep = region.startswith("CDR")
        else:  # cdrh3
            keep = region == "CDR3" and chain_label == "VH"
        if keep:
            selected.append(index)
    return selected


def main():
    dry_run = "--dry-run" in sys.argv
    os.makedirs("./outputs", exist_ok=True)

    enabled = os.environ.get("PARAM_MUTATE_SCAN", "true").lower() == "true"
    scan_region = os.environ.get("PARAM_SCAN_REGION", "cdr")
    if scan_region not in SCAN_REGIONS:
        fail(f"scan_region must be one of {sorted(SCAN_REGIONS)}, got '{scan_region}'")
    stepwise = os.environ.get("PARAM_SCAN_STEPWISE_MASKING", "false").lower() == "true"
    max_mutants = int(os.environ.get("PARAM_MAX_MUTANTS_PER_CLONE", "20"))
    if max_mutants < 1:
        fail(f"max_mutants_per_clone must be at least 1, got {max_mutants}")
    seed = int(os.environ.get("PARAM_SEED", "42"))

    annotations = read_json("./inputs/annotations.json", "annotations.json")
    clones = annotations.get("clones") or []
    motifs = annotations.get("motifs") or []
    if not clones:
        fail("annotations.json contains no annotated clones.")
    if not motifs:
        warn(
            "annotations.json carries no motif definitions, so proposals cannot be re-screened "
            "for liabilities. Only the unpaired-cysteine and developability-direction rules will "
            "apply."
        )

    developability = read_json("./inputs/developability.json", "developability.json", required=False)
    flags_by_clone = {
        clone_id: (entry.get("flags") or {})
        for clone_id, entry in (developability.get("clones") or {}).items()
    }

    settings = {
        "mutate_scan": enabled,
        "scan_region": scan_region,
        "scan_stepwise_masking": stepwise,
        "max_mutants_per_clone": max_mutants,
        "seed": seed,
        "model": "ablang2-paired",
        "ablang2_version": package_version("ablang2"),
        "n_clones": len(clones),
        "n_motifs": len(motifs),
    }
    print(f"Resolved settings: {json.dumps(settings, indent=2)}", flush=True)

    if not enabled:
        write_empty(settings, "mutate_scan=false")
        return
    if dry_run:
        print("Dry run requested — not loading model weights.", flush=True)
        return

    from Bio.SeqUtils.ProtParamData import kd

    import ablang2

    # The row-to-residue layout belongs to AbLang2, so this node reads it from AbLang2
    # instead of restating it. If that helper ever moves, no mapping can be trusted and
    # the honest outcome is to stop, not to fall back on an assumed offset.
    try:
        from ablang2.pretrained import add_extra_tokens
    except ImportError as exc:
        fail(
            f"Could not import ablang2.pretrained.add_extra_tokens ({exc}). That function "
            "defines how the heavy and light chains are laid out in the scored rows, and "
            "without it the row-to-residue mapping would have to be assumed. Refusing to "
            "scan rather than propose mutations at positions this node cannot verify."
        )

    try:
        model = ablang2.pretrained(
            model_to_use="ablang2-paired", random_init=False, ncpu=1, device="cpu"
        )
    except Exception as exc:
        fail(
            f"Could not load AbLang2: {exc}. The weights are baked into the image at build "
            "time, so this is an image-build problem rather than a network one."
        )
    vocabulary = dict(model.tokenizer.aa_to_token)

    rows, failures = [], []
    counts = {"kept": 0, "dropped": 0}
    started = time.time()

    for record in clones:
        clone_id = record["clone_id"]
        chains = record.get("chains") or {}
        heavy = (chains.get("VH") or {}).get("domain_sequence") or ""
        light = (chains.get("VL") or {}).get("domain_sequence") or ""
        if not heavy:
            failures.append({"clone_id": clone_id, "reason": "no heavy chain"})
            continue

        # A pair, not a joined string: AbLang2's format_seq_input() wraps a bare string in a
        # one-element list and add_extra_tokens() then unpacks it into two names, which is how
        # this node raised ValueError on 100% of clones while still exiting 0.
        pair = [heavy, light]

        # Ask AbLang2 where the chains land rather than recomputing it. add_extra_tokens builds
        # "<VH>|<VL>", so VH starts at 1 and VL at len(VH) + 4 -- not at 0 and len(VH) + 1.
        formatted = add_extra_tokens(pair)
        offsets = {}
        vh_at = formatted.find(heavy) if heavy else -1
        if vh_at >= 0:
            offsets["VH"] = vh_at
        if light:
            # Searched past the heavy chain, so an antibody whose two chains are identical
            # does not map both of them onto the same rows.
            vl_at = formatted.find(light, vh_at + len(heavy) if vh_at >= 0 else 0)
            if vl_at >= 0:
                offsets["VL"] = vl_at

        # Verified, not assumed. Each chain must actually sit at the offset just computed,
        # measured against the sequence node 01 annotated -- the fact this node is given,
        # rather than one it re-derives.
        misplaced = sorted(
            label
            for label, off in offsets.items()
            for want in [((chains.get(label) or {}).get("domain_sequence") or "")]
            if formatted[off : off + len(want)] != want
        )
        if misplaced or not offsets:
            reason = (
                "could not verify where %s sits in the string AbLang2 scores internally; "
                "the row-to-residue mapping cannot be trusted"
                % (", ".join(misplaced) if misplaced else "either chain")
            )
            failures.append({"clone_id": clone_id, "reason": reason})
            print(f"  {clone_id}: FAILED — {reason}", flush=True)
            continue

        positions = []
        for chain_label in ("VH", "VL"):
            chain = chains.get(chain_label)
            if not chain:
                continue
            for index in scannable_positions(
                chain_label, chain.get("residues") or [], scan_region
            ):
                positions.append((chain_label, index))
        if not positions:
            failures.append(
                {
                    "clone_id": clone_id,
                    "reason": f"no positions in scan_region='{scan_region}'",
                }
            )
            continue

        try:
            if stepwise:
                probabilities = model(
                    [pair], mode="probability", stepwise_masking=True
                )[0]
            else:
                probabilities = model([pair], mode="probability")[0]
        except Exception as exc:
            failures.append({"clone_id": clone_id, "reason": f"{type(exc).__name__}: {exc}"})
            print(f"  {clone_id}: FAILED — {exc}", flush=True)
            continue

        # Exactly, not "at least". The old `<` comparison was against the joined "VH|VL"
        # string, so the 234 rows AbLang2 actually returns for a 230-character query passed
        # the guard that existed to catch precisely this.
        if len(probabilities) != len(formatted):
            failures.append(
                {
                    "clone_id": clone_id,
                    "reason": (
                        f"AbLang2 returned {len(probabilities)} rows for the "
                        f"{len(formatted)}-character string it formats internally; the "
                        "row-to-residue mapping cannot be trusted"
                    ),
                }
            )
            continue

        clone_flags = flags_by_clone.get(clone_id, {})
        candidates = []

        for chain_label, index in positions:
            chain = chains[chain_label]
            residues = chain.get("residues") or []
            sequence = chain.get("domain_sequence") or ""
            offset = offsets.get(chain_label)
            if offset is None:
                continue
            row_index = offset + index
            if row_index >= len(probabilities) or index >= len(sequence):
                continue

            row = probabilities[row_index]
            wild_type = sequence[index]
            wt_token = vocabulary.get(wild_type)
            if wt_token is None or wt_token >= len(row):
                continue
            wt_probability = float(row[wt_token])

            for mutant in AMINO_ACIDS:
                if mutant == wild_type:
                    continue
                token = vocabulary.get(mutant)
                if token is None or token >= len(row):
                    continue
                mutant_probability = float(row[token])
                if mutant_probability <= wt_probability:
                    continue

                mutated = sequence[:index] + mutant + sequence[index + 1 :]
                verdict, reason = "kept", ""

                new_motifs = introduced_motifs(sequence, mutated, motifs)
                if new_motifs:
                    verdict = "dropped"
                    reason = f"introduces liability motif(s): {', '.join(new_motifs)}"
                elif creates_unpaired_cysteine(sequence, mutated):
                    verdict = "dropped"
                    reason = "leaves an odd cysteine count, risking an unpaired thiol"
                else:
                    direction = developability_direction(
                        wild_type, mutant, clone_flags, kd
                    )
                    if direction:
                        verdict, reason = "dropped", direction

                residue_row = residues[index] if index < len(residues) else {}
                candidates.append(
                    {
                        "clone_id": clone_id,
                        "chain": chain_label,
                        "position": (
                            f"{residue_row.get('position', index + 1)}"
                            f"{residue_row.get('insertion', '')}"
                        ),
                        "region": residue_row.get("region", ""),
                        "wild_type": wild_type,
                        "mutant": mutant,
                        "wt_probability": round(wt_probability, 4),
                        "mutant_probability": round(mutant_probability, 4),
                        "probability_gain": round(mutant_probability - wt_probability, 4),
                        "verdict": verdict,
                        "reason": reason,
                    }
                )

        # Rank by probability gain; ties broken deterministically by position and residue so a
        # rerun with the same seed gives the same table.
        candidates.sort(
            key=lambda item: (
                -item["probability_gain"],
                item["chain"],
                str(item["position"]),
                item["mutant"],
            )
        )

        kept = [item for item in candidates if item["verdict"] == "kept"][:max_mutants]
        for rank, item in enumerate(kept, start=1):
            item["rank"] = rank
        dropped = [item for item in candidates if item["verdict"] == "dropped"]
        for item in dropped:
            item["rank"] = ""

        rows.extend(kept)
        rows.extend(dropped)
        counts["kept"] += len(kept)
        counts["dropped"] += len(dropped)

        print(
            f"  {clone_id}: {len(kept)} proposal(s) kept, {len(dropped)} dropped by the "
            f"re-screen, over {len(positions)} scanned position(s)",
            flush=True,
        )
        if candidates and not kept:
            print(
                f"    every proposal for {clone_id} was dropped — the re-screen is working; "
                "read the reasons in proposals.csv",
                flush=True,
            )

    with open("./outputs/proposals.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PROPOSAL_FIELDS, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    manifest = {
        "enabled": True,
        "settings": settings,
        "n_proposals": counts["kept"],
        "n_dropped": counts["dropped"],
        "n_clones_scanned": len(clones) - len(failures),
        "failures": failures,
        "elapsed_seconds": round(time.time() - started, 1),
        "row_mapping": (
            "offsets read from ablang2.pretrained.add_extra_tokens and verified against each "
            "chain's annotated domain_sequence before scoring"
        ),
        "screen_rules": [
            "mutant probability must exceed the wild-type probability at that position",
            "no new liability motif may be introduced (motif set from node 01)",
            "the substitution must not leave an odd cysteine count where there was an even one",
            "the substitution must not push a flagged clone further in its flagged direction",
        ],
        "caveat": (
            "Proposals are AbLang2 probabilities: they say a residue looks natural at that "
            "position, not that it binds better. No antigen is considered anywhere in this "
            "workflow, so these are bench hypotheses rather than affinity predictions."
        ),
    }
    with open("./outputs/scan_manifest.json", "w") as handle:
        json.dump(manifest, handle, indent=2)

    print(
        f"Proposed {counts['kept']} mutant(s) across "
        f"{manifest['n_clones_scanned']} clone(s); {counts['dropped']} dropped; "
        f"{manifest['elapsed_seconds']}s",
        flush=True,
    )
    if failures:
        warn(f"{len(failures)} clone(s) could not be scanned; see scan_manifest.json.")
    if not flags_by_clone:
        warn(
            "No developability flags were available, so the direction rule could not consider "
            "which risk each clone already carries. Run node 03 first for the full re-screen."
        )


if __name__ == "__main__":
    main()
