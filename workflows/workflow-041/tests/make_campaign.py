#!/usr/bin/env python3
"""Build a synthetic display campaign whose right answer is known in advance.

Four things are planted deliberately, because each one is a way the pipeline could be wrong
while still producing a confident-looking ranking:

  * **TARGET** — rises steeply in the target arm and not in the control. The pipeline must rank
    it first and call it significant. If it does not, the pipeline cannot find a binder.
  * **STICKY** — rises just as steeply in *both* arms. This is the plastic/blocking-agent/
    capture-reagent binder, and it is the whole reason a control arm exists. A pipeline that
    ranks on enrichment alone puts it at the top; this one must not call it significant.
  * **ABUNDANT0** — already dominant in the naive library and flat thereafter. Its enrichment is
    ~1, so it must not be shortlisted on frequency alone, and its round-0 frequency must be
    visible in the output.
  * **DUPBURST** — a single clone inflated by a PCR-duplicate-like burst in one replicate only.
    Without UMIs the pipeline cannot deduplicate it, so it must surface as poor replicate
    concordance rather than as a binder.

Sequences come from abstar's own generator, so they are real V(D)J rearrangements against the
bundled OGRDB germlines rather than hand-typed strings that might not annotate at all.

Usage:  python3 tests/make_campaign.py <output_dir> [--small]
"""
import argparse
import gzip
import json
import os
import random
import sys

# Round -> relative abundance, per planted clone. Background clones share what is left.
PLANTED = {
    "TARGET":    {"target": {0: 1.0, 1: 6.0, 2: 40.0, 3: 220.0}, "control": {1: 1.0, 2: 1.0, 3: 1.0}},
    "STICKY":    {"target": {0: 1.0, 1: 5.0, 2: 35.0, 3: 190.0}, "control": {1: 5.0, 2: 34.0, 3: 185.0}},
    "ABUNDANT0": {"target": {0: 60.0, 1: 55.0, 2: 55.0, 3: 58.0}, "control": {1: 57.0, 2: 56.0, 3: 55.0}},
    "DUPBURST":  {"target": {0: 1.0, 1: 1.0, 2: 1.0, 3: 1.0}, "control": {1: 1.0, 2: 1.0, 3: 1.0}},
}
# DUPBURST is additionally spiked into exactly one target replicate at the final round.
DUPBURST_SPIKE = {"round": 3, "arm": "target", "replicate": "1", "extra_reads": 900}

ROUNDS = [0, 1, 2, 3]
REPLICATES = ["1", "2"]


def revcomp(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def build_clone_pool(n_background, seed):
    """Generate distinct IGH rearrangements: four planted clones plus background."""
    try:
        import abstar
    except ImportError:
        print(
            "ERROR: abstar is required to build fixtures. Inside the image it is installed; "
            "outside, pip install abstar==1.1.0",
            file=sys.stderr,
        )
        raise SystemExit(1)

    wanted = len(PLANTED) + n_background
    # Over-generate in batches and keep only distinct, productive CDR3s, so no two "different"
    # clones collapse into one clonotype at node 05 and silently break an expectation. The yield
    # per batch is well under half, so this loops rather than guessing a multiplier.
    seen = set()
    picked = []
    for attempt in range(12):
        frame = abstar.generate(
            max(wanted * 6, 120), "IGH", seed=seed + attempt, preset="naive", constant=None
        )
        for row in frame.iter_rows(named=True):
            cdr3 = row.get("cdr3_aa")
            sequence = row.get("sequence")
            if not cdr3 or not sequence or cdr3 in seen:
                continue
            if not row.get("productive"):
                continue
            seen.add(cdr3)
            picked.append({"sequence": sequence, "cdr3_aa": cdr3, "cdr3_nt": row.get("cdr3") or ""})
            if len(picked) == wanted:
                break
        if len(picked) == wanted:
            break
    if len(picked) < wanted:
        raise SystemExit(f"only {len(picked)} distinct productive clones generated, wanted {wanted}")

    names = list(PLANTED) + [f"BG{i:03d}" for i in range(n_background)]
    return {name: picked[index] for index, name in enumerate(names)}


# Nucleotides kept either side of the CDR3 when cutting a CDR3 amplicon. 3 nt upstream brings in
# the conserved cysteine of FR3 and 12 nt downstream brings in the FR4 W-G-x-G motif, which is
# what the real SRP158510 amplicon carries: its 76 nt reads translate to `...VYC` + CDR H3 +
# `WGQG` and nothing else. Measured from SRR7726452, not assumed.
AMPLICON_UPSTREAM_NT = 3
AMPLICON_DOWNSTREAM_NT = 12


def cdr3_amplicon(sequence, cdr3_nt):
    """Cut the short CDR3 amplicon out of a full rearrangement, or return None if it cannot be.

    Returns None rather than a guess when the CDR3 nucleotides are not found in the sequence or
    sit too close to either end to carry both flanks: a fixture built from a silently truncated
    amplicon would test the wrong thing.
    """
    if not cdr3_nt:
        return None
    start = sequence.find(cdr3_nt)
    if start < AMPLICON_UPSTREAM_NT:
        return None
    end = start + len(cdr3_nt)
    if end + AMPLICON_DOWNSTREAM_NT > len(sequence):
        return None
    return sequence[start - AMPLICON_UPSTREAM_NT : end + AMPLICON_DOWNSTREAM_NT]


def abundance(name, round_number, arm, n_background):
    if name in PLANTED:
        table = PLANTED[name]["target" if arm in ("target", "naive") else "control"]
        return table.get(round_number, table.get(max(table), 1.0))
    return 1.0


def sample_reads(pool, round_number, arm, depth, rng, n_background):
    names = list(pool)
    weights = [abundance(n, round_number, arm, n_background) for n in names]
    return rng.choices(names, weights=weights, k=depth)


def mutate(sequence, rng, rate):
    """A light sprinkle of substitutions, so dereplication sees realistic over-splitting."""
    if rate <= 0:
        return sequence
    bases = list(sequence)
    for index in range(len(bases)):
        if rng.random() < rate:
            bases[index] = rng.choice("ACGT")
    return "".join(bases)


def write_pair(path_r1, path_r2, reads, rng, read_length, error_rate):
    """Write a read pair per sequence, or R1 alone when `path_r2` is None (single-end).

    Single-end reads cover the whole amplicon rather than its two ends: there is no mate to
    merge with, so a truncated R1 would leave no read spanning CDR3 and the fixture would
    exercise the single-end path with nothing annotatable in it.
    """
    opener = gzip.open if path_r1.endswith(".gz") else open
    if path_r2 is None:
        with opener(path_r1, "wt") as f1:
            for index, sequence in enumerate(reads):
                full = mutate(sequence, rng, error_rate)
                f1.write(f"@read{index}\n{full}\n+\n{'I' * len(full)}\n")
        return
    with opener(path_r1, "wt") as f1, opener(path_r2, "wt") as f2:
        for index, sequence in enumerate(reads):
            full = mutate(sequence, rng, error_rate)
            r1 = full[:read_length]
            r2 = revcomp(full[-read_length:])
            f1.write(f"@read{index}/1\n{r1}\n+\n{'I' * len(r1)}\n")
            f2.write(f"@read{index}/2\n{r2}\n+\n{'I' * len(r2)}\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output_dir")
    parser.add_argument("--small", action="store_true", help="shallower samples, for a fast run")
    parser.add_argument("--seed", type=int, default=20261224)
    parser.add_argument("--background", type=int, default=30)
    parser.add_argument("--no-control", action="store_true", help="omit the control arm entirely")
    parser.add_argument("--no-round0", action="store_true", help="omit the naive library")
    parser.add_argument("--depth", type=int, default=None, help="reads per sample; overrides --small")
    parser.add_argument("--gzip", action="store_true", help="write .fastq.gz instead of .fastq")
    parser.add_argument(
        "--single-end",
        action="store_true",
        help="write R1 only and leave the manifest's r2 column empty",
    )
    parser.add_argument(
        "--cdr3-amplicon",
        action="store_true",
        help=(
            "emit a short CDR3 amplicon (conserved cysteine + CDR3 + FR4 motif) instead of the "
            "full rearrangement, as SRP158510 did. Implies --single-end"
        ),
    )
    args = parser.parse_args()
    if args.cdr3_amplicon:
        args.single_end = True

    rng = random.Random(args.seed)
    depth = args.depth if args.depth else (400 if args.small else 2500)
    read_length = 250
    error_rate = 0.001

    reads_dir = os.path.join(args.output_dir, "reads")
    os.makedirs(reads_dir, exist_ok=True)

    pool = build_clone_pool(args.background, args.seed)
    if args.cdr3_amplicon:
        # Replace each clone's sequence with its amplicon. A clone whose CDR3 cannot be cut out
        # with both flanks is dropped rather than emitted truncated, and the count is printed, so
        # a fixture that lost clones cannot be mistaken for one where extraction failed.
        trimmed, dropped = {}, []
        for name, info in pool.items():
            amplicon = cdr3_amplicon(info["sequence"], info["cdr3_nt"])
            if amplicon is None:
                dropped.append(name)
                continue
            trimmed[name] = dict(info, sequence=amplicon)
        missing_planted = [n for n in dropped if n in PLANTED]
        if missing_planted:
            raise SystemExit(
                f"planted clones {missing_planted} have no cuttable CDR3 amplicon; the fixture "
                "would not contain the clones its expectations name"
            )
        if dropped:
            print(f"cdr3-amplicon: dropped {len(dropped)} background clones with no cuttable CDR3")
        pool = trimmed
    truth = {name: {"cdr3_aa": info["cdr3_aa"]} for name, info in pool.items()}

    manifest = [["round", "arm", "replicate", "r1", "r2"]]

    for round_number in ROUNDS:
        if round_number == 0 and args.no_round0:
            continue
        arms = ["naive"] if round_number == 0 else (["target"] if args.no_control else ["target", "control"])
        for arm in arms:
            replicates = ["1"] if round_number == 0 else REPLICATES
            for replicate in replicates:
                names = sample_reads(pool, round_number, arm, depth, rng, args.background)
                if (
                    round_number == DUPBURST_SPIKE["round"]
                    and arm == DUPBURST_SPIKE["arm"]
                    and replicate == DUPBURST_SPIKE["replicate"]
                ):
                    extra = DUPBURST_SPIKE["extra_reads"] // (1 if not args.small else 4)
                    names += ["DUPBURST"] * extra
                    rng.shuffle(names)

                sequences = [pool[n]["sequence"] for n in names]
                stem = f"r{round_number}_{arm}_{replicate}"
                suffix = "fastq.gz" if args.gzip else "fastq"
                r1 = os.path.join(reads_dir, f"{stem}_R1.{suffix}")
                r2 = None if args.single_end else os.path.join(reads_dir, f"{stem}_R2.{suffix}")
                write_pair(r1, r2, sequences, rng, read_length, error_rate)
                manifest.append([
                    round_number,
                    arm,
                    replicate,
                    f"{stem}_R1.{suffix}",
                    "" if args.single_end else f"{stem}_R2.{suffix}",
                ])

    manifest_path = os.path.join(args.output_dir, "campaign_manifest.csv")
    with open(manifest_path, "w") as handle:
        for row in manifest:
            handle.write(",".join(str(c) for c in row) + "\n")

    with open(os.path.join(args.output_dir, "truth.json"), "w") as handle:
        json.dump(
            {
                "seed": args.seed,
                "depth": depth,
                "planted": {k: PLANTED[k] for k in PLANTED},
                "dupburst_spike": DUPBURST_SPIKE,
                "clones": truth,
                "n_background": args.background,
                "has_control": not args.no_control,
                "has_round0": not args.no_round0,
            },
            handle,
            indent=2,
        )

    print(f"wrote {len(manifest) - 1} samples to {reads_dir}")
    print(f"manifest: {manifest_path}")
    for name in PLANTED:
        print(f"  planted {name}: CDR3 {truth[name]['cdr3_aa']}")


if __name__ == "__main__":
    main()
