#!/usr/bin/env python3
"""Measure a panel file by hand, so the suite does not check the code with the code.

The CSV and FASTA are parsed directly here -- no `csv` module, no Biopython, no ANARCI, and
nothing imported from any node. The point of the fixture suite is to compare what a node
*reported* against what the file *contains*, and a measurement taken through the same reader
as the node would share the node's assumptions and agree with it for the wrong reason (§D11).

With a CSV in particular the risk is not that `csv` is buggy -- it is not -- but that node 01
makes four interpretive decisions on the way in, and reusing its reader would reuse all four:

* **Column aliasing.** The heavy chain may be `vh`, `vhh`, `heavy` or `h`; the id may be
  `clone_id`, `id` or `name`. Picking the wrong column gives a complete, plausible panel of
  the wrong sequences.
* **Sequence cleaning.** Whitespace, dashes and asterisks are stripped and the rest
  upper-cased, so the string the node numbers is not the string in the file. This probe
  reports both, and whether they differ, because a liability position is only addressable
  against one of them.
* **The clone_id fallback.** A blank id becomes `clone_NNNN` numbered by row. That is a
  decision, and if the row numbering is off by one every clone in the report is mislabelled
  while every sequence is right -- which is the worst kind of wrong, because the numbers are
  all correct.
* **FASTA pairing.** Records are paired by a `_VH` / `_VL` name convention, so a missing or
  doubled suffix is a mis-pair rather than an error, and a mis-paired VH/VL yields a
  perfectly ordinary SFvCSP for an antibody that does not exist.

What it reports, chosen for the defects this workflow can actually have:

* `clone_ids` and `id_source` -- the id as written, or the positional fallback this probe
  derives independently.
* `vh_raw_len` / `vh_len` and the same for the light chain, so a cleaning step that removed
  something the node then numbered is visible.
* `n_cys` per chain and `cys_parity` -- the unpaired-cysteine liability is a parity claim, and
  this is the only number that can falsify it from outside.
* `sequons` -- N-X-S/T positions found by this file's own regex, zero-based into the cleaned
  sequence. Node 01 reports them against its numbering; the join between the two is the thing
  that breaks silently.
* `duplicate_ids` -- clone_id is the join key for all seven nodes.

Run standalone to print the table:

    python3 -I tests/probe_panel.py <panel-file> [...]
"""
import json
import os
import re
import sys

# This probe's own notion of a sequon, deliberately written out rather than imported from
# node 01's DEFAULT_MOTIFS. If the two disagree, that is the finding.
SEQUON = re.compile(r"N[^P][ST]")
NOT_RESIDUE = re.compile(r"[\s\-\*]")

ID_KEYS = ("clone_id", "id", "name")
VH_KEYS = ("vh", "vhh", "heavy", "h")
VL_KEYS = ("vl", "light", "l")


def split_csv_line(line):
    """One CSV record, split by hand.

    Handles quoted fields and doubled quotes, which is all this format needs; it does not
    handle an embedded newline, and says so by raising rather than by guessing, because a
    probe that silently mis-parses is worse than one that stops.
    """
    fields, field, in_quotes, i = [], [], False, 0
    while i < len(line):
        ch = line[i]
        if in_quotes:
            if ch == '"':
                if i + 1 < len(line) and line[i + 1] == '"':
                    field.append('"')
                    i += 1
                else:
                    in_quotes = False
            else:
                field.append(ch)
        elif ch == '"':
            in_quotes = True
        elif ch == ",":
            fields.append("".join(field))
            field = []
        else:
            field.append(ch)
        i += 1
    if in_quotes:
        raise ValueError("unterminated quote: this probe does not parse embedded newlines")
    fields.append("".join(field))
    return fields


def clean(raw):
    """What is left after the characters no residue can be. Reported beside the raw length."""
    return NOT_RESIDUE.sub("", raw or "").upper()


def measure_sequence(raw):
    seq = clean(raw)
    return {
        "raw_len": len(raw or ""),
        "len": len(seq),
        "cleaning_changed_it": len(seq) != len(raw or ""),
        "n_cys": seq.count("C"),
        "cys_parity": "odd" if seq.count("C") % 2 else "even",
        "sequons": [m.start() for m in SEQUON.finditer(seq)],
        "first20": seq[:20],
        "last20": seq[-20:],
    }


def probe_csv(path):
    with open(path, newline="") as handle:
        raw = handle.read()
    lines = [l for l in raw.replace("\r\n", "\n").replace("\r", "\n").split("\n") if l.strip()]
    if not lines:
        raise ValueError(f"{path}: no non-blank lines")
    header = split_csv_line(lines[0])
    lowered = {name.lower().strip(): index for index, name in enumerate(header)}

    def pick(keys):
        for key in keys:
            if key in lowered:
                return lowered[key], header[lowered[key]]
        return None, None

    id_index, id_name = pick(ID_KEYS)
    vh_index, vh_name = pick(VH_KEYS)
    vl_index, vl_name = pick(VL_KEYS)

    clones, seen, duplicates = [], set(), []
    for row_number, line in enumerate(lines[1:], start=2):
        fields = split_csv_line(line)

        def at(index):
            return fields[index] if index is not None and index < len(fields) else ""

        written = at(id_index).strip()
        # The positional fallback, derived here rather than read off the node: 1-based over
        # data rows, which is row_number - 1.
        clone_id = written or f"clone_{row_number - 1:04d}"
        if clone_id in seen:
            duplicates.append(clone_id)
        seen.add(clone_id)
        clones.append(
            {
                "clone_id": clone_id,
                "id_source": "written" if written else "positional-fallback",
                "row": row_number,
                "vh": measure_sequence(at(vh_index)),
                "vl": measure_sequence(at(vl_index)) if vl_index is not None else None,
                "extra_columns": sorted(
                    header[i]
                    for i in range(len(header))
                    if i not in {id_index, vh_index, vl_index} and header[i]
                ),
            }
        )
    return {
        "path": path,
        "format": "csv",
        "header": header,
        "id_column": id_name,
        "vh_column": vh_name,
        "vl_column": vl_name,
        "n_clones": len(clones),
        "duplicate_ids": sorted(set(duplicates)),
        "clones": clones,
    }


def probe_fasta(path):
    with open(path) as handle:
        raw = handle.read()
    records, name, chunks = [], None, []
    for line in raw.replace("\r\n", "\n").replace("\r", "\n").split("\n"):
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(chunks)))
            name, chunks = line[1:].strip(), []
        elif line.strip():
            chunks.append(line.strip())
    if name is not None:
        records.append((name, "".join(chunks)))

    # Pairing, derived here independently. A record whose name carries neither suffix, or a
    # base with two of the same, is reported rather than resolved -- that is node 01's
    # decision to make and its refusal to be shown making.
    pairs, unsuffixed, doubled = {}, [], []
    for name, seq in records:
        lowered = name.lower()
        if lowered.endswith("_vh") or lowered.endswith("_vhh"):
            chain, base = "vh", name.rsplit("_", 1)[0]
        elif lowered.endswith("_vl"):
            chain, base = "vl", name.rsplit("_", 1)[0]
        else:
            unsuffixed.append(name)
            continue
        slot = pairs.setdefault(base, {})
        if chain in slot:
            doubled.append(f"{base}:{chain}")
        slot[chain] = seq

    clones = [
        {
            "clone_id": base,
            "id_source": "fasta-record-name",
            "vh": measure_sequence(slot.get("vh", "")),
            "vl": measure_sequence(slot["vl"]) if "vl" in slot else None,
        }
        for base, slot in sorted(pairs.items())
    ]
    return {
        "path": path,
        "format": "fasta",
        "n_records": len(records),
        "n_clones": len(clones),
        "records_without_a_chain_suffix": unsuffixed,
        "bases_with_a_doubled_chain": sorted(set(doubled)),
        "clones": clones,
    }


def probe(path):
    if path.lower().endswith((".fa", ".fasta", ".faa", ".fas")):
        return probe_fasta(path)
    return probe_csv(path)


def main():
    if len(sys.argv) < 2:
        print(__doc__.strip(), file=sys.stderr)
        return 2
    out = []
    for path in sys.argv[1:]:
        if os.path.isdir(path):
            for name in sorted(os.listdir(path)):
                full = os.path.join(path, name)
                if os.path.isfile(full):
                    out.append(probe(full))
        else:
            out.append(probe(path))
    for record in out:
        print(f"\n== {record['path']} ({record['format']}) ==")
        print(f"  clones: {record['n_clones']}")
        if record.get("duplicate_ids"):
            print(f"  DUPLICATE IDS: {record['duplicate_ids']}")
        if record.get("records_without_a_chain_suffix"):
            print(f"  no chain suffix: {record['records_without_a_chain_suffix']}")
        if record.get("bases_with_a_doubled_chain"):
            print(f"  DOUBLED CHAIN: {record['bases_with_a_doubled_chain']}")
        for clone in record["clones"]:
            vh, vl = clone["vh"], clone["vl"]
            print(
                f"  {clone['clone_id']:<24} ({clone['id_source']}) "
                f"VH {vh['len']}aa cys={vh['n_cys']}({vh['cys_parity']}) "
                f"sequons={vh['sequons']}"
            )
            if vl:
                print(
                    f"  {'':<24}   "
                    f"VL {vl['len']}aa cys={vl['n_cys']}({vl['cys_parity']}) "
                    f"sequons={vl['sequons']}"
                )
            if vh["cleaning_changed_it"] or (vl and vl["cleaning_changed_it"]):
                print(f"  {'':<24}   NOTE: cleaning changed the sequence length")
    if os.environ.get("PROBE_JSON"):
        with open(os.environ["PROBE_JSON"], "w") as handle:
            json.dump(out, handle, indent=2)
        print(f"\nwrote {os.environ['PROBE_JSON']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
