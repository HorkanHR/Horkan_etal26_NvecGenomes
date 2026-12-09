#!/usr/bin/env python3
"""
Split contigs at user-approved join intervals (from stage 04b) before scaffolding.

breaks TSV columns: contig  start  end  [anything else is carried as notes]
  (0-based, half-open interval between the two reference-chromosome blocks,
   as written to 04b_check_joins/joins.tsv)

Rule: interval < --min-keep bp  -> one cut at the interval midpoint (2 pieces)
      interval >= --min-keep    -> cuts at both ends; the interval itself becomes
                                   its own contig, so no sequence is discarded
Pieces are named <contig>_1, _2, ... in contig order. A BED maps every piece
back to its parent contig coordinates.
"""
import argparse, collections, sys


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def write_fasta(fh, name, seq, width=80):
    fh.write(f">{name}\n")
    for i in range(0, len(seq), width):
        fh.write(seq[i:i + width] + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--breaks", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--min-keep", type=int, default=10_000)
    a = ap.parse_args()

    cuts = collections.defaultdict(set)
    lines = [l.rstrip("\n").split("\t") for l in open(a.breaks) if l.strip()]
    header = [h.lstrip("#") for h in lines[0]] if lines and not lines[0][1].isdigit() else []
    rows = [r for r in lines if not r[0].startswith("#") and r[1].isdigit()]
    len_col = header.index("contig_len") if "contig_len" in header else None
    expected = {r[0]: int(r[len_col]) for r in rows} if len_col is not None else {}
    for r in rows:
        c, s, e = r[0], int(r[1]), int(r[2])
        if e - s < a.min_keep:
            cuts[c].add((s + e) // 2)
        else:
            cuts[c].update((s, e))

    seen = set()
    with open(a.out, "w") as fa, open(a.bed, "w") as bed:
        for name, seq in read_fasta(a.fasta):
            if name not in cuts:
                write_fasta(fa, name, seq)
                continue
            seen.add(name)
            if name in expected and expected[name] != len(seq):
                sys.exit(f"{name} is {len(seq)} bp but the break list expects {expected[name]} bp: this is not the "
                         "assembly the breaks were decided on (different reads or hifiasm version). Re-run stage 04b "
                         "and review the joins instead of using this list.")
            pos = [0] + sorted(p for p in cuts[name] if 0 < p < len(seq)) + [len(seq)]
            for i, (s, e) in enumerate(zip(pos, pos[1:]), 1):
                write_fasta(fa, f"{name}_{i}", seq[s:e])
                bed.write(f"{name}\t{s}\t{e}\t{name}_{i}\n")
            print(f"{name}: {len(pos) - 2} cut(s) -> {len(pos) - 1} pieces "
                  f"({', '.join(f'{(e - s) / 1e6:.2f} Mb' for s, e in zip(pos, pos[1:]))})", file=sys.stderr)
    missing = set(cuts) - seen
    if missing:
        sys.exit(f"contigs in breaks file not found in FASTA: {', '.join(sorted(missing))}")


if __name__ == "__main__":
    main()
