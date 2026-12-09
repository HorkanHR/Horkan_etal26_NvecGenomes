#!/usr/bin/env python3
"""Compare contig adjacencies between two RagTag scaffold AGPs built from the
same contigs against two different references.

A join "A(+) -> B(-)" is the same join as "B(+) -> A(-)", so joins are
canonicalised before comparison. Output columns:
  status (CONCORDANT / DISCORDANT_ref1_only / DISCORDANT_ref2_only), contig_a,
  orient_a, contig_b, orient_b, scaffold_in_ref1_agp_or_NA
Joins supported by both references are much safer; ref-only joins deserve a
look at the dotplots and at read coverage across the gap.
"""
import sys


def joins(agp):
    by_obj = {}
    for line in open(agp):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[4] in ("N", "U"):
            continue
        by_obj.setdefault(f[0], []).append((f[5], f[8]))
    out = {}
    for obj, comps in by_obj.items():
        for (a, oa), (b, ob) in zip(comps, comps[1:]):
            flip = {"+": "-", "-": "+"}
            fwd, rev = (a, oa, b, ob), (b, flip[ob], a, flip[oa])
            out[min(fwd, rev)] = obj
    return out


j1, j2 = joins(sys.argv[1]), joins(sys.argv[2])
print("status\tcontig_a\torient_a\tcontig_b\torient_b\tscaffold")
for k in sorted(set(j1) | set(j2)):
    st = "CONCORDANT" if k in j1 and k in j2 else ("DISCORDANT_ref1_only" if k in j1 else "DISCORDANT_ref2_only")
    print(st, *k, j1.get(k, "NA"), sep="\t")
