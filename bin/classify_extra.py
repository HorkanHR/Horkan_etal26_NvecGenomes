#!/usr/bin/env python3
"""
Classify every window of a primary assembly as real single-copy sequence or as a
second (allelic) copy of a locus, to explain assembly size above the haploid estimate.

Per window (default 10 kb) the fraction covered by:
  ref     alignments of the assembly to the reference           (PAF, assembly = query)
  self    off-diagonal self-alignments (minimap2 -D), >= --self-min-len and >= --self-min-id;
          each pair is attributed to ONE copy only: the shorter sequence, or the query side
          when both copies are on the same sequence, so the "original" copy is not counted
  hap1 / hap2   this individual's haplotype assemblies          (PAF, assembly = target)
  other   the other sex's assemblies                            (PAF, assembly = target)
plus read depth relative to the genome median (mosdepth regions, optional).

Classes (a window "has" a feature when >= --min-frac of it is covered):
  allelic_duplicate   second copy of a locus present elsewhere in this assembly, and not
                      present in both haplotypes. Candidate to move to the alternate set
  hemizygous          single copy, found in exactly one haplotype (insertion/indel/SV allele)
  both_haplotypes     single copy, found in both haplotypes (ordinary homozygous sequence)
  repeat_multicopy    self-duplicated AND in both haplotypes (genuine repeat family)
  unresolved          in neither haplotype assembly
Flags: not_in_ref, absent_in_other_sex (sex-specific candidates when hemizygous).
"""
import argparse, bisect, collections, gzip, os, sys


def merge(iv):
    iv.sort(); out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def load_paf(path, side, min_len=1000, min_id=0.0, lens=None, self_mode=False):
    """Return {seq: merged [start,end) intervals} on the assembly side of a PAF."""
    iv = collections.defaultdict(list)
    if not path or not os.path.exists(path):
        return None
    for line in open(path):
        f = line.split("\t")
        if len(f) < 12:
            continue
        alen, match = int(f[10]), int(f[9])
        if alen < min_len or match / alen < min_id:
            continue
        q, qs, qe, t, ts, te = f[0], int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8])
        if self_mode:
            # attribute the duplicate to one copy only
            if q == t:
                iv[q].append((qs, qe))
            elif lens[q] < lens[t] or (lens[q] == lens[t] and q > t):
                iv[q].append((qs, qe))
            else:
                iv[t].append((ts, te))
        elif side == "q":
            iv[q].append((qs, qe))
        else:
            iv[t].append((ts, te))
    return {k: merge(v) for k, v in iv.items()}


def covered(ivs, seq, s, e):
    if ivs is None:
        return float("nan")
    lst = ivs.get(seq)
    if not lst:
        return 0.0
    i = bisect.bisect_right(lst, [s, float("inf")]) - 1
    i = max(i, 0); c = 0
    while i < len(lst) and lst[i][0] < e:
        a, b = max(s, lst[i][0]), min(e, lst[i][1])
        if b > a:
            c += b - a
        i += 1
    return c / (e - s)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--ref-paf", required=True)
    ap.add_argument("--self-paf", required=True)
    ap.add_argument("--hap1-paf", required=True)
    ap.add_argument("--hap2-paf", required=True)
    ap.add_argument("--other-paf")
    ap.add_argument("--depth", help="mosdepth *.regions.bed.gz (same window size)")
    ap.add_argument("--chrom-prefix", required=True, help="e.g. NvM_chr")
    ap.add_argument("--window", type=int, default=10000)
    ap.add_argument("--min-frac", type=float, default=0.5)
    ap.add_argument("--self-min-len", type=int, default=15000)
    ap.add_argument("--self-min-id", type=float, default=0.90)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.fai)}
    ref = load_paf(a.ref_paf, "q")
    selfd = load_paf(a.self_paf, None, a.self_min_len, a.self_min_id, lens, self_mode=True)
    h1, h2 = load_paf(a.hap1_paf, "t", 5000), load_paf(a.hap2_paf, "t", 5000)
    other = load_paf(a.other_paf, "t", 5000)
    depth = {}
    if a.depth and os.path.exists(a.depth):
        for l in gzip.open(a.depth, "rt"):
            c, s, e, d = l.split()[:4]; depth[(c, int(s))] = float(d)
    med = sorted(depth.values())[len(depth) // 2] if depth else None

    W = a.window; mf = a.min_frac
    rows, bp = [], collections.defaultdict(lambda: collections.Counter())
    beds = collections.defaultdict(list)
    for seq, L in lens.items():
        loc = "chromosomes" if seq.startswith(a.chrom_prefix) else "unplaced"
        for s in range(0, L, W):
            e = min(L, s + W); n = e - s
            fr, fs, f1, f2 = (covered(x, seq, s, e) for x in (ref, selfd, h1, h2))
            fo = covered(other, seq, s, e)
            has1, has2, dup = f1 >= mf, f2 >= mf, fs >= mf
            if dup and not (has1 and has2):
                cls = "allelic_duplicate"
            elif dup:
                cls = "repeat_multicopy"
            elif has1 and has2:
                cls = "both_haplotypes"
            elif has1 or has2:
                cls = "hemizygous"
            else:
                cls = "unresolved"
            not_ref = fr < mf
            absent_other = (other is not None) and fo < mf
            rd = depth.get((seq, s))
            rel = round(rd / med, 2) if (rd is not None and med) else ""
            rows.append((seq, s, e, loc, cls, round(fr, 2), round(fs, 2), round(f1, 2), round(f2, 2),
                         "" if other is None else round(fo, 2), rel))
            bp[loc][cls] += n; bp["all"][cls] += n
            if not_ref:
                bp[loc + "_not_in_ref"][cls] += n; bp["all_not_in_ref"][cls] += n
            beds[cls].append((seq, s, e))
            if cls == "hemizygous" and absent_other:
                beds["hemizygous_absent_in_other_sex"].append((seq, s, e))
                bp["all"]["hemizygous_absent_in_other_sex"] += n

    os.makedirs(a.outdir, exist_ok=True)
    with gzip.open(os.path.join(a.outdir, "windows.tsv.gz"), "wt") as fh:
        fh.write("seq\tstart\tend\tlocation\tclass\tfrac_ref\tfrac_selfdup\tfrac_hap1\tfrac_hap2\tfrac_other_sex\trel_depth\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    for cls, ivs in beds.items():
        merged = collections.defaultdict(list)
        for c, s, e in ivs:
            merged[c].append([s, e])
        with open(os.path.join(a.outdir, f"{cls}.bed"), "w") as fh:
            for c in merged:
                for s, e in merge(merged[c]):
                    fh.write(f"{c}\t{s}\t{e}\n")
    classes = ["both_haplotypes", "hemizygous", "allelic_duplicate", "repeat_multicopy", "unresolved"]
    # median relative depth per class (expect ~1.0 both_haplotypes, ~0.5 hemizygous/allelic)
    dep = collections.defaultdict(list)
    for r in rows:
        if r[10] != "":
            dep[r[4]].append(r[10])
    with open(os.path.join(a.outdir, "summary.tsv"), "w") as fh:
        fh.write("class\t" + "\t".join(f"{k}_Mb" for k in ("all", "chromosomes", "unplaced", "all_not_in_ref",
                                                             "unplaced_not_in_ref")) + "\tmedian_rel_depth\n")
        for c in classes:
            md = sorted(dep[c])[len(dep[c]) // 2] if dep[c] else ""
            fh.write(c + "\t" + "\t".join(f"{bp[k][c] / 1e6:.2f}" for k in ("all", "chromosomes", "unplaced",
                     "all_not_in_ref", "unplaced_not_in_ref")) + f"\t{md}\n")
        fh.write(f"hemizygous_absent_in_other_sex\t{bp['all']['hemizygous_absent_in_other_sex'] / 1e6:.2f}\t\t\t\t\t\n")
        fh.write(f"TOTAL\t{sum(bp['all'][c] for c in classes) / 1e6:.2f}\t\t\t\t\t\n")
    print(open(os.path.join(a.outdir, "summary.tsv")).read(), end="")


if __name__ == "__main__":
    main()
