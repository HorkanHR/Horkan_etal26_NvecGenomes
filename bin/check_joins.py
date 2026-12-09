#!/usr/bin/env python3
"""
Find contigs whose alignments to the reference switch between chromosomes
(candidate misjoins or real rearrangements), and score read evidence at each switch.

  find      PAF (contigs vs reference) -> joins TSV
  evidence  joins TSV + read BAMs (+ joins found in other assemblies) -> report TSV

Read evidence per join, per BAM (MAPQ >= 20 unless stated):
  flank_depth     median depth 50-100 kb either side of the switch interval
  min_depth_q0    lowest depth inside the switch interval, any MAPQ (repeats included)
  min_depth_q20   lowest depth inside the switch interval, unique alignments only
  spanning        primary reads that cover the whole interval plus PAD bp on each side
  clipped         reads with >=1 kb soft/hard clip ending inside the interval
A real junction carried by most reads shows spanning reads at roughly flank depth;
a misjoin shows a depth dip and clipped reads, and no spanning reads.
"""
import argparse, collections, re, statistics, subprocess, sys

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


# ---------------------------------------------------------------- find --------
def read_paf(path, min_mapq, min_block):
    blocks, qlen = collections.defaultdict(list), {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12 or "tp:A:S" in line:          # skip secondary alignments
            continue
        qs, qe, mq = int(f[2]), int(f[3]), int(f[11])
        if mq < min_mapq or qe - qs < min_block:
            continue
        qlen[f[0]] = int(f[1])
        blocks[f[0]].append((qs, qe, f[5], int(f[7]), int(f[8])))
    return blocks, qlen


def merge_runs(blocks):
    """Collapse query-ordered blocks into runs of the same target chromosome."""
    runs = []
    for qs, qe, t, ts, te in sorted(blocks):
        if runs and runs[-1][0] == t:
            r = runs[-1]
            r[2] = max(r[2], qe); r[3] = min(r[3], ts); r[4] = max(r[4], te)
        else:
            runs.append([t, qs, qe, ts, te])
    return runs


def find_joins(blocks, qlen, min_chr, min_run):
    joins = []
    for q, bl in blocks.items():
        tot = collections.Counter()
        for qs, qe, t, *_ in bl:
            tot[t] += qe - qs
        major = {t for t, v in tot.items() if v >= min_chr}
        if len(major) < 2:
            continue
        runs = merge_runs([b for b in bl if b[2] in major])
        runs = merge_runs([(r[1], r[2], r[0], r[3], r[4]) for r in runs if r[2] - r[1] >= min_run])
        for a, b in zip(runs, runs[1:]):
            s, e = sorted((a[2], b[1]))
            joins.append(dict(contig=q, contig_len=qlen[q], chrA=a[0], chrB=b[0],
                              start=s, end=e, interval=e - s,
                              A_contig=f"{a[1]}-{a[2]}", A_ref=f"{a[3]}-{a[4]}",
                              B_contig=f"{b[1]}-{b[2]}", B_ref=f"{b[3]}-{b[4]}"))
    return joins


FIND_COLS = ["contig", "contig_len", "chrA", "chrB", "start", "end", "interval",
             "A_contig", "A_ref", "B_contig", "B_ref"]


def cmd_find(a):
    blocks, qlen = read_paf(a.paf, a.min_mapq, a.min_block)
    joins = find_joins(blocks, qlen, a.min_chr, a.min_run)
    out = open(a.out, "w") if a.out else sys.stdout
    out.write("\t".join(FIND_COLS) + "\n")
    for j in sorted(joins, key=lambda j: (j["contig"], j["start"])):
        out.write("\t".join(str(j[c]) for c in FIND_COLS) + "\n")


# ------------------------------------------------------------ evidence --------
def read_joins(path):
    lines = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    return [dict(zip(lines[0], r)) for r in lines[1:]]


def depth(bam, contig, lo, hi, mapq):
    p = subprocess.run(["samtools", "depth", "-a", "-Q", str(mapq), "-r", f"{contig}:{lo}-{hi}", bam],
                       capture_output=True, text=True, check=True)
    return {int(x[1]): int(x[2]) for x in (l.split("\t") for l in p.stdout.splitlines())}


def parse_sam(line):
    f = line.split("\t")
    flag, pos, mapq = int(f[1]), int(f[3]), int(f[4])
    ops = CIGAR.findall(f[5])
    rlen = sum(int(n) for n, o in ops if o in "MDN=X")
    lclip = int(ops[0][0]) if ops and ops[0][1] in "SH" else 0
    rclip = int(ops[-1][0]) if ops and ops[-1][1] in "SH" else 0
    return flag, pos, pos + rlen - 1, mapq, lclip, rclip


def read_evidence(bam, contig, s, e, pad, min_mapq):
    lo, hi = max(1, s - pad), e + pad
    p = subprocess.run(["samtools", "view", "-F", "0x104", bam, f"{contig}:{lo}-{hi}"],
                       capture_output=True, text=True, check=True)
    span = clip = 0
    for line in p.stdout.splitlines():
        flag, start, end, mq, lc, rc = parse_sam(line)
        if mq < min_mapq:
            continue
        if not flag & 0x800 and start <= lo and end >= hi:
            span += 1
        if (lc >= 1000 and lo <= start <= hi) or (rc >= 1000 and lo <= end <= hi):
            clip += 1
    return span, clip


def verdict(span, flank, min_q0, clip):
    if flank <= 0:
        return "NO_COVERAGE"
    if span >= max(3, 0.3 * flank):
        return "SUPPORTED: reads span the join"
    if min_q0 < 0.2 * flank or clip >= 0.3 * flank:
        return "LIKELY_MISJOIN: coverage breaks / reads clipped at join"
    if min_q0 >= 0.5 * flank:
        return "UNRESOLVED: continuous coverage but no unique spanning reads (repeat at join)"
    return "AMBIGUOUS"


def cmd_evidence(a):
    joins = read_joins(a.joins)
    other = {}                       # assembly label -> {frozenset(chrA,chrB): [contigs]}
    for spec in a.other_joins or []:
        label, path = spec.split("=", 1)
        d = collections.defaultdict(list)
        for j in read_joins(path):
            d[frozenset((j["chrA"], j["chrB"]))].append(j["contig"])
        other[label] = d

    cols = list(FIND_COLS)
    for lab in a.labels:
        cols += [f"{lab}_flank_depth", f"{lab}_min_depth_q0", f"{lab}_min_depth_q20",
                 f"{lab}_spanning", f"{lab}_clipped", f"{lab}_verdict"]
    cols += [f"same_join_in_{lab}" for lab in other]
    out = open(a.out, "w")
    out.write("\t".join(cols) + "\n")
    prof = open(a.profile, "w")
    prof.write("contig\tjoin_start\tbin_start\t" + "\t".join(f"{l}_q0\t{l}_q20" for l in a.labels) + "\n")

    for j in joins:
        c, s, e, L = j["contig"], int(j["start"]), int(j["end"]), int(j["contig_len"])
        if e - s < 1000:                                   # give a point switch some width
            s, e = max(1, (s + e) // 2 - 500), (s + e) // 2 + 500
        lo, hi = max(1, s - a.flank), min(L, e + a.flank)
        row = [j[k] for k in FIND_COLS]
        bins = collections.defaultdict(dict)
        for lab, bam in zip(a.labels, a.bams):
            d0, d20 = depth(bam, c, lo, hi, 0), depth(bam, c, lo, hi, 20)
            fl = [d20.get(p, 0) for p in list(range(lo, max(lo, s - a.flank // 2))) +
                  list(range(min(hi, e + a.flank // 2), hi))]
            flank = statistics.median(fl) if fl else 0
            inner = range(s, e + 1)
            min0 = min(d0.get(p, 0) for p in inner)
            min20 = min(d20.get(p, 0) for p in inner)
            span, clip = read_evidence(bam, c, s, e, a.pad, 20)
            row += [flank, min0, min20, span, clip, verdict(span, flank, min0, clip)]
            for b in range(lo - lo % 1000, hi, 1000):
                ps = range(max(b, lo), min(b + 1000, hi))
                if ps:
                    bins[b][lab] = (sum(d0.get(p, 0) for p in ps) / len(ps),
                                    sum(d20.get(p, 0) for p in ps) / len(ps))
        pair = frozenset((j["chrA"], j["chrB"]))
        row += [",".join(other[lab].get(pair, [])) or "-" for lab in other]
        out.write("\t".join(str(x) for x in row) + "\n")
        for b in sorted(bins):
            prof.write(f"{c}\t{j['start']}\t{b}\t" +
                       "\t".join(f"{bins[b][l][0]:.1f}\t{bins[b][l][1]:.1f}" for l in a.labels) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    f = sp.add_parser("find")
    f.add_argument("--paf", required=True)
    f.add_argument("--min-mapq", type=int, default=20)
    f.add_argument("--min-block", type=int, default=10_000, help="ignore alignments shorter than this")
    f.add_argument("--min-chr", type=int, default=1_000_000, help="bp a chromosome needs on the contig to count")
    f.add_argument("--min-run", type=int, default=100_000, help="drop short interleaved runs (repeats)")
    f.add_argument("--out")
    f.set_defaults(fn=cmd_find)
    e = sp.add_parser("evidence")
    e.add_argument("--joins", required=True)
    e.add_argument("--bams", nargs="+", required=True)
    e.add_argument("--labels", nargs="+", required=True)
    e.add_argument("--other-joins", nargs="*", help="label=joins.tsv from other assemblies")
    e.add_argument("--flank", type=int, default=100_000)
    e.add_argument("--pad", type=int, default=2_000)
    e.add_argument("--out", required=True)
    e.add_argument("--profile", required=True)
    e.set_defaults(fn=cmd_evidence)
    a = ap.parse_args()
    if a.cmd == "evidence" and len(a.bams) != len(a.labels):
        sys.exit("--bams and --labels must be the same length")
    a.fn(a)


if __name__ == "__main__":
    main()
