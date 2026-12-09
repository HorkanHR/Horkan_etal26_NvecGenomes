#!/usr/bin/env python3
"""Small PAF utilities used in QC.

  paf_tools.py dotplot  <in.paf> <out.png> [--min-aln 10000]
      Whole-genome dotplot: query (x) vs target (y), sequences ordered by name
      (chr1..N first), forward hits blue, reverse hits red.

  paf_tools.py spanning <contigs_vs_ref.paf> [--min-span 100000]
      Report contigs with >= --min-span aligned bases (mapq>=20) on two or more
      reference sequences. These are either genuine rearrangements relative to
      the reference or reference scaffolding errors — RagTag will have placed
      them on one chromosome only, so inspect each one.
"""
import argparse, collections, re, sys


def natural_key(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


def read_paf(path, min_aln=0, min_mapq=0):
    for line in open(path):
        f = line.split("\t")
        if int(f[10]) < min_aln or int(f[11]) < min_mapq:
            continue
        yield dict(q=f[0], ql=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4],
                   t=f[5], tl=int(f[6]), ts=int(f[7]), te=int(f[8]), alen=int(f[10]), mapq=int(f[11]))


def dotplot(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    hits = list(read_paf(a.paf, a.min_aln))
    qlen = {h["q"]: h["ql"] for h in hits}
    tlen = {h["t"]: h["tl"] for h in hits}
    # keep only sequences with >= 1 Mb aligned so small unplaced scaffolds don't clutter the plot
    qa, ta = collections.Counter(), collections.Counter()
    for h in hits:
        qa[h["q"]] += h["alen"]; ta[h["t"]] += h["alen"]
    qs = sorted([q for q in qlen if qa[q] >= 1e6], key=natural_key)
    ts = sorted([t for t in tlen if ta[t] >= 1e6], key=natural_key)
    qoff, toff, acc = {}, {}, 0
    for q in qs:
        qoff[q] = acc; acc += qlen[q]
    qtot, acc = acc, 0
    for t in ts:
        toff[t] = acc; acc += tlen[t]
    ttot = acc

    fig, ax = plt.subplots(figsize=(10, 10))
    for h in hits:
        if h["q"] not in qoff or h["t"] not in toff:
            continue
        x0, x1 = qoff[h["q"]] + h["qs"], qoff[h["q"]] + h["qe"]
        y0, y1 = toff[h["t"]] + h["ts"], toff[h["t"]] + h["te"]
        if h["strand"] == "-":
            y0, y1 = y1, y0
        ax.plot([x0 / 1e6, x1 / 1e6], [y0 / 1e6, y1 / 1e6],
                color="#1f4e9c" if h["strand"] == "+" else "#b3202a", lw=1)
    for v in qoff.values():
        ax.axvline(v / 1e6, color="0.85", lw=0.5)
    for v in toff.values():
        ax.axhline(v / 1e6, color="0.85", lw=0.5)
    ax.set_xticks([(qoff[q] + qlen[q] / 2) / 1e6 for q in qs])
    ax.set_xticklabels(qs, rotation=90, fontsize=6)
    ax.set_yticks([(toff[t] + tlen[t] / 2) / 1e6 for t in ts])
    ax.set_yticklabels(ts, fontsize=6)
    ax.set_xlim(0, qtot / 1e6); ax.set_ylim(0, ttot / 1e6)
    ax.set_xlabel("query (Mb)"); ax.set_ylabel("reference (Mb)")
    fig.tight_layout(); fig.savefig(a.out, dpi=200)


def spanning(a):
    per = collections.defaultdict(collections.Counter)
    qlen = {}
    for h in read_paf(a.paf, min_mapq=20):
        per[h["q"]][h["t"]] += h["qe"] - h["qs"]
        qlen[h["q"]] = h["ql"]
    print("contig\tlength\tn_ref_seqs\tref_seqs_and_aligned_bp")
    for q, c in sorted(per.items(), key=lambda kv: -qlen[kv[0]]):
        big = [(t, n) for t, n in c.most_common() if n >= a.min_span]
        if len(big) >= 2:
            print(f"{q}\t{qlen[q]}\t{len(big)}\t" + ";".join(f"{t}:{n}" for t, n in big))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("dotplot"); d.add_argument("paf"); d.add_argument("out"); d.add_argument("--min-aln", type=int, default=10000)
    s = sub.add_parser("spanning"); s.add_argument("paf"); s.add_argument("--min-span", type=int, default=100000)
    a = ap.parse_args()
    {"dotplot": dotplot, "spanning": spanning}[a.cmd](a)
