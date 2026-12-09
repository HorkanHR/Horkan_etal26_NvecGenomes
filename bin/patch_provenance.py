#!/usr/bin/env python3
"""
Exact provenance of sequence inserted by `ragtag patch`, read from RagTag's own AGPs.

Round 1 (optional): <self_dir>   = patch with this individual's alternate contigs
Round 2 (optional): <other_dir>  = patch with the other sex's contigs
The final assembly is the output of the last round. Inserts from round 1 are
projected into final coordinates through round 2's ctg.agp + patch.agp.

Writes BED6-like files (0-based, half-open) in final coordinates:
  chrom  start  end  source_contig:source_start-source_end  length  strand
"""
import argparse, collections, os, sys


def read_agp(path):
    rows = []
    for l in open(path):
        if l.startswith("#") or not l.strip():
            continue
        f = l.rstrip("\n").split("\t")
        if f[4] == "W":
            rows.append(dict(obj=f[0], os=int(f[1]), oe=int(f[2]), comp=f[5], cs=int(f[6]), ce=int(f[7]), ori=f[8]))
    return rows


def rename_map(d):
    p = os.path.join(d, "ragtag.patch.rename.agp")
    return {r["obj"]: r["comp"] for r in read_agp(p)} if os.path.exists(p) else {}


def to_component(rows, obj, s, e):
    """Object interval (1-based, inclusive) -> list of (component, cs, ce)."""
    out = []
    for r in rows:
        if r["obj"] != obj or r["oe"] < s or r["os"] > e:
            continue
        a, b = max(s, r["os"]), min(e, r["oe"])
        if r["ori"] == "-":
            out.append((r["comp"], r["ce"] - (b - r["os"]), r["ce"] - (a - r["os"])))
        else:
            out.append((r["comp"], r["cs"] + (a - r["os"]), r["cs"] + (b - r["os"])))
    return out


def to_object(rows, comp, s, e):
    """Component interval -> list of (object, os, oe)."""
    out = []
    for r in rows:
        if r["comp"] != comp or r["ce"] < s or r["cs"] > e:
            continue
        a, b = max(s, r["cs"]), min(e, r["ce"])
        if r["ori"] == "-":
            out.append((r["obj"], r["os"] + (r["ce"] - b), r["os"] + (r["ce"] - a)))
        else:
            out.append((r["obj"], r["os"] + (a - r["cs"]), r["os"] + (b - r["cs"])))
    return out


def inserts(d, label):
    """Query (qseq*) components placed by this patch round, in this round's output coordinates."""
    names = rename_map(d)
    return [(r["obj"], r["os"], r["oe"], f"{label}:{names.get(r['comp'], r['comp'])}:{r['cs']}-{r['ce']}", r["ori"])
            for r in read_agp(os.path.join(d, "ragtag.patch.agp")) if r["comp"].startswith("qseq")]


def write(path, recs):
    with open(path, "w") as fh:
        for chrom, s, e, src, ori in sorted(recs):
            fh.write(f"{chrom}\t{s - 1}\t{e}\t{src}\t{e - s + 1}\t{ori}\n")
    print(f"{os.path.basename(path)}: {len(recs)} inserts, {sum(e - s + 1 for _, s, e, _, _ in recs)} bp", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-dir"); ap.add_argument("--other-dir"); ap.add_argument("--other-label", default="other")
    ap.add_argument("--self-label", default="self"); ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    self_recs, other_recs = [], []
    if a.self_dir:
        r1 = inserts(a.self_dir, a.self_label)
        if a.other_dir:          # project round-1 coordinates through round 2
            ctg = read_agp(os.path.join(a.other_dir, "ragtag.patch.ctg.agp"))
            patch = read_agp(os.path.join(a.other_dir, "ragtag.patch.agp"))
            for obj, s, e, src, ori in r1:
                for comp, cs, ce in to_component(ctg, obj, s, e):
                    for fobj, fs, fe in to_object(patch, comp, cs, ce):
                        self_recs.append((fobj, fs, fe, src, ori))
        else:
            self_recs = r1
    if a.other_dir:
        other_recs = inserts(a.other_dir, a.other_label)
    write(os.path.join(a.outdir, f"patched_from_{a.self_label}.bed"), self_recs)
    if a.other_dir:
        write(os.path.join(a.outdir, f"patched_from_{a.other_label}.bed"), other_recs)


if __name__ == "__main__":
    main()
