#!/usr/bin/env python3
"""Collect QC outputs into one tidy TSV (metric <tab> value, or a wide table).

  qc_summary.py selection --sample S --workdir W --out tsv   # stage 02
  qc_summary.py final     --sample S --prefix P --workdir W --telo-motif M --out tsv   # stage 07
  qc_summary.py genes     --sample S --prefix P --workdir W --out tsv   # stage 13

Missing inputs are reported as NA rather than failing, so a partial run still
gives a table.
"""
import argparse, glob, gzip, os, re


def first(pattern):
    hits = sorted(glob.glob(pattern))
    return hits[0] if hits else None


def gfastats(path):
    """gfastats --tabular: 'key<tab>value' lines -> dict."""
    d = {}
    if path and os.path.exists(path):
        for line in open(path):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                d[p[0].strip().lstrip("# ").strip()] = p[1].strip()
    return d


def pick(d, *needles):
    """First value whose key contains all needles (case-insensitive)."""
    for k, v in d.items():
        if all(n.lower() in k.lower() for n in needles):
            return v
    return "NA"


def busco_line(path):
    if path and os.path.exists(path):
        for line in open(path):
            m = re.search(r"C:[\d.]+%\[S:[\d.]+%,D:[\d.]+%\],F:[\d.]+%,M:[\d.]+%,n:\d+", line)
            if m:
                return m.group(0)
    return "NA"


def compleasm(path):
    d = {}
    if path and os.path.exists(path):
        for line in open(path):
            m = re.match(r"([SDFIMN]):([\d.]+)%?", line.strip())
            if m:
                d[m.group(1)] = m.group(2)
    if not d:
        return "NA"
    return f"S:{d.get('S','?')}% D:{d.get('D','?')}% F:{d.get('F','?')}% M:{d.get('M','?')}%"


def merqury(folder, name):
    """Return (QV string, completeness string) from merqury outputs."""
    qv = comp = "NA"
    qf = os.path.join(folder, f"{name}.qv")
    cf = os.path.join(folder, f"{name}.completeness.stats")
    if os.path.exists(qf):
        rows = [l.split("\t") for l in open(qf) if l.strip()]
        qv = "; ".join(f"{r[0]}={float(r[3]):.1f}" for r in rows)
    if os.path.exists(cf):
        rows = [l.split("\t") for l in open(cf) if l.strip()]
        comp = "; ".join(f"{r[0]}={float(r[4]):.2f}%" for r in rows)
    return qv, comp


def telomeres(tsv, min_repeats=20):
    """Count chromosome-assigned sequences with telomeric repeats at 0/1/2 ends."""
    if not tsv or not os.path.exists(tsv):
        return "NA"
    wins = {}
    with open(tsv) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t")
            wins.setdefault(f[0], []).append(int(f[2]) + int(f[3]))
    chroms = {k: v for k, v in wins.items() if re.search(r"_chr\d+$", k)}
    both = sum(1 for v in chroms.values() if v[0] >= min_repeats and v[-1] >= min_repeats)
    one = sum(1 for v in chroms.values() if (v[0] >= min_repeats) != (v[-1] >= min_repeats))
    return f"{both} chr with both ends, {one} with one end (of {len(chroms)})"


def count_lines(path, skip_header=False):
    if not path or not os.path.exists(path):
        return "NA"
    opener = gzip.open if path.endswith(".gz") else open
    n = sum(1 for _ in opener(path, "rt"))
    return str(n - 1 if skip_header else n)


def inspector(folder):
    f = os.path.join(folder, "summary_statistics")
    if not os.path.exists(f):
        return "NA", "NA"
    se = qv = "NA"
    for line in open(f):
        if line.lower().startswith("structural error"):
            se = line.split("\t")[-1].strip()
        if line.startswith("QV"):
            qv = line.split("\t")[-1].strip()
    return se, qv


def write(rows, out):
    with open(out, "w") as fh:
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


def selection(a):
    W = a.workdir
    rows = [["paramset", "pri_size", "pri_contigs", "pri_contig_N50", "hap1_N50", "hap2_N50",
             "compleasm_metazoa_pri", "merqury_QV_pri", "merqury_completeness_pri",
             "merqury_QV_hap1/hap2", "merqury_completeness_hap1/hap2"]]
    for d in sorted(glob.glob(f"{W}/01_hifiasm/*/")):
        ps = os.path.basename(d.rstrip("/"))
        pri = gfastats(f"{d}/{a.sample}.{ps}.p_ctg.gfastats.tsv")
        h1 = gfastats(f"{d}/{a.sample}.{ps}.hap1.gfastats.tsv")
        h2 = gfastats(f"{d}/{a.sample}.{ps}.hap2.gfastats.tsv")
        sel = f"{W}/02_selection/{ps}"
        qv_p, c_p = merqury(f"{sel}/merqury_pri", "pri")
        qv_h, c_h = merqury(f"{sel}/merqury_hap", "hap")
        rows.append([ps, pick(pri, "total", "length"), pick(pri, "contigs"), pick(pri, "contig n50"),
                     pick(h1, "contig n50"), pick(h2, "contig n50"),
                     compleasm(f"{sel}/compleasm/summary.txt"), qv_p, c_p, qv_h, c_h])
    write(rows, a.out)


def final(a):
    W, P = a.workdir, a.prefix
    q = f"{W}/07_qc"
    sc = gfastats(f"{q}/{P}.scaffolds.gfastats.tsv")
    ct = gfastats(f"{q}/{P}.contigs.gfastats.tsv")
    qv, comp = merqury(f"{q}/merqury", "final")
    hqv, hcomp = merqury(f"{q}/merqury/haps", "haps")
    se, iqv = inspector(f"{q}/inspector")
    rows = [["metric", a.sample],
            ["total_length", pick(sc, "total scaffold length")],
            ["n_scaffolds", pick(sc, "scaffolds")],
            ["scaffold_N50", pick(sc, "scaffold n50")],
            ["n_contigs", pick(ct, "contigs")],
            ["contig_N50", pick(ct, "contig n50")],
            ["n_gaps", pick(sc, "gaps")],
            ["GC_percent", pick(sc, "gc")],
            ["bases_in_chr", sum_chr(f"{W}/06_final/{P}.genome.fa.fai")],
            ["merqury_QV", qv], ["merqury_completeness", comp],
            ["merqury_QV_hap1_hap2", hqv], ["merqury_completeness_hap1_hap2", hcomp],
            ["inspector_structural_errors", se], ["inspector_QV", iqv],
            ["anomalous_10kb_coverage_windows", count_lines(f"{q}/mapping/anomalous_coverage_windows.bed")],
            ["telomeres_" + a.telo_motif, telomeres(first(f"{q}/telomeres/*telomeric_repeat_windows.tsv"))],
            ["contigs_spanning_2+_ref_chr", count_lines(f"{q}/synteny/contigs_spanning_ref_chromosomes.tsv", True)],
            ["compleasm_metazoa", compleasm(f"{q}/busco/compleasm_metazoa/summary.txt")]]
    for f in sorted(glob.glob(f"{q}/busco/*/short_summary.specific.*.txt")):
        rows.append([f"BUSCO_{f.split('.')[-3]}", busco_line(f)])
    for bed in sorted(glob.glob(f"{W}/06_final/patched_from_*.bed")):
        bp = sum(int(l.split()[2]) - int(l.split()[1]) for l in open(bed) if l.strip())
        rows.append([os.path.basename(bed)[:-4] + "_bp", bp])
    write(rows, a.out)


def sum_chr(fai):
    if not os.path.exists(fai):
        return "NA"
    tot = chr_ = 0
    for line in open(fai):
        n, L = line.split("\t")[:2]
        tot += int(L)
        chr_ += int(L) if re.search(r"_chr\d+", n) else 0
    return f"{chr_} ({100 * chr_ / tot:.2f}%)"


def genes(a):
    W, P = a.workdir, a.prefix
    g = f"{W}/12_genes/{P}.genes.gff3"
    n_gene = n_mrna = 0
    src = {}
    if os.path.exists(g):
        for line in open(g):
            f = line.split("\t")
            if len(f) < 9:
                continue
            if f[2] == "gene":
                n_gene += 1
                m = re.search(r"model_source=([^;\n]+)", f[8])
                if m:
                    src[m.group(1)] = src.get(m.group(1), 0) + 1
            elif f[2] == "mRNA":
                n_mrna += 1
    rows = [["metric", a.sample], ["genes", n_gene], ["transcripts", n_mrna]]
    rows += [[f"genes_from_{k}", v] for k, v in sorted(src.items())]
    for f in sorted(glob.glob(f"{W}/13_gene_qc/busco/*/short_summary.specific.*.txt")):
        rows.append([f"BUSCO_protein_{f.split('.')[-3]}", busco_line(f)])
    om = first(f"{W}/13_gene_qc/omark/*.sum")
    if om:
        rows.append(["OMArk", " | ".join(l.strip() for l in open(om) if l.startswith(("S:", "A:", "#C", "C:", "I:", "P:", "F:"))) or "see file"])
    write(rows, a.out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["selection", "final", "genes"])
    ap.add_argument("--sample", required=True)
    ap.add_argument("--prefix", default="")
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--telo-motif", default="TTAGGG")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    {"selection": selection, "final": final, "genes": genes}[a.mode](a)
