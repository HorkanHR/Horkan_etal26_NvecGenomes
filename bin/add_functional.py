#!/usr/bin/env python3
"""Merge functional annotation into a gene-set GFF3 (replaces AGAT in stage 15).

AGAT's agat_sp_manage_functional_annotation.pl hung for >11 h on the InterProScan
table: with -pa, column 15 lists Reactome pathways for every species (up to ~87 kb
per line, 2.7 GB in total). This script streams the table once, ignores the pathway
column, and needs only the Python standard library.

Inputs (all keyed on the mRNA/protein ID):
  --gff       final gene set (gene / mRNA / exon / CDS)
  --diamond   DIAMOND blastp vs Swiss-Prot, outfmt 6, best hit first
  --sprot     Swiss-Prot FASTA (for descriptions and GN= gene names)
  --ips       InterProScan TSV
  --eggnog    eggNOG-mapper .emapper.annotations (optional)
Outputs:
  --out-gff   GFF3 with Name / product / Dbxref / Ontology_term on mRNA and gene
  --out-tsv   one row per gene (best-annotated isoform), for tables and candidate lists

Naming priority: product = Swiss-Prot description > eggNOG Description >
most frequent InterPro entry name > "hypothetical protein";
Name = eggNOG Preferred_name > Swiss-Prot GN.
"""
import argparse, collections, gzip, re, sys
from urllib.parse import quote


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def esc(v):  # GFF3 column 9 reserved characters
    return quote(str(v), safe=" :|()/[]'+-._#@*<>!?~^{}\"")


def log(msg):
    print(f"[add_functional] {msg}", file=sys.stderr, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("gff", "diamond", "sprot", "ips", "out-gff", "out-tsv"):
        ap.add_argument("--" + a, required=True)
    ap.add_argument("--eggnog")
    a = ap.parse_args()

    # Swiss-Prot best hit per protein (first line = best; DIAMOND sorts by score)
    sp_hit = {}
    with opn(a.diamond) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 12 and f[0] not in sp_hit:
                sp_hit[f[0]] = (f[1], f[2], f[10])          # subject, %id, evalue
    need = {s for s, _, _ in sp_hit.values()}
    sp_desc = {}
    hdr = re.compile(r"^>(\S+)\s+(.*?)\s+OS=")
    gnre = re.compile(r"\sGN=(\S+)")
    with opn(a.sprot) as fh:
        for ln in fh:
            if ln.startswith(">"):
                acc = ln[1:].split(None, 1)[0]
                if acc in need:
                    m = hdr.match(ln); g = gnre.search(ln)
                    desc = m.group(2) if m else ln[1:].split(None, 1)[1].strip()
                    gn = g.group(1) if g else None
                    sp_desc[acc] = (re.sub(r"\s*\(Fragment\)$", "", desc), gn or "")
    log(f"Swiss-Prot hits: {len(sp_hit):,} proteins")

    # InterProScan: Pfam IDs, InterPro IDs + names, GO (column 15 = pathways is skipped)
    pfam = collections.defaultdict(set); ipr = collections.defaultdict(collections.Counter)
    ipr_name = {}; go = collections.defaultdict(set); n = 0
    with opn(a.ips) as fh:
        for ln in fh:
            f = ln.split("\t", 14)
            if len(f) < 11:
                continue
            n += 1; q = f[0]
            if f[3] == "Pfam":
                pfam[q].add(f[4])
            if len(f) > 11 and f[11] not in ("", "-"):
                ipr[q][f[11]] += 1; ipr_name[f[11]] = f[12]
            if len(f) > 13 and f[13] not in ("", "-"):
                go[q].update(t.split("(")[0] for t in f[13].split("|") if t.startswith("GO:"))
    log(f"InterProScan: {n:,} matches, {len(set(pfam) | set(ipr)):,} proteins with Pfam/InterPro")

    # eggNOG-mapper
    egg = {}
    if a.eggnog:
        cols = None
        with opn(a.eggnog) as fh:
            for ln in fh:
                if ln.startswith("#query"):
                    cols = ln[1:].rstrip("\n").split("\t"); continue
                if ln.startswith("#") or cols is None:
                    continue
                r = dict(zip(cols, ln.rstrip("\n").split("\t")))
                egg[r["query"]] = r
                if r.get("GOs", "-") != "-":
                    go[r["query"]].update(r["GOs"].split(","))
        log(f"eggNOG: {len(egg):,} proteins")

    def annot(m):
        e = egg.get(m, {}); d = lambda k: "" if e.get(k, "-") in ("-", "") else e[k]
        prod, src = "", ""
        if m in sp_hit:
            prod, src = sp_desc.get(sp_hit[m][0], ("", ""))[0], "Swiss-Prot"
        if not prod and d("Description"):
            prod, src = d("Description"), "eggNOG"
        if not prod and ipr[m]:
            prod, src = ipr_name[ipr[m].most_common(1)[0][0]], "InterPro"
        name = d("Preferred_name") or (sp_desc.get(sp_hit[m][0], ("", ""))[1] if m in sp_hit else "")
        return dict(name=name, product=prod or "hypothetical protein", source=src or "none",
                    sp=m in sp_hit and sp_hit[m] or ("", "", ""),
                    pfam=sorted(pfam[m]), ipr=sorted(ipr[m]), go=sorted(go[m]),
                    egg_name=d("Preferred_name"), egg_desc=d("Description"), cog=d("COG_category"),
                    kegg=d("KEGG_ko"))

    def attrs(x):
        out = []
        if x["name"]: out.append("Name=" + esc(x["name"]))
        out.append("product=" + esc(x["product"]))
        out.append("annotation_source=" + x["source"])
        dbx = [f"Pfam:{p}" for p in x["pfam"]] + [f"InterPro:{i}" for i in x["ipr"]]
        if x["sp"][0]:
            acc = x["sp"][0].split("|")[1] if x["sp"][0].count("|") >= 2 else x["sp"][0]
            dbx.append("UniProtKB/Swiss-Prot:" + acc)
        if dbx: out.append("Dbxref=" + ",".join(esc(v) for v in dbx))
        if x["go"]: out.append("Ontology_term=" + ",".join(x["go"]))
        if x["kegg"]: out.append("kegg_ko=" + esc(x["kegg"]))
        return out

    # pass 1: mRNA -> gene, score isoforms; pass 2: write
    lines = opn(a.gff).read().splitlines()
    gid_of = {}; best = {}
    rank = {"Swiss-Prot": 3, "eggNOG": 2, "InterPro": 1, "none": 0}
    for ln in lines:
        f = ln.split("\t")
        if len(f) == 9 and f[2] in ("mRNA", "transcript"):
            at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            m, g = at.get("ID"), at.get("Parent")
            gid_of[m] = g; x = annot(m)
            if g not in best or rank[x["source"]] > rank[best[g][1]["source"]]:
                best[g] = (m, x)
    strip = re.compile(r";(Name|product|annotation_source|Dbxref|Ontology_term|kegg_ko)=[^;]*")
    with open(a.out_gff, "w") as o:
        for ln in lines:
            f = ln.split("\t")
            if len(f) == 9 and f[2] in ("gene", "mRNA", "transcript"):
                at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
                x = best.get(at.get("ID"), (None, None))[1] if f[2] == "gene" else annot(at.get("ID"))
                if x:
                    f[8] = strip.sub("", ";" + f[8]).lstrip(";") + ";" + ";".join(attrs(x))
                ln = "\t".join(f)
            o.write(ln + "\n")

    cols = ["gene", "mRNA", "name", "product", "source", "swissprot_hit", "swissprot_pid", "swissprot_evalue",
            "eggnog_name", "eggnog_description", "cog", "kegg_ko", "pfam", "interpro", "go"]
    with open(a.out_tsv, "w") as o:
        o.write("\t".join(cols) + "\n")
        for g, (m, x) in best.items():
            o.write("\t".join([g, m, x["name"], x["product"], x["source"], *x["sp"], x["egg_name"], x["egg_desc"],
                               x["cog"], x["kegg"], ",".join(x["pfam"]),
                               ",".join(f"{i}({ipr_name[i]})" for i in x["ipr"]), ",".join(x["go"])]) + "\n")
    c = collections.Counter(x["source"] for _, x in best.values())
    log(f"genes: {len(best):,}; product from " + ", ".join(f"{k} {c[k]:,}" for k in rank))


if __name__ == "__main__":
    main()
