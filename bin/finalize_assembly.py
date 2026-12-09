#!/usr/bin/env python3
"""Rename scaffolds to chromosome names using alignment to a reference,
write the final FASTA, AGP, contig FASTA, a name map, and renamed BEDs.

Chromosome assignment: for each scaffold, sum aligned query bases (mapq>=20)
per reference sequence; if >=50% of the scaffold's aligned bases hit one
reference chromosome listed in --chr-map and the scaffold is >=1 Mb, it takes
that chromosome name. A second scaffold assigned to the same chromosome gets a
suffix (_2, _3 ...) and is flagged in the name map so you can inspect it.
"""
import argparse, collections, gzip, os, re, sys


def read_fasta(path):
    """Yield (name, seq) — name is the first word of the header."""
    opener = gzip.open if path.endswith(".gz") else open
    name, chunks = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def write_fasta(fh, name, seq, width=80):
    fh.write(f">{name}\n")
    for i in range(0, len(seq), width):
        fh.write(seq[i:i + width] + "\n")


def chrom_sort_key(name):
    m = re.match(r"chr(\d+)(?:_(\d+))?$", name)
    return (int(m.group(1)), int(m.group(2) or 1)) if m else (10**6, 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--paf", required=True, help="scaffolds (query) vs reference (target)")
    ap.add_argument("--chr-map", required=True, help="TSV: reference_seq_id <tab> chrN")
    ap.add_argument("--mito", default="", help="mitogenome FASTA (optional; omitted if absent)")
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--min-len", type=int, default=1000)
    ap.add_argument("--min-chr-len", type=int, default=1_000_000)
    ap.add_argument("--bed", nargs="*", default=[])
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    chr_map = dict(l.split()[:2] for l in open(a.chr_map) if l.strip() and not l.startswith("#"))

    # aligned bases per (scaffold, reference chromosome)
    hits = collections.defaultdict(collections.Counter)
    for line in open(a.paf):
        f = line.split("\t")
        if int(f[11]) < 20:
            continue
        hits[f[0]][f[5]] += int(f[3]) - int(f[2])

    seqs = dict(read_fasta(a.fasta))
    pfx = a.prefix
    names, notes = {}, {}
    used = collections.Counter()
    # longest first so the largest scaffold for a chromosome gets the plain name
    for s in sorted(seqs, key=lambda k: -len(seqs[k])):
        L = len(seqs[s])
        if L < a.min_len:
            continue
        tot = sum(hits[s].values())
        if tot and L >= a.min_chr_len:
            ref, n = hits[s].most_common(1)[0]
            if ref in chr_map and n / tot >= 0.5:
                c = chr_map[ref]
                used[c] += 1
                names[s] = c if used[c] == 1 else f"{c}_{used[c]}"
                notes[s] = f"{ref}\t{n / tot:.3f}" + ("\tEXTRA_SCAFFOLD_FOR_CHR" if used[c] > 1 else "")
                continue
        names[s] = None  # unplaced, numbered below
        notes[s] = f"{hits[s].most_common(1)[0][0] if tot else 'NA'}\t{(hits[s].most_common(1)[0][1] / tot) if tot else 0:.3f}"

    unplaced = [s for s in sorted(seqs, key=lambda k: -len(seqs[k])) if s in names and names[s] is None]
    for i, s in enumerate(unplaced, 1):
        names[s] = f"scaf{i:04d}"

    order = sorted([s for s in names if names[s].startswith("chr")], key=lambda s: chrom_sort_key(names[s])) + unplaced
    final = {s: f"{pfx}_{names[s]}" for s in order}

    os.makedirs(a.outdir, exist_ok=True)
    out = lambda n: os.path.join(a.outdir, n)
    gap_re = re.compile(r"[Nn]+")
    with open(out(f"{pfx}.genome.fa"), "w") as fa, open(out(f"{pfx}.contigs.fa"), "w") as cf, \
         open(out(f"{pfx}.genome.agp"), "w") as agp, open(out("name_map.tsv"), "w") as nm, \
         open(out("removed_short.fa"), "w") as rs:
        agp.write("##agp-version\t2.1\n")
        nm.write("original\tfinal\tlength\tbest_ref_seq\tfrac_aligned_to_best\tflag\n")
        for s in order:
            new, seq = final[s], seqs[s]
            write_fasta(fa, new, seq)
            nm.write(f"{s}\t{new}\t{len(seq)}\t{notes[s]}\n")
            # AGP: alternate contig (W) and gap (N) lines; split contigs at N runs
            part, pos, ci = 0, 0, 0
            for m in list(gap_re.finditer(seq)) + [None]:
                end = m.start() if m else len(seq)
                if end > pos:
                    part += 1; ci += 1
                    cid = f"{new}_ctg{ci}"
                    agp.write(f"{new}\t{pos+1}\t{end}\t{part}\tW\t{cid}\t1\t{end-pos}\t+\n")
                    write_fasta(cf, cid, seq[pos:end])
                if m:
                    part += 1
                    agp.write(f"{new}\t{m.start()+1}\t{m.end()}\t{part}\tN\t{m.end()-m.start()}\tscaffold\tyes\talign_genus\n")
                    pos = m.end()
        if a.mito and os.path.exists(a.mito) and os.path.getsize(a.mito) > 0:
            mt = [seq for _, seq in read_fasta(a.mito)]
            if len(mt) != 1:
                sys.exit(f"expected exactly one mitogenome sequence, got {len(mt)}")
            write_fasta(fa, f"{pfx}_MT", mt[0])
            nm.write(f"mitohifi\t{pfx}_MT\t{len(mt[0])}\tNA\tNA\n")
            agp.write(f"{pfx}_MT\t1\t{len(mt[0])}\t1\tW\t{pfx}_MT_ctg1\t1\t{len(mt[0])}\t+\n")
            write_fasta(cf, f"{pfx}_MT_ctg1", mt[0])
        else:
            print("no mitogenome supplied: final assembly has no MT sequence", file=sys.stderr)
        for s, seq in seqs.items():
            if s not in names:
                write_fasta(rs, s, seq)

    # carry provenance BEDs through the rename (coordinates are unchanged)
    for bed in a.bed:
        if not os.path.exists(bed):
            continue
        with open(bed) as fh, open(out(os.path.basename(bed)), "w") as o:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] in final:
                    f[0] = final[f[0]]
                    o.write("\t".join(f) + "\n")

    n_chr = sum(1 for s in order if names[s].startswith("chr"))
    print(f"{n_chr} chromosome-assigned scaffolds, {len(unplaced)} unplaced, + MT", file=sys.stderr)


if __name__ == "__main__":
    main()
