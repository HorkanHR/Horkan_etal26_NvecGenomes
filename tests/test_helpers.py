#!/usr/bin/env python3
"""Offline tests for the pipeline's Python helpers (standard library only).
Run:  python3 tests/test_helpers.py    (or tests/run_tests.sh)"""
import gzip, importlib.util, os, subprocess, sys, tempfile, unittest

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin")


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BIN, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


def run(script, *args):
    return subprocess.run([sys.executable, os.path.join(BIN, script), *args], capture_output=True, text=True, check=True)


def paf(q, ql, qs, qe, t, tl, ts, te, match=None, alen=None, mapq=60, strand="+"):
    alen = alen or (qe - qs); match = match or alen
    return f"{q}\t{ql}\t{qs}\t{qe}\t{strand}\t{t}\t{tl}\t{ts}\t{te}\t{match}\t{alen}\t{mapq}\n"


class TestSplitContigs(unittest.TestCase):
    def test_cuts_and_conservation(self):
        with tempfile.TemporaryDirectory() as d:
            fa = os.path.join(d, "in.fa")
            open(fa, "w").write(">c1\n" + "A" * 1000 + "\n>c2\n" + "C" * 1000 + "\n>c3\n" + "G" * 50 + "\n")
            open(os.path.join(d, "b.tsv"), "w").write("contig\tstart\tend\nc1\t100\t150\nc2\t300\t700\n")
            run("split_contigs.py", "--fasta", fa, "--breaks", os.path.join(d, "b.tsv"),
                "--out", os.path.join(d, "o.fa"), "--bed", os.path.join(d, "o.bed"), "--min-keep", "100")
            bed = [l.split() for l in open(os.path.join(d, "o.bed"))]
            self.assertEqual([b[3] for b in bed], ["c1_1", "c1_2", "c2_1", "c2_2", "c2_3"])
            self.assertEqual(bed[0][2], "125")                       # short interval: midpoint cut
            self.assertEqual([b[1:3] for b in bed[2:]], [["0", "300"], ["300", "700"], ["700", "1000"]])
            seq = "".join(l.strip() for l in open(os.path.join(d, "o.fa")) if not l.startswith(">"))
            self.assertEqual(len(seq), 2050)                         # no bases lost


    def test_length_guard(self):
        with tempfile.TemporaryDirectory() as d:
            fa = os.path.join(d, "in.fa"); open(fa, "w").write(">c1\n" + "A" * 1000 + "\n")
            open(os.path.join(d, "b.tsv"), "w").write("#contig\tstart\tend\tcontig_len\nc1\t100\t150\t999\n")
            r = subprocess.run([sys.executable, os.path.join(BIN, "split_contigs.py"), "--fasta", fa, "--breaks",
                                os.path.join(d, "b.tsv"), "--out", os.path.join(d, "o.fa"), "--bed", os.path.join(d, "o.bed")],
                               capture_output=True, text=True)
            self.assertNotEqual(r.returncode, 0)
            self.assertIn("not the assembly the breaks were decided on", r.stderr)


class TestCheckJoins(unittest.TestCase):
    def test_find_switch(self):
        cj = load("check_joins")
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "a.paf")
            open(p, "w").write(paf("ctg", 4_000_000, 0, 2_000_000, "chrA", 9_000_000, 0, 2_000_000) +
                               paf("ctg", 4_000_000, 2_010_000, 4_000_000, "chrB", 9_000_000, 5_000_000, 6_990_000) +
                               paf("ok", 3_000_000, 0, 3_000_000, "chrA", 9_000_000, 3_000_000, 6_000_000))
            blocks, qlen = cj.read_paf(p, 20, 10_000)
            j = cj.find_joins(blocks, qlen, 1_000_000, 100_000)
            self.assertEqual(len(j), 1)
            self.assertEqual((j[0]["contig"], j[0]["start"], j[0]["end"]), ("ctg", 2_000_000, 2_010_000))

    def test_sam_and_verdict(self):
        cj = load("check_joins")
        self.assertEqual(cj.parse_sam("r\t0\tc\t100\t60\t10M2D5M3S\t*\t0\t0\t*\t*"), (0, 100, 116, 60, 0, 3))
        self.assertTrue(cj.verdict(40, 80, 70, 0).startswith("SUPPORTED"))
        self.assertTrue(cj.verdict(0, 150, 2, 100).startswith("LIKELY_MISJOIN"))
        self.assertTrue(cj.verdict(0, 150, 140, 5).startswith("UNRESOLVED"))


class TestPatchProvenance(unittest.TestCase):
    def test_two_rounds_with_projection(self):
        with tempfile.TemporaryDirectory() as d:
            s, o = os.path.join(d, "self"), os.path.join(d, "other"); os.makedirs(s); os.makedirs(o)
            w = lambda p, rows: open(p, "w").write("## agp-version 2.1\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
            # round 1: insert own alternate contig atg1 (1-20) at s1:51-70 and s3:11-20
            w(os.path.join(s, "ragtag.patch.agp"), [("s1", 1, 50, 1, "W", "seqA", 1, 50, "+"), ("s1", 51, 70, 2, "W", "qseq00000000", 1, 20, "+"),
                                                    ("s1", 71, 120, 3, "W", "seqB", 1, 50, "+"), ("s3", 11, 20, 2, "W", "qseq00000000", 1, 10, "+")])
            w(os.path.join(s, "ragtag.patch.rename.agp"), [("qseq00000000", 1, 20, 1, "W", "atg1", 1, 20, "+")])
            # round 2: s1 -> seq0 (+), s3 -> seq2 placed in reverse; insert male ptgX 1-30
            w(os.path.join(o, "ragtag.patch.ctg.agp"), [("s1", 1, 120, 1, "W", "seq0", 1, 120, "+"), ("s3", 1, 50, 1, "W", "seq2", 1, 50, "+")])
            w(os.path.join(o, "ragtag.patch.agp"), [("scf1", 1, 120, 1, "W", "seq0", 1, 120, "+"), ("scf1", 121, 150, 2, "W", "qseq00000000", 1, 30, "+"),
                                                    ("scf2", 1, 50, 1, "W", "seq2", 1, 50, "-")])
            w(os.path.join(o, "ragtag.patch.rename.agp"), [("qseq00000000", 1, 30, 1, "W", "ptgX", 1, 30, "+")])
            run("patch_provenance.py", "--self-dir", s, "--other-dir", o, "--other-label", "male", "--outdir", d)
            selfb = sorted(l.split()[:4] for l in open(os.path.join(d, "patched_from_self.bed")))
            other = [l.split()[:4] for l in open(os.path.join(d, "patched_from_male.bed"))]
            self.assertEqual(selfb, [["scf1", "50", "70", "self:atg1:1-20"], ["scf2", "30", "40", "self:atg1:1-10"]])
            self.assertEqual(other, [["scf1", "120", "150", "male:ptgX:1-30"]])


class TestClassifyExtra(unittest.TestCase):
    def test_classes(self):
        with tempfile.TemporaryDirectory() as d:
            j = lambda n: os.path.join(d, n)
            open(j("a.fai"), "w").write("NvM_chr1\t100000\nNvM_scaf0001\t30000\n")
            open(j("ref.paf"), "w").write(paf("NvM_chr1", 100000, 0, 90000, "R", 1, 0, 90000) + paf("NvM_scaf0001", 30000, 0, 30000, "R", 1, 0, 30000))
            open(j("self.paf"), "w").write(paf("NvM_scaf0001", 30000, 0, 30000, "NvM_chr1", 100000, 10000, 40000, 28500) +
                                           paf("NvM_chr1", 100000, 50000, 70000, "NvM_chr1", 100000, 70000, 90000, 19500))
            open(j("h1.paf"), "w").write(paf("h1a", 100000, 0, 100000, "NvM_chr1", 100000, 0, 100000) + paf("h1b", 30000, 0, 30000, "NvM_scaf0001", 30000, 0, 30000))
            open(j("h2.paf"), "w").write(paf("h2a", 80000, 0, 80000, "NvM_chr1", 100000, 0, 80000))
            open(j("o.paf"), "w").write(paf("m1", 80000, 0, 80000, "NvM_chr1", 100000, 0, 80000))
            with gzip.open(j("d.bed.gz"), "wt") as f:
                for x in range(0, 100000, 10000): f.write(f"NvM_chr1\t{x}\t{x + 10000}\t{70 if x >= 80000 else 140}\n")
                for x in range(0, 30000, 10000): f.write(f"NvM_scaf0001\t{x}\t{x + 10000}\t70\n")
            run("classify_extra.py", "--fai", j("a.fai"), "--ref-paf", j("ref.paf"), "--self-paf", j("self.paf"),
                "--hap1-paf", j("h1.paf"), "--hap2-paf", j("h2.paf"), "--other-paf", j("o.paf"), "--depth", j("d.bed.gz"),
                "--chrom-prefix", "NvM_chr", "--outdir", j("out"))
            bed = lambda c: [l.split() for l in open(j(f"out/{c}.bed"))]
            self.assertEqual(bed("hemizygous"), [["NvM_chr1", "80000", "100000"]])
            self.assertEqual(bed("hemizygous_absent_in_other_sex"), [["NvM_chr1", "80000", "100000"]])
            self.assertEqual(bed("allelic_duplicate"), [["NvM_scaf0001", "0", "30000"]])
            self.assertEqual(bed("repeat_multicopy"), [["NvM_chr1", "50000", "70000"]])
            self.assertEqual(bed("both_haplotypes"), [["NvM_chr1", "0", "50000"], ["NvM_chr1", "70000", "80000"]])


if __name__ == "__main__":
    unittest.main(verbosity=2)
