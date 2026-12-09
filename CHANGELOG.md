# Changelog

## 0.1.0 (unreleased)

First working version, used for the male (NvM) and female (NvF) founder assemblies.

### Assembly (stages 00–07b)
- 00 Read QC (HiFiAdapterFilt, SeqKit, NanoPlot), meryl k-mers, GenomeScope 2.0.
- 01–02 hifiasm in dual and primary modes over a small parameter sweep, compared by gfastats, compleasm and Merqury.
- 03 Mito-contig removal by alignment, NCBI FCS-adaptor and FCS-GX via environment modules; MitoHiFi optional (`RUN_MITOHIFI`).
- 04 RagTag scaffolding against jaNemVect1.1 (no Hi-C, contigs never broken by RagTag).
- 04b New: read-evidence test of contigs that switch reference chromosome (`check_joins.py`); reviewed joins can be split before scaffolding (`split_contigs.py`, `breaks.tsv`).
- 05 RagTag patch, fill-only, minimap2 aligner (nucmer default was impractically slow). Exact provenance BEDs read from RagTag's AGPs (`patch_provenance.py`).
- 06 Chromosome naming, AGP, contigs; mitogenome optional.
- 07 BUSCO (odb12 lineages downloaded on demand), compleasm, Merqury, read mapping, Inspector, telomeres, synteny.
- 07b New: classify every window as both-haplotype, hemizygous, allelic duplicate, repeat or unresolved; flag sequence absent from the reference and from the other sex (`classify_extra.py`).

### Infrastructure
- `submit.sh` phases with `afterok` dependencies; `phase1` skips finished stages.
- Job-name prefix configurable (`JOB_PREFIX`).
- `config.example.sh` template; `config.sh` is git-ignored.
- `scripts/report_versions.sh` records tool versions for the Methods.
- `tests/run_tests.sh`: offline tests of the Python helpers.
- Published checkpoint decisions shipped in `data/` (female join breaks, jaNemVect1.1 chromosome map); stage 04 reads `JOIN_BREAKS` from config, and `split_contigs.py` refuses a break list whose contig lengths do not match.
- No hard-coded site- or user-specific names: job names, BRAKER species and temp folders all use `JOB_PREFIX`.
