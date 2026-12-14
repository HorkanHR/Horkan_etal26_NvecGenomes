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

### Annotation set-up (phase 4)
- New `./submit.sh setup annot`: RefSeq jaNemVect1.1 gene models (Liftoff), OrthoDB v11 Metazoa + four cnidarian RefSeq proteomes, 20 public RNA-seq runs from ENA (capped at 20 M pairs each, 4 at a time, downloaded in resumable byte ranges so dropped connections and re-submissions continue where they stopped), missing conda environments, Helixer models, and a record of the module set-up.
- Optional in-house RNA-seq (`LOCAL_RNASEQ_TSV`): single-end FASTQ files already on disk are symlinked into the RNA-seq folder and added to BRAKER's evidence.
- Stage 08 and the set-up job fetch the Dfam 4.0 FamDB root and curated-consensus partitions (`DFAM_DIR`) and point FamDB at them; the bioconda RepeatMasker/RepeatModeler packages ship without Dfam data, so classification and masking otherwise fail.
- Stage 08 reuses an earlier unclassified RepeatModeler library (`RM_*/consensi.fa` + `families.stk`) and runs RepeatClassifier on it instead of repeating discovery.
- The set-up job checks every RNA-seq file record by record once (header, `+` line, sequence and quality of equal length) and downloads a corrupt file again; one bad record had stopped HISAT2 inside BRAKER.
- Stage 09 gives Liftoff its own link to the reference GFF, so the male and female jobs no longer build the same `<gff>_db` feature database at the same time.
- Stage 14 finds rRNA genes with Infernal cmsearch and the Rfam 5S, 5.8S, SSU and LSU eukaryote models (gathering thresholds) instead of barrnap, whose bioconda package lacks the eukaryote model; a re-run reuses an existing high-confidence tRNA set; each Rfam model is searched separately (8 threads, 128 GB for the large SSU/LSU models) and finished searches are kept.
- Stage 12 fix: the source-tagging step split GFF lines on spaces, which dropped every Liftoff mRNA and named gene line; it now splits on tabs. BRAKER `transcript` features are renamed `mRNA`, because `agat_sp_complement_annotations` only tests overlap between mRNAs; before this, every Liftoff and Helixer model was added on top of BRAKER (52,557 genes instead of about 22,000). A re-run deletes `tmp/` and the previous outputs first, because AGAT keeps an existing output file instead of overwriting it.
- `submit.sh phase4` no longer exits with an error when its last stage is skipped (it stopped `... && ./submit.sh phase4 female` chains). Stage 15 runs InterProScan with `-dp` (no EBI lookup from compute nodes) and reruns it if the protein set is newer than its results.
- Stage 13: OMArk 0.5.0 (`envs/nvec_omark.yml`, scientific stack from conda-forge) replaces the older OMArk, which found zero conserved HOGs in the current OMA LUCA.h5 at every taxonomic rank (`ZeroDivisionError` in `organize_results`). Each job builds its own OMArk env and ete3 NCBI taxonomy inside its stage folder (`13_gene_qc/omark_env`, `13_gene_qc/omark_ete/`): file locks on the shared project filesystem do not hold across nodes, and the male and female jobs writing one env broke pandas, and one `taxa.sqlite` gave `disk I/O error`. OMAmer search still runs from `nvec_annot`. Any failure in the OMArk block (env, taxonomy, OMAmer, OMArk) is logged and stage 13 finishes with BUSCO only. Finished BUSCO lineages newer than the proteome are kept on a rerun.
- Stage 15: `bin/add_functional.py` (standard library only) replaces `agat_sp_manage_functional_annotation.pl`, which hung for >11 h reading the InterProScan table (with `-pa` the pathway column reaches ~87 kb per line; 2.7 GB per sex). It adds Name / product / Dbxref (Pfam, InterPro, Swiss-Prot) / Ontology_term / kegg_ko to genes and mRNAs, and writes `<P>.functional_annotation.tsv` (one row per gene). Product priority: Swiss-Prot > eggNOG > InterPro > `hypothetical protein`. Finished eggNOG and DIAMOND results newer than the protein set are kept on a rerun.
- New `setup func` job (`./submit.sh setup func`): downloads Swiss-Prot, eggNOG-mapper 5.0.2 data (directly from eggnog5.embl.de), the OMArk LUCA database and, if no working cerebro module, the EBI InterProScan release. `phase4` makes stages 13 and 15 wait for it; stage 15 uses the local InterProScan install when present.
- Stage 10 clears BRAKER's working folder from a failed earlier run before starting again.
- Stages 10 (BRAKER3) and 11 (Helixer) use environment modules (`BRAKER_MODULE`, `HELIXER_MODULE`) instead of user-built containers.

### Infrastructure
- `submit.sh` phases with `afterok` dependencies; `phase1` and `phase4` skip finished stages, and `phase4` also skips stages whose job is still queued or running (stage 12 waits for it).
- Job-name prefix configurable (`JOB_PREFIX`).
- `config.example.sh` template; `config.sh` is git-ignored.
- `scripts/report_versions.sh` records tool versions for the Methods.
- `tests/run_tests.sh`: offline tests of the Python helpers.
- Published checkpoint decisions shipped in `data/` (female join breaks, jaNemVect1.1 chromosome map); stage 04 reads `JOIN_BREAKS` from config, and `split_contigs.py` refuses a break list whose contig lengths do not match.
- No hard-coded site- or user-specific names: job names, BRAKER species and temp folders all use `JOB_PREFIX`.

### Fixes
- `scripts/common.sh`: `done_flag` now writes the date into `.done` (was `touch`), because `need` checks for a non-empty file.
