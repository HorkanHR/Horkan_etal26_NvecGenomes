# Horkan_etal26_NvecGenomes
Code used for assembly and analysis of *N. vectensis* genomes in Horkan et al. 2026.

This directory contains the following:

| Analysis | Where | Status |
|---|---|---|
| Library demultiplexing and initial read QC | stage 00 (demultiplexing done by the sequencing core) | done |
| Primary, haplotype-aware genome assembly with hifiasm | stages 01–02 | done |
| QC | stages 02, 07 | done |
| Scaffolding of primary contigs | stages 04, 04b | done |
| Cross-reference backfilling (gap filling from the other sex) | stage 05 | done |
| Backfilling from current reference assemblies | — | to add |
| QC (including cnidarian BUSCO) | stages 07, 07b | done; cnidarian lineage to add |
| Repeat annotation and soft-masking | stage 08 | done |
| Gene model prediction (BRAKER3 + Liftoff + Helixer, merged) | stages 09–12 | done |
| Gene-set QC (BUSCO, OMArk) | stage 13 | done |
| Non-coding RNA (tRNAs, rRNAs) | stage 14 | done |
| Functional annotation (InterProScan, eggNOG-mapper, Swiss-Prot) | stage 15 | done |
| Male vs female whole-genome comparison | stage 16 | done |
| Gene model validation with RNA-seq across conditions and development | `data/rnaseq_runs.tsv`, stage 10 | in progress |
| Manual annotation cleanup | — | to add |

The rest of this README describes the pipeline: chromosome-level assembly and annotation of male and female *Nematostella vectensis* genomes from PacBio HiFi reads, **without Hi-C**, as numbered SLURM stages.

Each sex is assembled blind from the other. Contigs are placed on chromosomes against a published reference, after every contig that spans two reference chromosomes has been tested with read evidence. Gaps are then filled, first from the animal's own haplotigs and then from the other sex. Every base borrowed from the other sex is tracked, so the two assemblies can later be compared for sex-specific sequence. The structure follows the *Hydractinia* genome paper ([Kon-Nanjo et al. 2023](https://doi.org/10.1093/g3journal/jkad107)), with current tools.

> Status: assembly (00–07b) and annotation (08–16) stages have been run end to end for both sexes. Comparative-genomics stages will be added on publication. See [CHANGELOG.md](CHANGELOG.md).

---

## Pipeline at a glance

```
 HiFi reads ─► 00 read QC, adapter filter, k-mers, GenomeScope2
            ─► 01 hifiasm × parameter sweep  (primary + alt, hap1 + hap2)
            ─► 02 compare sweeps (contiguity / compleasm / Merqury)        ◄── checkpoint: choose
            ─► 03 remove mito contigs, FCS-adaptor + FCS-GX  (MitoHiFi optional)
            ─► 04 RagTag scaffold vs jaNemVect1.1 (optionally cross-checked vs Nvec200)
            ─► 04b test contigs that switch reference chromosome           ◄── checkpoint: split?
            ─► 05 fill gaps: own haplotigs, then other sex  (exact provenance BEDs)
            ─► 06 rename chr1–15 / scaf / MT, AGP, contigs
            ─► 07 assembly QC  (BUSCO, compleasm, Merqury, QUAST, Inspector,
                               coverage, telomeres, dotplots, MultiQC)
            ─► 07b classify sequence beyond the haploid size
                  (both-haplotype / hemizygous / allelic duplicate; absent from other sex)
            ─► 08 RepeatModeler2 + RepeatMasker
            ─► 09 Liftoff  │ 10 BRAKER3  │ 11 Helixer (GPU, optional)
            ─► 12 merge gene models, filter, stable IDs
            ─► 13 gene QC (BUSCO proteins, OMAmer + OMArk)
            ─► 14 ncRNA (tRNAscan-SE; rRNA with Infernal + Rfam models; Rfam cmscan optional)
            ─► 15 functional annotation (InterProScan, eggNOG-mapper, DIAMOND/Swiss-Prot)
            ─► 16 male vs female: SyRI + plotsr + dotplot
```

## Design decisions

| Decision | Choice | Why |
|---|---|---|
| Contig assembly | hifiasm, dual and primary modes, small `-s`/`-l` sweep | HiFi-only; the sweep checks how purging handles heterozygosity. |
| Haplotypes | Keep primary + alternate and hap1 + hap2 | Sex-linked sequence may resolve only in the alternate or haplotype sets. Nothing is thrown away. |
| Extra purging | `purge_dups` off by default | Divergent sex-linked haplotigs look like duplicates. Stage 07b reports allelic duplicates explicitly instead. |
| Scaffolding | RagTag `scaffold` against jaNemVect1.1; RagTag never breaks contigs | No Hi-C. The reference only orders and orients contigs. |
| Cross-chromosome contigs | Stage 04b tests every contig spanning two reference chromosomes with spanning/clipped reads from both sexes and the haplotype assemblies. Reviewed joins are listed in `breaks.tsv` and split before re-scaffolding. | Separates assembly misjoins from real rearrangements, which may matter for sex determination. |
| Gap filling | RagTag `patch --fill-only --aligner minimap2`: own haplotigs, then the other sex | Only existing gaps are filled. Provenance is read from RagTag's AGPs, so every borrowed base is known exactly. |
| Gene prediction | BRAKER3 + Liftoff (+ Helixer), merged with AGAT | Evidence-based models first; lifted and ab initio models fill gaps. |
| Gene-set QC | BUSCO + OMArk | OMArk also flags contaminant and fragmented proteins. |
| Repeats | RepeatModeler2 (with LTR discovery) + RepeatMasker, Dfam 4.0 via FamDB | A species-specific library first; Dfam supplies curated classifications. |
| Function | InterProScan + eggNOG-mapper + DIAMOND vs Swiss-Prot | Swiss-Prot instead of nr: faster, and curated names. |

> **Reporting "chromosome-level without Hi-C":** order and orientation *between* contigs come from the reference. Describe it that way, e.g. "contigs were ordered and oriented with RagTag against jaNemVect1.1; no Hi-C data were used". Stage 07 reports how many chromosomes are a single contig and how many have telomeres at both ends.

---

## 1. Requirements

- A SLURM cluster, with conda (or mamba) and environment modules.
- About 2 TB of working space; 64 cores and 500 GB RAM for hifiasm; ~520 GB RAM for FCS-GX if the database is held in memory.
- NCBI FCS-GX and FCS-adaptor, either as environment modules (the default here) or installed from the [FCS wiki](https://github.com/ncbi/fcs/wiki).
- BRAKER3 and Helixer as environment modules (`BRAKER_MODULE`, `HELIXER_MODULE`; Helixer needs a GPU node).
- A container (Apptainer/Singularity) only for the optional MitoHiFi step, and only if your cluster allows user-built images.

## 2. Setup

```bash
git clone https://github.com/HorkanHR/Horkan_etal26_NvecGenomes.git && cd Horkan_etal26_NvecGenomes
cp config.example.sh config.sh          # then edit every line marked EDIT
module load conda
for y in envs/*.yml; do conda env create -f "$y"; done
tests/run_tests.sh                      # offline checks of the Python helpers
```

One-off downloads are done by two setup jobs:

- `./submit.sh setup refs` before phase 2: mito reference, FCS-adaptor.
- `./submit.sh setup annot` before phase 4: RefSeq gene models for Liftoff, OrthoDB and cnidarian proteins, the public RNA-seq in `data/rnaseq_runs.tsv`, missing conda environments, and Helixer models. It also writes `${REFDIR}/annotation_modules.txt`, a record of what the BRAKER and Helixer modules provide.
- `./submit.sh setup func` before phase 4: Swiss-Prot, eggNOG-mapper data, the OMArk database and, if the site module does not work, InterProScan. Stages 13 and 15 wait for it if it is still running.

### References and databases (`${REFDIR}`)

| Item | Source | Config variable |
|---|---|---|
| jaNemVect1.1 genome (15 chromosomes) | NCBI [GCF_932526225.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_932526225.1/) | `REF_PRIMARY` |
| jaNemVect1.1 RefSeq annotation (GFF3; names match `REF_PRIMARY`) | NCBI [GCF_932526225.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_932526225.1/) (setup annot) | `LIFTOFF_REF_*` |
| Nvec200 genome (optional second reference) | [Zimmermann et al. 2023](https://doi.org/10.1038/s41467-023-44080-7) | `REF_SECONDARY` |
| Mitogenome reference | NCBI `NC_008164.1` (downloaded by the setup job) | `MITO_REF_*` |
| FCS-GX database (~470 GB) | NCBI FCS; use a shared copy if your site has one | `FCS_GX_DB` |
| OrthoDB v11 Metazoa proteins | [Partitioned OrthoDB for BRAKER](https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/) (setup annot) | `ORTHODB_*` |
| Cnidarian proteomes | RefSeq GCF_932526225.1, GCF_001417965.1, GCF_013753865.1, GCF_037890685.1 (setup annot) | `EXTRA_PROTEOMES` |
| RNA-seq (20 public runs: adult male/female, gonad-bearing mesenteries, development, tissues, regeneration) | ENA, listed in `data/rnaseq_runs.tsv`; first 20 M pairs of each (setup annot) | `RNASEQ_*` |
| In-house RNA-seq (optional, single-end) | Any FASTQ already on disk, listed in a TSV (`id`, path); symlinked, not copied. Not used for Horkan et al. 2026. | `LOCAL_RNASEQ_TSV` |
| BUSCO lineages | downloaded automatically by stages 07 and 13 | `BUSCO_LINEAGES` |
| compleasm library | `compleasm download metazoa -L <dir>` | `COMPLEASM_LIB` |
| eggNOG-mapper data, Swiss-Prot, OMArk LUCA database, InterProScan | `./submit.sh setup func` | `EGGNOG_DATA_DIR`, `SWISSPROT_FA`, `OMARK_DB`, `INTERPROSCAN_*` |
| Dfam 4.0 FamDB (root + curated partitions) | Dfam, fetched by stage 08 | `DFAM_*` |

**Chromosome name map.** Stage 06 needs `chr_map.tsv` (reference accession → `chrN`, 15 lines):

```bash
grep '>' GCF_932526225.1_jaNemVect1.1_genomic.fna | grep -i chromosome \
  | sed -E 's/^>([^ ]+).*chromosome:? ?([0-9]+).*/\1\tchr\2/' > chr_map.tsv
```

## 3. Running

Submit each phase from the cluster's login node. Jobs are named `<JOB_PREFIX>_<stage>_<sample>`, and logs go to `${PROJECT_DIR}/logs/`. Add `--dry-run` to print the `sbatch` commands without submitting. Jobs in a phase are chained with `afterok` dependencies; if one fails, the jobs waiting on it are cancelled.

| Step | Command | Then |
|---|---|---|
| 1. Assemble each sex blind | `./submit.sh phase1 male` · `./submit.sh phase1 female` | **Checkpoint:** read `02_selection/paramset_comparison.tsv`; set `CHOSEN_PARAMSET`. Re-running `phase1` skips finished stages. |
| 2. Clean and scaffold | `./submit.sh phase2 <sex>` | Review `04_scaffold/low_confidence_placements.tsv`. |
| 2b. Test cross-chromosome contigs | `./submit.sh 04b <sex>` | **Checkpoint:** read `04b_check_joins/joins_report.tsv`. List the joins to split in `04b_check_joins/breaks.tsv` and rerun `./submit.sh 04 <sex>`. |
| 3. Patch, finalise, QC | `./submit.sh phase3 <sex>` (after phase 2 of **both** sexes) | **Checkpoint:** `07_qc/qc_summary.tsv`, dotplots, Merqury spectra, `07b_extra/summary.tsv`. |
| 4. Annotate | `./submit.sh setup annot` and `./submit.sh setup func`, then `./submit.sh phase4 <sex>` | Review `13_gene_qc/gene_qc_summary.tsv`. Re-running `phase4` skips finished stages and stages still queued. |
| 5. Compare sexes | `./submit.sh compare both` | |

Single stage: `./submit.sh 07 male`. Wait for another job: `./submit.sh 05 male --after 123456`.

### SLURM quick reference

| You want to… | Run |
|---|---|
| See queued and running jobs | `squeue -u $USER` |
| See what finished or failed today | `sacct -u $USER -S today --format=JobID,JobName%35,State,Elapsed,MaxRSS` |
| Watch a log live | `tail -F ${PROJECT_DIR}/logs/<job name>_<jobid>.out` |
| Cancel a job | `scancel <jobid>` |

Submitted jobs keep running after you log out; interactive sessions do not.

### Reproducing Horkan et al. 2026

The decisions made at each checkpoint for the published assemblies are recorded in the repository, so a rerun on the same raw data needs no manual review:

| Checkpoint | Published decision | Where it is recorded |
|---|---|---|
| hifiasm parameter set (stage 02) | `default` for both sexes | `CHOSEN_PARAMSET` in `config.example.sh` |
| Cross-chromosome contigs (stage 04b) | Four female contigs split; none in the male | `data/female_join_breaks.tsv` (`JOIN_BREAKS`) |
| Chromosome names (stage 06) | jaNemVect1.1 accession → chr1–15 | `data/jaNemVect1.1_chr_map.tsv` |

1. Download the raw HiFi reads ⟨SRA/ENA accessions to be added on publication⟩ and set `HIFI_READS` in `config.sh`.
2. Set `PROJECT_DIR`, the FCS paths and module names for your cluster; leave everything else as in `config.example.sh`.
3. Run `./submit.sh setup refs`, phases 1–3, `./submit.sh setup annot`, `./submit.sh setup func`, phase 4 and `compare` as above. Stage 04 applies the published splits automatically.

The break list identifies contigs by name, position and length. It applies only to the identical assembly, made from the same reads with the same hifiasm version (0.25.0-r726). If a contig's length differs, stage 04 stops with an explanation; then run stage 04b and review the joins yourself. Exact software versions are listed in `software_versions.tsv` ⟨to be added⟩.

## 4. Key outputs (`work/<sex>/`)

| Path | Contents |
|---|---|
| `06_final/<P>.genome.fa`, `.agp`, `.contigs.fa`, `name_map.tsv` | Final assembly (`<P>_chr1..15`, `<P>_scafNNNN`, `<P>_MT` if a mitogenome was assembled) |
| `06_final/patched_from_self.bed`, `patched_from_<other sex>.bed` | Every inserted segment with its source contig and coordinates |
| `03_clean/<sex>.{alt,hap1,hap2}.clean.fa`, `03_clean/removed/` | Retained haplotype sets; everything removed |
| `04b_check_joins/joins_report.tsv`, `*.bam` | Read evidence for each cross-chromosome contig (BAMs for IGV) |
| `07_qc/qc_summary.tsv`, `07_qc/multiqc/` | Assembly metrics |
| `07b_extra/summary.tsv`, `*.bed` | Sequence classes, incl. `hemizygous_absent_in_other_sex.bed` (sex-specific candidates) |
| `08_repeats/` | Repeat library, RepeatMasker GFF, soft-masked genome, repeat landscape |
| `12_genes/` | Final gene set (GFF3; protein, CDS and transcript FASTA, all isoforms and longest per gene); `model_source` tags each gene BRAKER3, Liftoff or Helixer |
| `13_gene_qc/gene_qc_summary.tsv` | BUSCO and OMArk on the proteome |
| `14_ncrna/` | tRNA and rRNA genes |
| `15_functional/` | Functional GFF3 and a per-gene annotation table |
| `work/compare_sexes/` | SyRI, plotsr, dotplot |

`scripts/report_versions.sh` writes `software_versions.tsv` for the Methods.

### Suggested targets

Merqury QV > 50; hap1 + hap2 k-mer completeness > 97%; BUSCO metazoa C > 93%, D < 2%; most chromosomes telomere-capped; few coverage-anomaly windows and Inspector structural errors.

## 5. Notes for sex-determination analyses

- Mask `patched_from_<other sex>.bed` before any male-vs-female comparison.
- Stage 07b lists hemizygous sequence absent from the other sex; stage 04b reports cross-chromosome junctions with read support from each sex.
- With one animal per sex, a candidate is only "sex-specific" after genotyping many animals of each sex.

## 6. Citation and licence

See [CITATION.cff](CITATION.cff). Please also cite the tools below. Licence: MIT, see [LICENSE](LICENSE).

## References

- hifiasm: Cheng et al. 2021, *Nat Methods*. https://doi.org/10.1038/s41592-020-01056-5
- RagTag: Alonge et al. 2022, *Genome Biol*. https://doi.org/10.1186/s13059-022-02823-7
- minimap2: Li 2018, *Bioinformatics*. https://doi.org/10.1093/bioinformatics/bty191
- Merqury: Rhie et al. 2020, *Genome Biol*. https://doi.org/10.1186/s13059-020-02134-9
- GenomeScope 2.0: Ranallo-Benavidez et al. 2020, *Nat Commun*. https://doi.org/10.1038/s41467-020-14998-3
- HiFiAdapterFilt: Sim et al. 2022, *BMC Genomics*. https://doi.org/10.1186/s12864-022-08375-1
- BUSCO: Manni et al. 2021, *Mol Biol Evol*. https://doi.org/10.1093/molbev/msab199
- compleasm: Huang & Li 2023, *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btad595
- NCBI FCS-GX: Astashyn et al. 2024, *Genome Biol*. https://doi.org/10.1186/s13059-024-03198-7
- MitoHiFi: Uliano-Silva et al. 2023, *BMC Bioinformatics*. https://doi.org/10.1186/s12859-023-05385-y
- Inspector: Chen et al. 2021, *Genome Biol*. https://doi.org/10.1186/s13059-021-02527-4
- QUAST: Gurevich et al. 2013, *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btt086
- mosdepth: Pedersen & Quinlan 2018, *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btx699
- gfastats: Formenti et al. 2022, *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btac460
- SAMtools: Danecek et al. 2021, *GigaScience*. https://doi.org/10.1093/gigascience/giab008
- SeqKit: Shen et al. 2016, *PLoS ONE*. https://doi.org/10.1371/journal.pone.0163962
- RepeatModeler2: Flynn et al. 2020, *PNAS*. https://doi.org/10.1073/pnas.1921046117
- BRAKER3: Gabriel et al. 2024, *Genome Res*. https://doi.org/10.1101/gr.278090.123
- Liftoff: Shumate & Salzberg 2021, *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btaa1016
- AGAT: Dainat, Zenodo. https://doi.org/10.5281/zenodo.3552717
- Helixer: https://github.com/weberlab-hhu/Helixer
- OMArk: Nevers et al. 2024, *Nat Biotechnol*. https://doi.org/10.1038/s41587-024-02147-w
- InterProScan 5: Jones et al. 2014, *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btu031
- eggNOG-mapper v2: Cantalapiedra et al. 2021, *Mol Biol Evol*. https://doi.org/10.1093/molbev/msab293
- tRNAscan-SE 2.0: Chan et al. 2021, *Nucleic Acids Res*. https://doi.org/10.1093/nar/gkab688
- Infernal 1.1: Nawrocki & Eddy 2013, *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btt509
- Rfam 14: Kalvari et al. 2021, *Nucleic Acids Res*. https://doi.org/10.1093/nar/gkaa1047
- Dfam: Storer et al. 2021, *Mobile DNA*. https://doi.org/10.1186/s13100-020-00230-y
- RepeatMasker: Smit, Hubley & Green. https://www.repeatmasker.org
- OrthoDB v11: Kuznetsov et al. 2023, *Nucleic Acids Res*. https://doi.org/10.1093/nar/gkac998
- OMAmer: Rossier et al. 2021, *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btab219
- DIAMOND: Buchfink et al. 2021, *Nat Methods*. https://doi.org/10.1038/s41592-021-01101-x
- UniProt/Swiss-Prot: The UniProt Consortium 2023, *Nucleic Acids Res*. https://doi.org/10.1093/nar/gkac1052
- SyRI: Goel et al. 2019, *Genome Biol*. https://doi.org/10.1186/s13059-019-1911-0
- plotsr: Goel & Schneeberger 2022, *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btac196
- tidk: https://github.com/tolkit/telomeric-identifier
- *Nematostella* chromosome assemblies: Zimmermann et al. 2023, *Nat Commun*. https://doi.org/10.1038/s41467-023-44080-7 ; jaNemVect1.1 [GCF_932526225.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_932526225.1/)
- *Hydractinia* template: Kon-Nanjo et al. 2023, *G3*. https://doi.org/10.1093/g3journal/jkad107
