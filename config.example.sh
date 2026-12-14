#!/usr/bin/env bash
# =============================================================================
# config.example.sh — copy to config.sh and edit everything marked EDIT:
#   cp config.example.sh config.sh
# config.sh is sourced by submit.sh and every stage script, and is git-ignored.
# =============================================================================

# ---- Project layout ---------------------------------------------------------
# EDIT: where the pipeline outputs live (needs ~2 TB free)
PROJECT_DIR="/path/to/project"
WORKDIR="${PROJECT_DIR}/work"
REFDIR="${PROJECT_DIR}/refs"                  # downloaded references/databases
LOGDIR="${PROJECT_DIR}/logs"

# SLURM job-name prefix (jobs are named <JOB_PREFIX>_<stage>_<sample>)
JOB_PREFIX="${USER}"

# Optional: e-mail when each job finishes or fails, so you can disconnect and go
# home. Leave "" for no e-mails.
MAIL_USER=""                                  # EDIT: your e-mail address, or "" for none
MAIL_TYPE="END,FAIL"                          # or "FAIL" for failures only

# ---- Samples ----------------------------------------------------------------
SAMPLES=(male female)

# EDIT: HiFi input per sample. Space-separated list; .bam, .fastq.gz or .fasta.gz
# (multiple SMRT cells are fine — they are concatenated in stage 00).
declare -A HIFI_READS=(
  # Raw HiFi reads for Horkan et al. 2026: <SRA/ENA accessions to be added on publication>
  [male]="/path/to/male.hifi_reads.bam"
  [female]="/path/to/female.hifi_reads.bam"
)

# Short prefix used for sequence and gene IDs (e.g. NvM_chr1, NvM_g000010)
declare -A PREFIX=( [male]="NvM" [female]="NvF" )

# Used by stage 05 (cross-sex gap patching) and 16 (sex comparison)
declare -A OTHER_SEX=( [male]="female" [female]="male" )

# Filled in AFTER stage 02: which hifiasm parameter set to carry forward.
declare -A CHOSEN_PARAMSET=( [male]="default" [female]="default" )
# Contigs to split before scaffolding (decided from stage 04b read evidence). Leave a sex
# out, or set "", to use 04b_check_joins/breaks.tsv from your own run instead.
declare -A JOIN_BREAKS=( [female]="${PIPELINE_DIR}/data/female_join_breaks.tsv" )   # published decisions (Horkan et al. 2026)

# ---- Organism ---------------------------------------------------------------
TAXID=45351                       # NCBI taxid, Nematostella vectensis (used by FCS-GX)
TELO_MOTIF="TTAGGG"               # metazoan telomere repeat; confirm with `tidk explore` (stage 07)
TELO_MOTIF_REV="CCCTAA"           # reverse complement, passed to hifiasm --telo-m
EST_GENOME_SIZE="270m"            # prior estimate (jaNemVect1.1 = 269 Mb); stage 00 re-estimates
KMER=21                           # k for meryl / GenomeScope2 / Merqury

# ---- hifiasm parameter sweep (stage 01) -------------------------------------
# Each entry: name="extra hifiasm args". 'default' must exist (others reuse its overlaps).
# -s : duplicate-purging similarity threshold (default 0.75)
# -l : purge level (0 = off, 3 = aggressive; default 3 for non-trio)
declare -A HIFIASM_PARAMSETS=(
  [default]=""
  [s055]="-s 0.55"
  [l0]="-l 0"
)
HIFIASM_HOM_COV=""                # optional: set to homozygous peak from GenomeScope (e.g. "--hom-cov 80")

# ---- Reference-guided scaffolding (stage 04) --------------------------------
# No Hi-C is used. Contigs are ordered/oriented against published chromosome
# assemblies only; contigs are never broken (no `ragtag correct`).
# EDIT: download as described in README §2.
REF_PRIMARY="${REFDIR}/jaNemVect1.1/GCF_932526225.1_jaNemVect1.1_genomic.fa"   # EDIT: RefSeq jaNemVect1.1, 15 chr (NC_064034-48)
REF_SECONDARY="${REFDIR}/Nvec200/Nvec200.fasta"    # independent chromosome assembly (Nat Commun 2023, doi:10.1038/s41467-023-44080-7); "" to skip
RAGTAG_MM2="-x asm10"            # allows for between-clone divergence; asm5 is stricter
# Map reference chromosome names -> chr1..chr15 (2-col TSV: ref_seq_id  chrN). See README.
REF_CHR_MAP="${PIPELINE_DIR}/data/jaNemVect1.1_chr_map.tsv"   # shipped with the repo

# ---- Patching (stage 05) ----------------------------------------------------
PATCH_WITH_OWN_HAPLOTIGS=true     # first fill gaps from this individual's alternate contigs
PATCH_WITH_OTHER_SEX=true         # then fill remaining gaps from the other sex's contigs
PATCH_FILL_ONLY=true              # true = only fill existing gaps, never create new joins

# ---- Decontamination / organelle (stage 03) ---------------------------------
# NCBI FCS. The GX database is ~470 GB: use a shared copy if your site has one.
FCS_GX_DB="/path/to/fcs-gx/gxdb"                     # EDIT
FCS_GX_MODULE="fcs-gx/0.5.5"                          # EDIT: environment module providing run_gx and gx
FCS_ADAPTOR_MODULE="fcs-adaptor/0.5.5"                # EDIT
FCS_ADAPTOR_DIR="/path/to/fcs-adaptor"                # EDIT: folder with run_fcsadaptor.sh + fcs-adaptor .sif
RUN_MITOHIFI=false                                    # true if your cluster can run the MitoHiFi container
FCS_SIF_DIR="${REFDIR}/containers"                    # run_fcsadaptor.sh + fcs-adaptor.sif (setup job)
MITO_REF_ACC="NC_008164.1"                            # only complete Nematostella mitogenome in NCBI
                                                      # (titled "Nematostella sp. JVK-2006"); MitoHiFi only needs a close seed
MITO_REF_FA="${REFDIR}/mito/${MITO_REF_ACC}.fasta"
MITO_REF_GB="${REFDIR}/mito/${MITO_REF_ACC}.gb"
RUN_PURGE_DUPS=false              # hifiasm already purges; extra purging risks discarding
                                  # divergent sex-linked haplotigs. Turn on only if Merqury/BUSCO
                                  # show residual duplication. Removed sequence is always kept.

# ---- QC ---------------------------------------------------------------------
BUSCO_LINEAGES="metazoa_odb12 eukaryota_odb12"   # BUSCO v6 datasets; downloaded automatically if missing
BUSCO_DOWNLOADS="${REFDIR}/busco_downloads"       # offline lineage dir
COMPLEASM_LIB="${REFDIR}/mb_downloads"

# ---- Annotation -------------------------------------------------------------
# Liftoff source annotation (transferred onto the new assembly, as in the Hydractinia paper).
# RefSeq jaNemVect1.1 gene models; sequence names match REF_PRIMARY (downloaded by ./submit.sh setup annot).
LIFTOFF_REF_FA="${REF_PRIMARY}"
LIFTOFF_REF_GFF="${REFDIR}/jaNemVect1.1/GCF_932526225.1_jaNemVect1.1_genomic.gff"
# Protein evidence for BRAKER3: OrthoDB v11 Metazoa partition (the BRAKER-recommended set)
# + RefSeq proteomes of N. vectensis and other cnidarians (concatenated in stage 10)
ORTHODB_URL="https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Metazoa.fa.gz"
ORTHODB_PROTEINS="${REFDIR}/proteins/Metazoa.fa"
EXTRA_PROTEOMES="GCF_932526225.1 GCF_001417965.1 GCF_013753865.1 GCF_037890685.1"   # Nvec, Exaiptasia, Acropora millepora, Hydra
EXTRA_PROTEINS="${REFDIR}/proteins/cnidaria_extra.fa"   # "" to skip
# RNA-seq for BRAKER3: public runs listed in data/rnaseq_runs.tsv (first RNASEQ_MAX_PAIRS pairs of each).
# Files are <ID>_1.fastq.gz / <ID>_2.fastq.gz in RNASEQ_DIR. Set RNASEQ_IDS="" for protein-only mode.
RNASEQ_DIR="${REFDIR}/rnaseq"
RNASEQ_PUBLIC_IDS="$(grep -v '^#' "${PIPELINE_DIR}/data/rnaseq_runs.tsv" | cut -f1 | paste -sd, -)"
RNASEQ_IDS="${RNASEQ_PUBLIC_IDS}"      # all sets BRAKER uses (in-house ids are appended below)
RNASEQ_MAX_PAIRS=20000000         # per public run; plenty for BRAKER hints
RNASEQ_PARALLEL=4                 # public runs downloaded at the same time
# Optional in-house RNA-seq already on disk. Each line: <id> <tab> <fastq.gz> (single-end).
# Files are symlinked into RNASEQ_DIR as <id>.fastq.gz by the setup job; ids are added to RNASEQ_IDS.
LOCAL_RNASEQ_TSV=""   # optional TSV: id <tab> /path/to/reads.fastq.gz (single-end) — linked, not copied
if [[ -n "${LOCAL_RNASEQ_TSV}" && -s "${LOCAL_RNASEQ_TSV}" ]]; then
  RNASEQ_IDS+=",$(grep -v '^#' "${LOCAL_RNASEQ_TSV}" | cut -f1 | paste -sd, -)"
fi
RUN_HELIXER=true                  # deep-learning ab initio models used to fill gaps in evidence-based set
HELIXER_LINEAGE="invertebrate"
# Gene predictors come from environment modules (cerebro only runs admin-approved containers)
BRAKER_MODULE="BRAKER/3.0.8"
HELIXER_MODULE="helixer/0.3.5"

# Functional annotation
INTERPROSCAN_MODULE="interproscan"            # EDIT: module name on your cluster, or "" to use the conda env
EGGNOG_DATA_DIR="${REFDIR}/eggnog"
SWISSPROT_FA="${REFDIR}/uniprot/uniprot_sprot.fasta"
OMARK_DB="${REFDIR}/omark/LUCA.h5"
RFAM_CM_DIR=""                    # optional: dir with Rfam.cm + Rfam.clanin for cmscan; "" to skip

# Repeat classification (stage 08): Dfam FamDB root + curated-consensus partitions.
# RepeatClassifier and RepeatMasker 4.2 need these; fetched by the setup job or stage 08.
DFAM_DIR="${REFDIR}/dfam"
DFAM_URL="https://www.dfam.org/releases/Dfam_4.0/families/FamDB"
DFAM_FILES="dfam40.0.h5 dfam40.curated.consensus.0.h5"

# ---- Software ---------------------------------------------------------------
# Conda environments (create from envs/*.yml; see README §1)
ENV_ASM="nvec_asm"
ENV_QC="nvec_qc"
ENV_BUSCO="nvec_busco"
ENV_REPEATS="nvec_repeats"
ENV_ANNOT="nvec_annot"
ENV_FUNC="nvec_func"

# Containers (Apptainer/Singularity). EDIT the module name to whatever your cluster provides.
CONTAINER_MODULE="apptainer"
MITOHIFI_SIF="${REFDIR}/containers/mitohifi.sif"   # docker://ghcr.io/marcelauliano/mitohifi:master
