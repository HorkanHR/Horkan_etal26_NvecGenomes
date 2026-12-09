#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=3-00:00:00
# -----------------------------------------------------------------------------
# 00  HiFi read preparation and k-mer profiling
#   1. Merge all SMRT cells (BAM -> FASTQ where needed)
#   2. Remove reads containing PacBio adapters (HiFiAdapterFilt)
#   3. Read length / quality stats (seqkit, NanoPlot)
#   4. k-mer database (meryl; reused by Merqury) + GenomeScope2
#      -> genome size, heterozygosity, repeat content, homozygous coverage peak
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/00_reads"; mkdir -p "${OUT}"; cd "${OUT}"
use_env "${ENV_ASM}"

# 1. Merge inputs into one FASTQ (globs in config are expanded here on purpose)
RAW="${S}.hifi.fastq.gz"
if [[ ! -s "${RAW}" ]]; then
  : > "${RAW}.tmp"
  for f in ${HIFI_READS[$S]}; do
    need "$f"; log "adding $f"
    case "$f" in
      *.bam) samtools fastq -@ "${THREADS}" "$f" | pigz -p "${THREADS}" >> "${RAW}.tmp" ;;
      *.gz)  cat "$f" >> "${RAW}.tmp" ;;
      *)     pigz -c -p "${THREADS}" "$f" >> "${RAW}.tmp" ;;
    esac
  done
  mv "${RAW}.tmp" "${RAW}"
fi

# 2. Adapter filtering (HiFiAdapterFilt expects <prefix>*.fastq.gz in the cwd)
if [[ ! -s "${READS}" ]]; then
  hifiadapterfilt.sh -p "${S}.hifi" -l 44 -m 97 -t "${THREADS}" -o hifiadapterfilt
  mv "hifiadapterfilt/${S}.hifi.filt.fastq.gz" "${READS}"
fi

# 3. Read statistics
seqkit stats -a -T -j "${THREADS}" "${RAW}" "${READS}" > "${S}.read_stats.tsv"
NanoPlot -t "${THREADS}" --fastq "${READS}" -o nanoplot --N50 --loglength -p "${S}_"

# 4. k-mer profile; histogram feeds GenomeScope2, DB feeds Merqury (stage 02/07)
if [[ ! -d "${MERYL_DB}" ]]; then
  meryl count k="${KMER}" threads="${THREADS}" memory=100 "${READS}" output "${MERYL_DB}"
fi
meryl histogram "${MERYL_DB}" > "${S}.k${KMER}.hist"
genomescope2 -i "${S}.k${KMER}.hist" -o genomescope -k "${KMER}" -p 2 -n "${S}"

# Coverage estimate against the prior genome size, for the log
bases=$(awk 'NR==2{print $5}' "${S}.read_stats.tsv")
log "HiFi bases after filtering: ${bases}  (~$(( bases / 270000000 ))x of 270 Mb)"
log "Check genomescope/${S}_summary.txt: if hifiasm misjudges the homozygous peak, set HIFIASM_HOM_COV"
done_flag "${OUT}"
