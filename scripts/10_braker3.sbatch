#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=48
#SBATCH --mem=192G
#SBATCH --time=4-00:00:00
# -----------------------------------------------------------------------------
# 10  BRAKER3 evidence-based gene prediction on the soft-masked genome
#   * RNA-seq + proteins  -> BRAKER3 (GeneMark-ETP + AUGUSTUS + TSEBRA)
#   * proteins only       -> falls back automatically to BRAKER2-style
#                            GeneMark-EP+ mode when RNASEQ_IDS is empty
# This replaces the separate BRAKER2 (EP / ET) + TSEBRA runs used in the
# Hydractinia paper; BRAKER3 combines both evidence types in one run.
# Protein evidence = OrthoDB Metazoa partition + close cnidarian proteomes.
# Inputs are downloaded by ./submit.sh setup annot; BRAKER comes from BRAKER_MODULE.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/10_braker"; mkdir -p "${OUT}"; cd "${OUT}"
need "${MASKED_FA}" "${ORTHODB_PROTEINS}"
module load "${BRAKER_MODULE}"
command -v braker.pl >/dev/null || { echo "ERROR: ${BRAKER_MODULE} did not provide braker.pl" >&2; exit 1; }
log "BRAKER from module ${BRAKER_MODULE}: $(command -v braker.pl)"

# protein database (strip stop '*' / '.' characters some proteomes carry)
cat "${ORTHODB_PROTEINS}" ${EXTRA_PROTEINS:+"${EXTRA_PROTEINS}"} \
  | sed '/^>/! s/[*.]//g' > proteins.fa

# AUGUSTUS needs a writable config directory (helper in common.sh)
copy_augustus_config "${PWD}/augustus_config" || exit 1

ARGS=(--genome="${MASKED_FA}" --prot_seq=proteins.fa --softmasking --gff3
      --threads="${THREADS}" --species="Nvec_${S}_${JOB_PREFIX:-${USER}}"
      --workingdir=braker --AUGUSTUS_CONFIG_PATH="${PWD}/augustus_config")
if [[ -n "${RNASEQ_IDS}" ]]; then
  ARGS+=(--rnaseq_sets_ids="${RNASEQ_IDS}" --rnaseq_sets_dirs="${RNASEQ_DIR}")
  log "BRAKER3 mode: RNA-seq + proteins"
else
  log "BRAKER mode: proteins only (no RNASEQ_IDS set)"
fi
# remove a stale species model and working folder from a failed earlier run
rm -rf "augustus_config/species/Nvec_${S}_${JOB_PREFIX:-${USER}}" braker
braker.pl "${ARGS[@]}"

need braker/braker.gtf
cp braker/braker.gtf "${P}.braker.gtf"
[[ -s braker/braker.gff3 ]] && cp braker/braker.gff3 "${P}.braker.gff3"
log "BRAKER transcripts: $(awk '$3=="transcript"' braker/braker.gtf | wc -l)"
done_flag "${OUT}"
