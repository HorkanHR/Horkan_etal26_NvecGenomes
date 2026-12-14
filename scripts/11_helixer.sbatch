#!/usr/bin/env bash
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=0-12:00:00
# -----------------------------------------------------------------------------
# 11  Helixer deep-learning gene models (evidence-free, GPU)
# Used in stage 12 only to fill loci with NO BRAKER or Liftoff model, and as an
# independent comparison set. Optional: RUN_HELIXER=false skips it.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/11_helixer"; mkdir -p "${OUT}"; cd "${OUT}"
need "${FINAL_FA}"
module load "${HELIXER_MODULE}"
command -v Helixer.py >/dev/null || { echo "ERROR: ${HELIXER_MODULE} did not provide Helixer.py" >&2; exit 1; }
log "Helixer from module ${HELIXER_MODULE}: $(command -v Helixer.py)"

Helixer.py --fasta-path "${FINAL_FA}" --lineage "${HELIXER_LINEAGE}" \
  --species "Nematostella_vectensis_${S}" --gff-output-path "${P}.helixer.gff3"
log "Helixer genes: $(awk '$3=="gene"' "${P}.helixer.gff3" | wc -l)"
done_flag "${OUT}"
