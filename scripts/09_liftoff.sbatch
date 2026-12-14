#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=0-12:00:00
# -----------------------------------------------------------------------------
# 09  Liftoff: transfer the published reference annotation onto the new
#     assembly (equivalent to the Hsym_primary_v1.0 lift-over in the Hydractinia
#     paper). Only protein-coding models with intact start/stop codons and no
#     in-frame stops are kept (gffread -C -J -V), matching the paper's filter.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/09_liftoff"; mkdir -p "${OUT}"; cd "${OUT}"
need "${FINAL_FA}" "${LIFTOFF_REF_FA}" "${LIFTOFF_REF_GFF}"
use_env "${ENV_ANNOT}"

# Liftoff builds its feature database next to the GFF it is given (<gff>_db). Male and female
# run at the same time, so each job links the GFF into its own folder to avoid clashing.
ln -sfn "${LIFTOFF_REF_GFF}" ref.gff; rm -f ref.gff_db
liftoff -g ref.gff -o liftoff.gff3 -u unmapped_features.txt \
  -dir liftoff_tmp -p "${THREADS}" -copies -sc 0.95 -polish \
  "${FINAL_FA}" "${LIFTOFF_REF_FA}"

# -polish writes liftoff.gff3_polished (CDS re-aligned to restore ORFs)
IN=liftoff.gff3_polished; [[ -s "$IN" ]] || IN=liftoff.gff3
gffread "${IN}" -g "${FINAL_FA}" -C -J -V --keep-genes -F -o "${P}.liftoff.coding.gff3"
log "lifted coding transcripts kept: $(awk '$3=="mRNA"' "${P}.liftoff.coding.gff3" | wc -l)"
log "unmapped reference features: $(wc -l < unmapped_features.txt)"
rm -rf liftoff_tmp ref.gff_db
done_flag "${OUT}"
