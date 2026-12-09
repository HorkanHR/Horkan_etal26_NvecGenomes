#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=0-12:00:00
# -----------------------------------------------------------------------------
# 04  Reference-guided scaffolding WITHOUT Hi-C
# Clean primary contigs are ordered and oriented against a published
# chromosome-level assembly with RagTag `scaffold`. RagTag never breaks contigs,
# so the HiFi contigs keep the final say on local structure; the reference only
# supplies order/orientation between contigs (joined with 100 N gaps).
# Exception: joins you have reviewed with stage 04b and listed in
# 04b_check_joins/breaks.tsv are split first (split_contigs.py); the split
# FASTA (03_clean/<sex>.pri.split.fa) then replaces the clean primary here and
# as the other sex's patch donor in stage 05.
#
# Safeguards against inheriting reference errors:
#   * scaffolding is repeated against a second, independently built reference;
#     every contig adjacency is compared and disagreements are written to
#     join_concordance.tsv (review these before accepting)
#   * RagTag grouping/location/orientation confidences are reported; low-
#     confidence placements are listed in low_confidence_placements.tsv
#   * contigs that span two reference chromosomes are reported by stage 07
#     (dotplot + contig_vs_ref.paf) — they are real rearrangements or
#     reference errors, not something to "fix" automatically
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/04_scaffold"; mkdir -p "${OUT}"; cd "${OUT}"
CONTIGS="${SDIR}/03_clean/${S}.pri.clean.fa"
need "${CONTIGS}" "${REF_PRIMARY}"
use_env "${ENV_ASM}"

# Reviewed joins to split: from config (JOIN_BREAKS, e.g. the published decisions in data/),
# otherwise the file written after reviewing stage 04b for this run.
BREAKS="${JOIN_BREAKS[$S]:-${SDIR}/04b_check_joins/breaks.tsv}"
if [[ -s "${BREAKS}" ]]; then
  log "splitting reviewed joins listed in ${BREAKS}"
  python3 "${PIPELINE_DIR}/bin/split_contigs.py" --fasta "${CONTIGS}" --breaks "${BREAKS}" \
    --out "${SDIR}/03_clean/${S}.pri.split.fa" --bed "${SDIR}/03_clean/${S}.pri.split.bed"
  CONTIGS="${SDIR}/03_clean/${S}.pri.split.fa"
  rm -rf ragtag_ref1 ragtag_ref2          # rescaffold from scratch with the split contigs
fi

# -u: add "_RagTag" suffix to placed scaffolds and keep unplaced contigs
ragtag.py scaffold "${REF_PRIMARY}" "${CONTIGS}" -o ragtag_ref1 -t "${THREADS}" \
  -u --mm2-params "${RAGTAG_MM2} -t ${THREADS}" -r -g 100 -m 1000000

if [[ -n "${REF_SECONDARY}" && -s "${REF_SECONDARY}" ]]; then
  ragtag.py scaffold "${REF_SECONDARY}" "${CONTIGS}" -o ragtag_ref2 -t "${THREADS}" \
    -u --mm2-params "${RAGTAG_MM2} -t ${THREADS}" -r -g 100 -m 1000000
  python3 "${PIPELINE_DIR}/bin/agp_concordance.py" \
    ragtag_ref1/ragtag.scaffold.agp ragtag_ref2/ragtag.scaffold.agp > join_concordance.tsv
  log "$(grep -c 'DISCORDANT' join_concordance.tsv || true) joins disagree between references (see join_concordance.tsv)"
fi

# Placements RagTag itself is unsure about (thresholds follow the RagTag docs' guidance)
awk 'NR==1 || ($2<0.5 || $3<0.5 || $4<0.75)' ragtag_ref1/ragtag.scaffold.confidence.txt \
  > low_confidence_placements.tsv

cp ragtag_ref1/ragtag.scaffold.fasta "${S}.scaffolds.fa"
cp ragtag_ref1/ragtag.scaffold.agp   "${S}.scaffolds.agp"
gfastats "${S}.scaffolds.fa" --tabular > "${S}.scaffolds.gfastats.tsv"
done_flag "${OUT}"
