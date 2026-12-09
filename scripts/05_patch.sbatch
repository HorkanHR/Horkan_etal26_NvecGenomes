#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=1-00:00:00
# -----------------------------------------------------------------------------
# 05  Gap patching (needs stage 03 finished for BOTH sexes)
#   round 1: fill gaps with this individual's own alternate contigs
#   round 2: fill remaining gaps with the OTHER sex's primary contigs
# --fill-only (default) only closes existing gaps; it never makes new joins.
#
# Provenance: every inserted base is written to a BED file in final coordinates
# (patched_from_self.bed, patched_from_<other>.bed), read exactly from RagTag's own
# AGPs by bin/patch_provenance.py (column 4 = source contig:range). Stage 06 carries
# these through renaming. This matters for sex-determination work:
# sequence borrowed from the other sex must be masked/flagged before any
# male-vs-female comparison. The unpatched scaffolds are kept as well.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OTHER="${OTHER_SEX[$S]}"
OUT="${SDIR}/05_patch"; mkdir -p "${OUT}"; cd "${OUT}"
need "${SDIR}/04_scaffold/${S}.scaffolds.fa"
use_env "${ENV_ASM}"

FILL=(); [[ "${PATCH_FILL_ONLY}" == true ]] && FILL=(--fill-only)

CUR="${SDIR}/04_scaffold/${S}.scaffolds.fa"
cp "${CUR}" "${S}.unpatched.fa"
# RagTag reuses alignment files it finds; clear any left by an interrupted run
rm -rf patch_self "patch_${OTHER}"

if [[ "${PATCH_WITH_OWN_HAPLOTIGS}" == true ]]; then
  ragtag.py patch "${CUR}" "${SDIR}/03_clean/${S}.alt.clean.fa" -o patch_self \
    -t "${THREADS}" "${FILL[@]}" --aligner minimap2 --mm2-params "-x asm5 -t ${THREADS}"
  CUR="patch_self/ragtag.patch.fasta"
fi

if [[ "${PATCH_WITH_OTHER_SEX}" == true ]]; then
  QRY="${WORKDIR}/${OTHER}/03_clean/${OTHER}.pri.clean.fa"
  SPLIT="${WORKDIR}/${OTHER}/03_clean/${OTHER}.pri.split.fa"     # reviewed misjoins removed (04b)
  [[ -s "${SPLIT}" ]] && QRY="${SPLIT}"
  need "${QRY}"
  ragtag.py patch "${CUR}" "${QRY}" -o "patch_${OTHER}" \
    -t "${THREADS}" "${FILL[@]}" --aligner minimap2 --mm2-params "${RAGTAG_MM2} -t ${THREADS}"
  PRE_OTHER="${CUR}"
  CUR="patch_${OTHER}/ragtag.patch.fasta"
fi

cp "${CUR}" "${S}.patched.fa"

# Provenance BEDs, all in final (patched) coordinates, read from RagTag's AGPs
PROV=(); [[ -d patch_self ]] && PROV+=(--self-dir patch_self)
[[ -n "${PRE_OTHER:-}" ]] && PROV+=(--other-dir "patch_${OTHER}" --other-label "${OTHER}")
rm -f patched_all.bed patched_from_*.bed
python3 "${PIPELINE_DIR}/bin/patch_provenance.py" "${PROV[@]}" --outdir .
for f in patched_from_*.bed; do
  log "$f: $(wc -l < "$f") inserts, $(awk '{s+=$3-$2}END{print s+0}' "$f") bp"
done
gfastats "${S}.unpatched.fa" --tabular > unpatched.gfastats.tsv
gfastats "${S}.patched.fa"   --tabular > patched.gfastats.tsv
done_flag "${OUT}"
