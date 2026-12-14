#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=48
#SBATCH --mem=128G
#SBATCH --time=4-00:00:00
# -----------------------------------------------------------------------------
# 08  Repeat annotation and soft-masking (as in the Hydractinia paper:
#     RepeatModeler2 de novo library -> RepeatMasker), with LTR structural
#     discovery switched on. Produces the soft-masked genome used by BRAKER3,
#     a repeat GFF, a summary table and a Kimura-divergence repeat landscape.
# The mitogenome is excluded from library building.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/08_repeats"; mkdir -p "${OUT}"; cd "${OUT}"
need "${FINAL_FA}"
use_env "${ENV_REPEATS}"
setup_famdb   # Dfam data for RepeatClassifier/RepeatMasker (see common.sh)

# 1. de novo library (nuclear sequence only)
# If an earlier run finished discovery but not classification, its RM_* folder holds
# consensi.fa + families.stk: classify those instead of repeating the ~12 h search.
seqkit grep -v -p "${P}_MT" "${FINAL_FA}" > nuclear.fa
if [[ ! -s "${P}-families.fa" ]]; then
  RMDIR=$(ls -td RM_*/ 2>/dev/null | while read -r d; do
            [[ -s "${d}consensi.fa" && -s "${d}families.stk" ]] && { echo "${d%/}"; break; }; done || true)
  if [[ -z "${RMDIR}" ]]; then
    BuildDatabase -name "${P}" nuclear.fa
    RepeatModeler -database "${P}" -threads "${THREADS}" -LTRStruct > repeatmodeler.log 2>&1
  else
    log "reusing unclassified library in ${RMDIR}; running RepeatClassifier"
    ( cd "${RMDIR}" && RepeatClassifier -threads "${THREADS}" \
        -consensi consensi.fa -stockholm families.stk ) > repeatclassifier.log 2>&1
    cp "${RMDIR}/consensi.fa.classified" "${P}-families.fa"
    cp "${RMDIR}/families-classified.stk" "${P}-families.stk"
  fi
fi
need "${P}-families.fa"
log "repeat library: $(grep -c '^>' "${P}-families.fa") families," \
    "$(grep -c '#Unknown' "${P}-families.fa" || true) unclassified"

# 2. mask the whole genome (incl. MT, harmless) with the custom library
RepeatMasker -pa $(( THREADS / 4 )) -e rmblast -lib "${P}-families.fa" \
  -xsmall -gff -a -dir rm "${FINAL_FA}"
G=$(basename "${FINAL_FA}")
cp "rm/${G}.masked" "${MASKED_FA}"
cp "rm/${G}.out.gff" "${P}.repeats.gff"
cp "rm/${G}.tbl"     "${P}.repeats.summary.tbl"

# 3. repeat landscape (divergence from consensus)
RM_UTIL=$(dirname "$(readlink -f "$(command -v RepeatMasker)")")/util
perl "${RM_UTIL}/calcDivergenceFromAlign.pl" -s "${P}.divsum" "rm/${G}.align"
perl "${RM_UTIL}/createRepeatLandscape.pl" -div "${P}.divsum" \
  -g "$(awk '{s+=$2} END{print s}' "${FINAL_FA}.fai")" > "${P}.repeat_landscape.html"

grep -E "bases masked|^Total interspersed" "${P}.repeats.summary.tbl" || true
rm -f nuclear.fa
done_flag "${OUT}"
