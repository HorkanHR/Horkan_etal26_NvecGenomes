#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# report_versions.sh — write the exact software versions used, for the Methods.
#   PIPELINE_DIR=$PWD bash scripts/report_versions.sh      (run in an interactive session)
# Output: ${PROJECT_DIR}/software_versions.tsv  (environment, package, version)
# Lightweight: only queries conda and environment modules, runs no analysis.
# -----------------------------------------------------------------------------
set -eo pipefail
: "${PIPELINE_DIR:=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "${PIPELINE_DIR}/config.sh"
module load conda 2>/dev/null || true
OUT="${PROJECT_DIR}/software_versions.tsv"
TOOLS='^(hifiasm|ragtag|minimap2|meryl|merqury|genomescope2|hifiadapterfilt|seqkit|nanoplot|samtools|bedtools|gfastats|busco|compleasm|miniprot|quast|mosdepth|inspector|tidk|multiqc|purge_dups|repeatmodeler|repeatmasker|liftoff|agat|gffread|helixer|braker|trnascan-se|barrnap|infernal|interproscan|eggnog-mapper|diamond|omark|syri|plotsr)$'
{
  printf "environment\tpackage\tversion\n"
  for env in "${ENV_ASM}" "${ENV_QC}" "${ENV_BUSCO}" "${ENV_REPEATS}" "${ENV_ANNOT}" "${ENV_FUNC}"; do
    conda list -n "${env}" 2>/dev/null | awk -v e="${env}" -v re="${TOOLS}" 'tolower($1) ~ re {print e"\t"$1"\t"$2}'
  done
  for m in "${FCS_GX_MODULE:-}" "${FCS_ADAPTOR_MODULE:-}"; do
    [[ -n "$m" ]] && printf "module\t%s\t%s\n" "${m%%/*}" "${m#*/}"
  done
} > "${OUT}"
column -t -s $'\t' "${OUT}"
echo "written: ${OUT}"
