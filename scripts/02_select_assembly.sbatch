#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=0-12:00:00
# -----------------------------------------------------------------------------
# 02  Compare hifiasm parameter sets so you can choose one (human checkpoint)
# For each param set: contiguity (gfastats), gene-space completeness and
# duplication (compleasm, metazoa), k-mer QV / completeness (Merqury) for the
# primary alone and for the hap1+hap2 pair.
# Output: 02_selection/paramset_comparison.tsv
# Choose the set with the best contiguity WITHOUT raised BUSCO duplication or
# lost k-mer completeness, then set CHOSEN_PARAMSET in config.sh.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/02_selection"; mkdir -p "${OUT}"; cd "${OUT}"
need "${MERYL_DB}/merylIndex"

for ps in "${!HIFIASM_PARAMSETS[@]}"; do
  A="${SDIR}/01_hifiasm/${ps}/${S}.${ps}"
  [[ -s "${A}.p_ctg.fa" ]] || { log "skip ${ps}: no assembly"; continue; }
  mkdir -p "${ps}"

  use_env "${ENV_BUSCO}"
  [[ -s "${ps}/compleasm/summary.txt" ]] || \
    compleasm run -a "${A}.p_ctg.fa" -o "${ps}/compleasm" -l metazoa -t "${THREADS}" -L "${COMPLEASM_LIB}"

  use_env "${ENV_QC}"
  # Merqury writes into the cwd, so run each comparison in its own folder
  ( mkdir -p "${ps}/merqury_pri" && cd "${ps}/merqury_pri" && \
    { [[ -s pri.qv ]] || merqury.sh "${MERYL_DB}" "${A}.p_ctg.fa" pri; } )
  # hap1/hap2 do not exist for -l 0 runs
  if [[ -s "${A}.hap1.fa" && -s "${A}.hap2.fa" ]]; then
    ( mkdir -p "${ps}/merqury_hap" && cd "${ps}/merqury_hap" && \
      { [[ -s hap.qv ]] || merqury.sh "${MERYL_DB}" "${A}.hap1.fa" "${A}.hap2.fa" hap; } )
  fi
done

use_env "${ENV_QC}"
python3 "${PIPELINE_DIR}/bin/qc_summary.py" selection \
  --sample "${S}" --workdir "${SDIR}" --out paramset_comparison.tsv
column -t -s $'\t' paramset_comparison.tsv
log "Now set CHOSEN_PARAMSET[${S}] in config.sh, then run: ./submit.sh phase2 ${S}"
done_flag "${OUT}"
