#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=0-12:00:00
# -----------------------------------------------------------------------------
# 07b  What is the sequence beyond the haploid genome size? (runs after stage 07)
# Every 10 kb window of the final assembly is classified as
#   both_haplotypes / hemizygous (one haplotype only) / allelic_duplicate (a second,
#   divergent copy of a locus already in the assembly) / repeat_multicopy / unresolved
# and flagged if absent from the reference or from the other sex.
#   * hemizygous + absent from the other sex  -> sex-specific candidates
#   * allelic_duplicate                       -> candidates to move to the alternate set
# Uses stage 07's read mapping (mosdepth) and reference alignment.
# Output: 07b_extra/summary.tsv, windows.tsv.gz, one BED per class
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
O="${OTHER_SEX[$S]}"; OP="${PREFIX[$O]}"
OUT="${SDIR}/07b_extra"; mkdir -p "${OUT}"; cd "${OUT}"
REFPAF="${SDIR}/07_qc/synteny/vs_ref1.paf"
DEPTH="${SDIR}/07_qc/mapping/${P}.regions.bed.gz"
H1="${SDIR}/03_clean/${S}.hap1.clean.fa"; H2="${SDIR}/03_clean/${S}.hap2.clean.fa"
OFA="${WORKDIR}/${O}/06_final/${OP}.genome.fa"
need "${FINAL_FA}" "${REFPAF}" "${H1}" "${H2}"
use_env "${ENV_ASM}"
samtools faidx "${FINAL_FA}"

# self-alignment: -D drops each sequence's alignment to itself; -P keeps all chains
[[ -s self.paf ]] || minimap2 -x asm20 -D -P -t "${THREADS}" "${FINAL_FA}" "${FINAL_FA}" > self.paf
# this individual's haplotypes and the other sex, aligned onto this assembly
[[ -s hap1.paf ]] || minimap2 -x asm10 --secondary=no -t "${THREADS}" "${FINAL_FA}" "${H1}" > hap1.paf
[[ -s hap2.paf ]] || minimap2 -x asm10 --secondary=no -t "${THREADS}" "${FINAL_FA}" "${H2}" > hap2.paf
OTHER_ARG=()
if [[ -s "${OFA}" ]]; then
  if [[ ! -s other_sex.paf ]]; then
    cat "${OFA}" "${WORKDIR}/${O}/03_clean/${O}.hap1.clean.fa" "${WORKDIR}/${O}/03_clean/${O}.hap2.clean.fa" > other_all.fa
    minimap2 -x asm20 --secondary=no -t "${THREADS}" "${FINAL_FA}" other_all.fa > other_sex.paf
    rm -f other_all.fa
  fi
  OTHER_ARG=(--other-paf other_sex.paf)
else
  log "other sex final assembly not found (${OFA}); skipping the other-sex flag"
fi

python3 "${PIPELINE_DIR}/bin/classify_extra.py" --fai "${FINAL_FA}.fai" \
  --ref-paf "${REFPAF}" --self-paf self.paf --hap1-paf hap1.paf --hap2-paf hap2.paf "${OTHER_ARG[@]}" \
  --depth "${DEPTH}" --chrom-prefix "${P}_chr" --outdir . | column -t -s $'\t'
done_flag "${OUT}"
