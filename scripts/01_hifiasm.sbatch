#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=64
#SBATCH --mem=500G
#SBATCH --time=4-00:00:00
# -----------------------------------------------------------------------------
# 01  hifiasm contig assembly (HiFi only — no Hi-C, no trio)
# Two output modes from the same overlaps:
#   * default mode -> bp.hap1 / bp.hap2 : two pseudo-haplotype assemblies
#   * --primary    -> p_ctg (primary) + a_ctg (alternate haplotigs)
# Both are kept: the primary goes on to scaffolding; hap1/hap2 and a_ctg are
# retained because a sex-linked region, if present, may only resolve there.
# PARAMSET selects extra args from HIFIASM_PARAMSETS (config.sh); non-default
# sets reuse the error-corrected reads/overlaps (*.bin) from the default run.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
: "${PARAMSET:=default}"
EXTRA="${HIFIASM_PARAMSETS[$PARAMSET]}"
OUT="${SDIR}/01_hifiasm/${PARAMSET}"; mkdir -p "${OUT}"; cd "${OUT}"
need "${READS}"
use_env "${ENV_ASM}"
PFX="${S}.${PARAMSET}"

# Reuse expensive overlap files from the default run
if [[ "${PARAMSET}" != default ]]; then
  for b in "${SDIR}"/01_hifiasm/default/${S}.default.*.bin; do
    ln -sf "$b" "${PFX}.${b##*/${S}.default.}"
  done
fi

COMMON=(-t "${THREADS}" --telo-m "${TELO_MOTIF_REV}" ${HIFIASM_HOM_COV} ${EXTRA})
log "hifiasm ${COMMON[*]}"
# Skip a mode whose output already exists (lets a failed job be resubmitted cheaply)
[[ -s "${PFX}.bp.p_ctg.gfa" ]] || hifiasm -o "${PFX}" "${COMMON[@]}" "${READS}"           2> "${PFX}.hifiasm.log"
[[ -s "${PFX}.p_ctg.gfa"    ]] || hifiasm -o "${PFX}" "${COMMON[@]}" --primary "${READS}" 2> "${PFX}.hifiasm.primary.log"

# GFA -> FASTA. hap1/hap2 are only produced when purging is on: with -l 0
# hifiasm writes bp.p_ctg + bp.a_ctg instead, so those are optional here.
gfa2fa() { awk '/^S/{print ">"$2; print $3}' "$1" | seqkit seq -w 80 > "$2"; }
gfa2fa "${PFX}.p_ctg.gfa" "${PFX}.p_ctg.fa"
gfa2fa "${PFX}.a_ctg.gfa" "${PFX}.a_ctg.fa"
rm -f "${PFX}.hap1.fa" "${PFX}.hap2.fa"          # clear empty leftovers from a failed run
for h in hap1 hap2; do
  if [[ -s "${PFX}.bp.${h}.p_ctg.gfa" ]]; then gfa2fa "${PFX}.bp.${h}.p_ctg.gfa" "${PFX}.${h}.fa"
  else log "no ${h} output for ${PARAMSET} (expected with -l 0)"; fi
done

for fa in "${PFX}".{p_ctg,a_ctg,hap1,hap2}.fa; do
  if [[ -s "$fa" ]]; then gfastats "$fa" --threads "${THREADS}" --tabular > "${fa%.fa}.gfastats.tsv"; fi
done
done_flag "${OUT}"
