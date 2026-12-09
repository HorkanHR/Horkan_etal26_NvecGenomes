#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=1-00:00:00
# -----------------------------------------------------------------------------
# 04b  Test contigs that switch between reference chromosomes (optional check
#      between phase 2 and phase 3). Submit with:  ./submit.sh 04b <sample>
#   1. Find switch points from the stage 04 RagTag alignment
#   2. Map this sample's HiFi reads AND the other sex's reads to this sample's
#      clean primary contigs; score depth, spanning and clipped reads per join
#   3. Align this sample's hap1/hap2 and the other sex's pri/hap1/hap2 to the
#      reference and report whether they carry a join between the same two
#      chromosomes
# Output: 04b_check_joins/joins_report.tsv  (+ join_depth_profiles.tsv, 1 kb bins)
# The BAMs are kept for IGV inspection of the junctions.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
O="${OTHER_SEX[$S]}"; ODIR="${WORKDIR}/${O}"
OUT="${SDIR}/04b_check_joins"; mkdir -p "${OUT}"; cd "${OUT}"
ASM="${SDIR}/03_clean/${S}.pri.clean.fa"
PAF="${SDIR}/04_scaffold/ragtag_ref1/ragtag.scaffold.asm.paf"
OREADS="${ODIR}/00_reads/${O}.hifi.filt.fastq.gz"
need "${ASM}" "${PAF}" "${READS}" "${OREADS}" "${REF_PRIMARY}"
use_env "${ENV_ASM}"
CJ="python3 ${PIPELINE_DIR}/bin/check_joins.py"

# ---- 1. Switch points ----------------------------------------------------------
${CJ} find --paf "${PAF}" --out joins.tsv
n=$(( $(wc -l < joins.tsv) - 1 ))
log "contigs switching reference chromosome: ${n}"
column -t joins.tsv
if (( n == 0 )); then done_flag "${OUT}"; exit 0; fi

# ---- 2. Reads from both sexes onto this sample's primary contigs ----------------
for lab in "${S}" "${O}"; do
  r="${READS}"; [[ "${lab}" == "${O}" ]] && r="${OREADS}"
  if [[ ! -s "${lab}_reads.bam.bai" ]]; then
    log "mapping ${lab} reads"
    minimap2 -ax map-hifi -t "${THREADS}" "${ASM}" "${r}" \
      | samtools sort -@ 8 -m 3G -o "${lab}_reads.bam"
    samtools index "${lab}_reads.bam"
  fi
done

# ---- 3. Do other assemblies carry the same chromosome pair joined? -------------
OTHER=()
for spec in "${S}_hap1=${SDIR}/03_clean/${S}.hap1.clean.fa" "${S}_hap2=${SDIR}/03_clean/${S}.hap2.clean.fa" \
            "${O}_pri=${ODIR}/03_clean/${O}.pri.clean.fa" "${O}_hap1=${ODIR}/03_clean/${O}.hap1.clean.fa" \
            "${O}_hap2=${ODIR}/03_clean/${O}.hap2.clean.fa"; do
  lab="${spec%%=*}"; fa="${spec#*=}"
  [[ -s "${fa}" ]] || { log "skip ${lab}: ${fa} missing"; continue; }
  [[ -s "asm_${lab}.paf" ]] || minimap2 -x asm10 --secondary=no -t "${THREADS}" "${REF_PRIMARY}" "${fa}" > "asm_${lab}.paf"
  ${CJ} find --paf "asm_${lab}.paf" --out "joins_${lab}.tsv"
  OTHER+=("${lab}=joins_${lab}.tsv")
done

# ---- 4. Score the evidence -------------------------------------------------------
${CJ} evidence --joins joins.tsv --bams "${S}_reads.bam" "${O}_reads.bam" --labels "${S}" "${O}" \
  --other-joins "${OTHER[@]}" --out joins_report.tsv --profile join_depth_profiles.tsv
log "summary (full table: ${OUT}/joins_report.tsv)"
cut -f1,3,4,7,$(head -1 joins_report.tsv | tr '\t' '\n' | grep -nE "_(flank_depth|spanning|verdict)$|^same_join_in_" | cut -d: -f1 | paste -sd, -) \
  joins_report.tsv | column -t -s $'\t'
done_flag "${OUT}"
