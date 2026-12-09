#!/usr/bin/env bash
# =============================================================================
# submit.sh — run this on the cluster login node to submit stages (nothing is submitted automatically).
#
#   ./submit.sh <stage|phase> <sample> [--after JOBID[:JOBID...]] [--dry-run]
#
# Stages: 00 01 02 03 04 04b 05 06 07 07b 08 09 10 11 12 13 14 15 16
#   (04b = optional check of contigs that switch reference chromosome;
#    07b = classify sequence beyond the haploid size: allelic duplicate vs hemizygous)
# Phases (submit chains with afterok dependencies):
#   phase1  = 00 -> 01 (every hifiasm param set) -> 02          [then pick CHOSEN_PARAMSET]
#   phase2  = 03 -> 04                                          [run for BOTH sexes]
#   phase3  = 05 -> 06 -> 07 -> 07b                             [after phase2 of both sexes]
#   phase4  = 08 -> {09,10,11} -> 12 -> {13,14,15}              [annotation]
#   compare = 16  (sample argument ignored; uses both sexes)
#   setup   = one-off downloads:  ./submit.sh setup refs   (before phase 2)
#                                 ./submit.sh setup annot  (before phase 4)
#
# Every job is named <JOB_PREFIX>_<stage>_<sample>; JOB_PREFIX is set in config.sh.
# =============================================================================
set -euo pipefail
PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${PIPELINE_DIR}/config.sh"

usage() { sed -n '3,20p' "$0"; exit 1; }
[[ $# -ge 2 ]] || usage
TARGET="$1"; SAMPLE="$2"; shift 2
AFTER=""; DRY=false
while [[ $# -gt 0 ]]; do
  case "$1" in
    --after) AFTER="$2"; shift 2 ;;
    --dry-run) DRY=true; shift ;;
    *) usage ;;
  esac
done
if [[ "$TARGET" != compare && "$TARGET" != setup && -z "${PREFIX[$SAMPLE]:-}" ]]; then
  echo "Unknown sample '$SAMPLE' (expected: ${SAMPLES[*]})"; exit 1
fi
mkdir -p "${LOGDIR}"

# submit_one <stage-number> <dependency-ids> [extra exports] -> echoes job id
submit_one() {
  local st="$1" dep="$2" extra="${3:-}"
  local script; script=$(ls "${PIPELINE_DIR}"/scripts/${SCRIPT_NAME:-${st}_*}.sbatch)
  local tag="${st}${extra:+_${extra##*=}}"
  local name="${JOB_PREFIX:-${USER}}_${tag}_${SAMPLE}"
  local args=(--parsable --job-name="${name}"
              --output="${LOGDIR}/${name}_%j.out" --error="${LOGDIR}/${name}_%j.err"
              --export="ALL,PIPELINE_DIR=${PIPELINE_DIR},SAMPLE=${SAMPLE}${extra:+,${extra}}")
  # if an upstream job fails, cancel this one instead of leaving it pending forever
  [[ -n "$dep" ]] && args+=(--dependency="afterok:${dep}" --kill-on-invalid-dep=yes)
  [[ -n "${MAIL_USER:-}" ]] && args+=(--mail-user="${MAIL_USER}" --mail-type="${MAIL_TYPE:-END,FAIL}")
  if $DRY; then echo "sbatch ${args[*]} ${script}" >&2; echo "DRY${st}"; return; fi
  local id; id=$(sbatch "${args[@]}" "${script}")
  echo "submitted ${name} -> ${id}${dep:+ (after ${dep})}" >&2
  echo "${id}"
}

case "$TARGET" in
  phase1)
    # Re-running phase1 skips any stage that already finished (.done flag),
    # so after a failure only the failed pieces are resubmitted.
    SW="${WORKDIR}/${SAMPLE}"
    isdone() { [[ -e "$1/.done" ]] && echo "skip (already done): $1" >&2; }
    j0=""; isdone "${SW}/00_reads" || j0=$(submit_one 00 "$AFTER")
    jd=""; isdone "${SW}/01_hifiasm/default" || jd=$(submit_one 01 "${j0:-$AFTER}" "PARAMSET=default")
    ids="$jd"
    for ps in "${!HIFIASM_PARAMSETS[@]}"; do
      [[ "$ps" == default ]] && continue
      isdone "${SW}/01_hifiasm/${ps}" && continue
      ids+="${ids:+:}$(submit_one 01 "${jd:-${j0:-$AFTER}}" "PARAMSET=${ps}")"   # reuse default's overlaps
    done
    submit_one 02 "${ids:-$AFTER}" >/dev/null ;;
  phase2)
    j3=$(submit_one 03 "$AFTER"); submit_one 04 "$j3" >/dev/null ;;
  phase3)
    j5=$(submit_one 05 "$AFTER"); j6=$(submit_one 06 "$j5"); j7=$(submit_one 07 "$j6")
    submit_one 07b "$j7" >/dev/null ;;
  phase4)
    j8=$(submit_one 08 "$AFTER")
    deps="$(submit_one 09 "$j8"):$(submit_one 10 "$j8")"
    [[ "${RUN_HELIXER}" == true ]] && deps+=":$(submit_one 11 "$j8")"
    j12=$(submit_one 12 "$deps")
    for st in 13 14 15; do submit_one "$st" "$j12" >/dev/null; done ;;
  04b|07b)
    submit_one "$TARGET" "$AFTER" >/dev/null ;;
  setup)
    [[ "$SAMPLE" == refs || "$SAMPLE" == annot ]] || { echo "setup expects 'refs' or 'annot'"; exit 1; }
    SCRIPT_NAME="setup_${SAMPLE}" submit_one setup "$AFTER" >/dev/null ;;
  compare)
    SAMPLE=both; submit_one 16 "$AFTER" >/dev/null ;;
  [0-9][0-9])
    if [[ "$TARGET" == 01 ]]; then
      echo "Stage 01 needs a param set: submitting all of them"
      jd=$(submit_one 01 "$AFTER" "PARAMSET=default")
      for ps in "${!HIFIASM_PARAMSETS[@]}"; do
        [[ "$ps" == default ]] || submit_one 01 "$jd" "PARAMSET=${ps}" >/dev/null
      done
    else
      submit_one "$TARGET" "$AFTER" >/dev/null
    fi ;;
  *) usage ;;
esac
