#!/usr/bin/env bash
# common.sh — sourced at the top of every stage script.
# Loads config, sets strict mode, and provides small helpers.

# PIPELINE_DIR and SAMPLE are passed in by submit.sh via --export
: "${PIPELINE_DIR:?PIPELINE_DIR not set — submit stages with submit.sh}"
source "${PIPELINE_DIR}/config.sh"

set -eo pipefail   # (no -u: conda activate scripts reference unset variables)

THREADS="${SLURM_CPUS_PER_TASK:-4}"

# Print a timestamped message to the job log
log() { echo "[$(date '+%F %T')] [${SLURM_JOB_NAME:-local}] $*"; }

# Activate a conda environment by name
use_env() {
  module load conda 2>/dev/null || true
  conda activate "$1"
  log "conda env: $1"
}

# Load the container runtime and expose a `ctr` function: ctr <sif> <cmd...>
use_container() {
  module load "${CONTAINER_MODULE}" 2>/dev/null || true
  if command -v apptainer >/dev/null; then CTR_BIN=apptainer; else CTR_BIN=singularity; fi
  log "container runtime: ${CTR_BIN}"
}
ctr() { local sif="$1"; shift; "${CTR_BIN}" exec --bind "${PROJECT_DIR}","${TMPDIR:-/tmp}" "${sif}" "$@"; }

# Download any BUSCO lineage in BUSCO_LINEAGES not yet in BUSCO_DOWNLOADS (needs internet)
busco_lineages() {
  local lin
  for lin in ${BUSCO_LINEAGES}; do
    [[ -d "${BUSCO_DOWNLOADS}/lineages/${lin}" ]] && continue
    log "downloading BUSCO lineage ${lin}"
    busco --download_path "${BUSCO_DOWNLOADS}" --download "${lin}"
    [[ -d "${BUSCO_DOWNLOADS}/lineages/${lin}" ]] || { echo "ERROR: BUSCO lineage ${lin} not available" >&2; exit 1; }
  done
}

# Abort early with a clear message when an expected input is missing
# copy_augustus_config <dest>: AUGUSTUS (inside BRAKER) needs a writable config directory.
# Uses AUGUSTUS_CONFIG_PATH or a config/ next to augustus if the module provides one;
# otherwise the module is a container wrapper and the directory is copied out of its image.
# Defined here (read when the job runs, not when it is submitted).
copy_augustus_config() {
  local dest="$1" src wrap sif
  [[ -d "${dest}/species" ]] && return 0
  src="${AUGUSTUS_CONFIG_PATH:-}"
  [[ -d "${src}/species" ]] || src="$(dirname "$(readlink -f "$(command -v augustus)")")/../config"
  if [[ -d "${src}/species" ]]; then cp -r "${src}" "${dest}"; log "AUGUSTUS config from ${src}"; return 0; fi
  wrap=$(readlink -f "$(command -v braker.pl)")
  sif=$(grep -o '/[^ "'"'"'$]*\.sif' "${wrap}" | head -1)
  [[ -s "${sif}" ]] || sif=$(ls "$(dirname "${wrap}")"/../*.sif "$(dirname "${wrap}")"/*.sif 2>/dev/null | head -1)
  [[ -s "${sif}" ]] || { echo "ERROR: no AUGUSTUS config dir and no container image found for ${wrap}" >&2; return 1; }
  use_container
  "${CTR_BIN}" exec --bind "${PROJECT_DIR}","$(dirname "${dest}")" "${sif}" bash -c '
    for d in "${AUGUSTUS_CONFIG_PATH:-}" /opt/Augustus/config /usr/share/augustus/config \
             /usr/local/share/augustus/config /opt/augustus/config /root/augustus/config; do
      [[ -d "$d/species" ]] && { cp -r "$d" "$1" && echo "$d"; exit; }
    done; exit 1' _ "${dest}" > "${dest}.src" \
    || { echo "ERROR: could not copy the AUGUSTUS config out of ${sif}" >&2; return 1; }
  log "AUGUSTUS config copied from ${sif}:$(cat "${dest}.src")"
}

# setup_famdb: RepeatClassifier and RepeatMasker 4.2 read Dfam through FamDB, which the
# conda package installs without data. Fetch the Dfam root + curated-consensus partitions
# into DFAM_DIR (once) and point FamDB at them via famdb.conf. Call after use_env.
setup_famdb() {
  local f famdb tmp
  mkdir -p "${DFAM_DIR}"
  # intent: male and female jobs may run this at the same moment on a shared filesystem.
  # Each job downloads and unpacks into its own temp folder, then renames the finished file
  # into place (an atomic rename), so no job ever sees or touches a half-written file.
  tmp=$(mktemp -d "${DFAM_DIR}/.tmp.${SLURM_JOB_ID:-$$}.XXXX")
  for f in ${DFAM_FILES}; do
    [[ -s "${DFAM_DIR}/${f}" ]] && continue
    log "downloading Dfam ${f}"
    curl -fsSL --retry 5 -o "${tmp}/${f}.gz" "${DFAM_URL}/${f}.gz"
    curl -fsSL --retry 5 -o "${tmp}/${f}.gz.md5" "${DFAM_URL}/${f}.gz.md5"
    # intent: verify the download before unpacking (md5 file lists "<sum>  <name>")
    [[ "$(md5sum "${tmp}/${f}.gz" | cut -d' ' -f1)" == "$(cut -d' ' -f1 "${tmp}/${f}.gz.md5")" ]] \
      || { echo "ERROR: md5 mismatch for ${f}.gz" >&2; rm -rf "${tmp}"; return 1; }
    gunzip "${tmp}/${f}.gz"
    mv -f "${tmp}/${f}" "${DFAM_DIR}/${f}"
  done
  rm -rf "${tmp}"
  famdb=$(ls "${CONDA_PREFIX:-/nonexistent}"/share/famdb-*/famdb.py 2>/dev/null | head -1)
  [[ -n "${famdb}" ]] || famdb=$(readlink -f "$(command -v famdb.py)")
  [[ -s "${famdb}" ]] || { echo "ERROR: famdb.py not found in the repeats env" >&2; return 1; }
  # intent: write famdb.conf only if it differs, and via temp file + rename, so a job starting
  # alongside another never truncates the file while the other is reading it
  local conf want
  conf="$(dirname "${famdb}")/famdb.conf"
  want=$(printf '[famdb]\nFAMDB_DATA_DIR = %s' "${DFAM_DIR}")
  if [[ "$(cat "${conf}" 2>/dev/null)" != "${want}" ]]; then
    echo "${want}" > "${conf}.${SLURM_JOB_ID:-$$}" && mv -f "${conf}.${SLURM_JOB_ID:-$$}" "${conf}"
  fi
  local info
  info=$(python3 "${famdb}" info 2>&1) || { echo "${info}" >&2; echo "ERROR: FamDB cannot read ${DFAM_DIR}" >&2; return 1; }
  echo "${info}" | sed -n '1,6p'
  log "FamDB -> ${DFAM_DIR}"
}

need() { for f in "$@"; do [[ -s "$f" ]] || { echo "ERROR: missing input: $f" >&2; exit 1; }; done; }

# Mark a stage finished so re-runs/downstream stages can check
done_flag() { date > "$1/.done"; log "finished -> $1"; }   # non-empty: need() checks -s

# Standard per-sample paths
require_sample() {
  : "${SAMPLE:?SAMPLE not set}"
  S="${SAMPLE}"
  P="${PREFIX[$S]}"
  SDIR="${WORKDIR}/${S}"
  READS="${SDIR}/00_reads/${S}.hifi.filt.fastq.gz"
  MERYL_DB="${SDIR}/00_reads/${S}.k${KMER}.meryl"
  FINAL_FA="${SDIR}/06_final/${P}.genome.fa"
  MASKED_FA="${SDIR}/08_repeats/${P}.genome.softmasked.fa"
  mkdir -p "${SDIR}"
}

# Paths to the chosen hifiasm outputs (stage 01/02 decision)
chosen_asm() {
  local ps="${CHOSEN_PARAMSET[$S]}"
  ASM_DIR="${SDIR}/01_hifiasm/${ps}"
  ASM_PRI="${ASM_DIR}/${S}.${ps}.p_ctg.fa"
  ASM_ALT="${ASM_DIR}/${S}.${ps}.a_ctg.fa"
  ASM_HAP1="${ASM_DIR}/${S}.${ps}.hap1.fa"
  ASM_HAP2="${ASM_DIR}/${S}.${ps}.hap2.fa"
}
