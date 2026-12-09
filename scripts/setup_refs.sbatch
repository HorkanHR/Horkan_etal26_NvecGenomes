#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=0-12:00:00
# -----------------------------------------------------------------------------
# setup  One-off downloads needed before phase 2 (stage 03 contig clean-up).
# Submit with:  ./submit.sh setup refs
# Every step is skipped if its output already exists, so it is safe to re-run.
#   1. Mito reference (FASTA + GenBank) for MitoHiFi
#   2. MitoHiFi container
#   3. NCBI FCS-adaptor (run_fcsadaptor.sh + fcs-adaptor.sif)
# The FCS-GX database is NOT downloaded: config.sh points at the shared
# Scientific Data copy, and GX itself comes from the cerebro fcs-gx module.
# BRAKER3/Helixer containers are pulled later, before annotation.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
use_env "${ENV_ASM}"            # provides curl
use_container

# Container builds unpack several GB of temporary files. Do that on /scratch
# (or the node's local /tmp), never on the projects drive, and clean up after.
for d in "/scratch/${USER}" "${TMPDIR:-/tmp}"; do
  if mkdir -p "$d" 2>/dev/null && [[ -w "$d" ]]; then BUILD_TMP="$d/${JOB_PREFIX:-${USER}}_apptainer_$$"; break; fi
done
mkdir -p "${BUILD_TMP}"; trap 'rm -rf "${BUILD_TMP}"' EXIT
export APPTAINER_CACHEDIR="${BUILD_TMP}/cache" APPTAINER_TMPDIR="${BUILD_TMP}/tmp"
export SINGULARITY_CACHEDIR="${APPTAINER_CACHEDIR}" SINGULARITY_TMPDIR="${APPTAINER_TMPDIR}"
mkdir -p "${APPTAINER_CACHEDIR}" "${APPTAINER_TMPDIR}" "${REFDIR}/mito" "${REFDIR}/containers" "${FCS_SIF_DIR}"
log "container build space: ${BUILD_TMP} ($(df -h "${BUILD_TMP}" | awk 'NR==2{print $4}') free)"

# Fail fast with a clear message if this node cannot reach the internet
curl -sSf --max-time 30 -o /dev/null https://ftp.ncbi.nlm.nih.gov/ || {
  echo "ERROR: no internet access from $(hostname). Run this script from an sinteractive session instead:" >&2
  echo "  PIPELINE_DIR=\$PWD bash scripts/setup_refs.sbatch" >&2; exit 1; }

# ---- 1. Mito reference ------------------------------------------------------------
EF="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${MITO_REF_ACC}"
[[ -s "${MITO_REF_FA}" ]] || curl -sSfL "${EF}&rettype=fasta&retmode=text"       -o "${MITO_REF_FA}"
[[ -s "${MITO_REF_GB}" ]] || curl -sSfL "${EF}&rettype=gbwithparts&retmode=text" -o "${MITO_REF_GB}"
need "${MITO_REF_FA}" "${MITO_REF_GB}"

# ---- 2. MitoHiFi container --------------------------------------------------------
# Build into the scratch space, then move only the finished .sif to the project.
if [[ ! -s "${MITOHIFI_SIF}" ]]; then
  log "pulling MitoHiFi"
  "${CTR_BIN}" pull "${BUILD_TMP}/mitohifi.sif" docker://ghcr.io/marcelauliano/mitohifi:master
  mv "${BUILD_TMP}/mitohifi.sif" "${MITOHIFI_SIF}"
fi
need "${MITOHIFI_SIF}"

# ---- 3. NCBI FCS-adaptor ----------------------------------------------------------
cd "${FCS_SIF_DIR}"
[[ -s run_fcsadaptor.sh ]] || curl -sSfLO "https://github.com/ncbi/fcs/raw/main/dist/run_fcsadaptor.sh"
chmod +x run_fcsadaptor.sh
if [[ ! -s fcs-adaptor.sif ]]; then
  curl -sSfL "https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/FCS/releases/latest/fcs-adaptor.sif" -o fcs-adaptor.sif.part
  mv fcs-adaptor.sif.part fcs-adaptor.sif
fi

# ---- Check the shared GX database and module are usable --------------------------
need "${FCS_GX_DB}/all.gxi" "${FCS_GX_DB}/all.gxs"
module load "${FCS_GX_MODULE}" && command -v run_gx >/dev/null && command -v gx >/dev/null \
  || { echo "ERROR: module ${FCS_GX_MODULE} did not provide run_gx/gx" >&2; exit 1; }
log "setup complete: $(ls -lh "${MITOHIFI_SIF}" "${FCS_SIF_DIR}/fcs-adaptor.sif" | awk '{print $5, $NF}' | tr '\n' ' ')"
