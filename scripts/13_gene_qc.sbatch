#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=0-12:00:00
# -----------------------------------------------------------------------------
# 13  Gene-set QC
#   * BUSCO protein mode (longest isoform per gene), each lineage
#   * OMArk: proteome completeness AND consistency (flags contaminant,
#     fragmented and lineage-inconsistent proteins — BUSCO cannot see these)
#   * AGAT structural statistics (from stage 12) + summary table
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/13_gene_qc"; mkdir -p "${OUT}"/{busco,omark}; cd "${OUT}"
PROT="${SDIR}/12_genes/${P}.proteins.longest_isoform.fa"
need "${PROT}"

use_env "${ENV_BUSCO}"
busco_lineages
for lin in ${BUSCO_LINEAGES}; do
  # keep a finished run if it is newer than the proteome (a rerun costs ~1 h per lineage)
  sum=$(ls busco/"${lin}"/short_summary.specific.*.txt 2>/dev/null | head -1 || true)
  [[ -n "${sum}" && "${sum}" -nt "${PROT}" ]] && { log "BUSCO ${lin}: kept existing result"; continue; }
  busco -i "${PROT}" -m proteins -l "${lin}" -c "${THREADS}" -o "${lin}" \
        --out_path busco --offline --download_path "${BUSCO_DOWNLOADS}" -f
done

if [[ -s "${OMARK_DB}" ]]; then
  # OMArk 0.5.0 in a pinned env (envs/nvec_omark.yml): OMArk < 0.5 finds zero conserved HOGs
  # in the current OMA LUCA.h5 (ZeroDivisionError in organize_results, at every rank).
  # Nothing is shared between the male and female jobs: each builds its own env and its own
  # ete3 NCBI taxonomy in this stage folder (file locks on the shared project filesystem do not hold across
  # nodes; two jobs writing one env broke pandas, and one taxa.sqlite gave "disk I/O error").
  # Any failure in this block leaves gene QC with BUSCO only.
  module load conda 2>/dev/null || true
  OM_ENV="${OUT}/omark_env"; ETE_DB="${OUT}/omark_ete/taxa.sqlite"; mkdir -p "${OUT}/omark_ete"
  env_ok() { [[ -x "${OM_ENV}/bin/omark" ]] && \
             "${OM_ENV}/bin/python" -c "import pandas, omamer.database, omark; pandas.DataFrame()" >/dev/null 2>&1; }
  : > omark_env.log
  for try in 1 2 3; do
    env_ok && break
    log "building OMArk env ${OM_ENV} (try ${try})"; rm -rf "${OM_ENV}"
    # own package cache too: the shared ~/.conda/pkgs is written by both jobs at once
    CONDA_PKGS_DIRS="${OUT}/omark_pkgs" PIP_CACHE_DIR="${OUT}/omark_pkgs/pip" \
      conda env create -q -p "${OM_ENV}" -f "${PIPELINE_DIR}/envs/nvec_omark.yml" >> omark_env.log 2>&1 \
      || { log "conda env create failed (try ${try}): $(grep -m1 -iE 'error|failed' omark_env.log | tail -1)"; sleep 60; }
  done
  ete_ok() { "${OM_ENV}/bin/python" -c "from ete3 import NCBITaxa; import sys; sys.exit(0 if 6073 in NCBITaxa(dbfile='${ETE_DB}').get_lineage(${TAXID}) else 1)" >> omark_ete/build.log 2>&1; }
  if ! env_ok; then
    log "WARNING: OMArk env could not be built (see omark_env.log); gene QC continues with BUSCO only"
  elif ! { ete_ok || { rm -f "${ETE_DB}"*; ete_ok; }; }; then          # the first call builds it
    log "WARNING: ete3 taxonomy database failed (see omark_ete/build.log); gene QC continues with BUSCO only"
  else
    rm -rf omark; mkdir -p omark
    # OMAmer from nvec_annot (it has worked there every time); OMArk from the new env
    if conda run -n "${ENV_ANNOT}" omamer search --db "${OMARK_DB}" --query "${PROT}" --out "omark/${P}.omamer" --nthreads "${THREADS}" > omark/omamer.log 2>&1 \
       && "${OM_ENV}/bin/omark" -f "omark/${P}.omamer" -d "${OMARK_DB}" -o omark -t "${TAXID}" -e "${ETE_DB}" > omark/omark.log 2>&1; then
      log "OMArk finished: $(grep -m1 '^#The selected clade' "omark/${P}.sum") | $(grep -m1 '^S:.*%' "omark/${P}.sum")"
    else
      log "WARNING: OMAmer/OMArk failed (see omark/omamer.log, omark/omark.log); gene QC continues with BUSCO only"
    fi
  fi
else
  log "OMArk database not found (${OMARK_DB}); skipping"
fi

python3 "${PIPELINE_DIR}/bin/qc_summary.py" genes --sample "${S}" --prefix "${P}" \
  --workdir "${SDIR}" --out gene_qc_summary.tsv
column -t -s $'\t' gene_qc_summary.tsv
done_flag "${OUT}"
