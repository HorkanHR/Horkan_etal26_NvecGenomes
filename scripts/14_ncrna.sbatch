#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=3-00:00:00
# -----------------------------------------------------------------------------
# 14  Non-coding RNA annotation
#   * tRNAscan-SE 2 (eukaryotic mode, high-confidence filter)
#   * rRNA genes: Infernal cmsearch with the Rfam 5S, 5.8S, SSU and LSU (eukaryote) models
#     (the bioconda barrnap ships without its eukaryote model: "Choose from: bac arc fun")
#   * Infernal cmscan vs Rfam — optional (RFAM_CM_DIR); slow on whole genomes
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/14_ncrna"; mkdir -p "${OUT}"; cd "${OUT}"
need "${FINAL_FA}"
use_env "${ENV_ANNOT}"

seqkit grep -v -p "${P}_MT" "${FINAL_FA}" > nuclear.fa   # mt tRNAs come from MitoHiFi/MITOS
# tRNAs (skipped on a re-run if the high-confidence set already exists)
if [[ ! -s "hc/${P}.trna.out" ]]; then
  tRNAscan-SE -E -H --thread "${THREADS}" -o "${P}.trna.out" -f "${P}.trna.struct" \
    -m "${P}.trna.stats" -b "${P}.trna.bed" --detail --forceow nuclear.fa
  # high-confidence set (removes pseudogenes / low-scoring hits)
  EukHighConfidenceFilter -i "${P}.trna.out" -s "${P}.trna.struct" -o hc -p "${P}.trna" \
    || log "EukHighConfidenceFilter not available; using unfiltered tRNA set"
else
  log "tRNA set already present (hc/${P}.trna.out); skipping tRNAscan-SE"
fi

# rRNAs: Rfam covariance models, gathering thresholds; hits converted to GFF3
mkdir -p rfam_rrna
for acc in RF00001 RF00002 RF01960 RF02543; do   # 5S, 5.8S, SSU (euk), LSU (euk)
  [[ -s "rfam_rrna/${acc}.cm" ]] || curl -fsSL --retry 5 -o "rfam_rrna/${acc}.cm" "https://rfam.org/family/${acc}/cm"
done
# one model at a time: the SSU/LSU models are large and cmsearch memory grows with threads
# (32 threads on all four models together ran out of 64 GB), so they get fewer threads
: > "${P}.rrna.tblout"
for acc in RF00001 RF00002 RF01960 RF02543; do
  cpu="${THREADS}"; [[ "${acc}" == RF01960 || "${acc}" == RF02543 ]] && cpu=$(( THREADS < 8 ? THREADS : 8 ))
  [[ -s "rfam_rrna/${acc}.tblout" ]] || { cmsearch --cpu "${cpu}" --rfam --cut_ga --noali \
      --tblout "rfam_rrna/${acc}.tblout.part" -o /dev/null "rfam_rrna/${acc}.cm" nuclear.fa \
      && mv "rfam_rrna/${acc}.tblout.part" "rfam_rrna/${acc}.tblout"; }
  cat "rfam_rrna/${acc}.tblout" >> "${P}.rrna.tblout"
  log "cmsearch ${acc} done ($(grep -vc '^#' "rfam_rrna/${acc}.tblout") hits)"
done
awk 'BEGIN {OFS="\t"; print "##gff-version 3"
            n["5S_rRNA"]="5S_rRNA"; n["5_8S_rRNA"]="5_8S_rRNA"; n["SSU_rRNA_eukarya"]="18S_rRNA"; n["LSU_rRNA_eukarya"]="28S_rRNA"}
     !/^#/ && $17=="!" {s=($8<$9)?$8:$9; e=($8<$9)?$9:$8; k++
       print $1, "Rfam_cmsearch", "rRNA", s, e, $15, $10, ".", "ID=" n[$3] "_" k ";Name=" n[$3] ";rfam=" $4 ";evalue=" $16}' \
  "${P}.rrna.tblout" > "${P}.rrna.gff3"
log "rRNA genes (Rfam): $(grep -v '^#' "${P}.rrna.gff3" | grep -o 'Name=[^;]*' | sort | uniq -c | tr -s ' ' | paste -sd, -)"

if [[ -n "${RFAM_CM_DIR}" && -s "${RFAM_CM_DIR}/Rfam.cm" ]]; then
  cmscan --cpu "${THREADS}" --rfam --cut_ga --nohmmonly --fmt 2 \
    --clanin "${RFAM_CM_DIR}/Rfam.clanin" --tblout "${P}.rfam.tblout" -o /dev/null \
    "${RFAM_CM_DIR}/Rfam.cm" nuclear.fa
  # keep the best non-overlapping hit per locus
  grep -v ' = ' "${P}.rfam.tblout" > "${P}.rfam.deoverlapped.tblout" || true
fi
rm -f nuclear.fa
done_flag "${OUT}"
