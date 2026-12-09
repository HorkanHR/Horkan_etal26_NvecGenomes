#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=48
#SBATCH --mem=520G
#SBATCH --time=1-00:00:00
# -----------------------------------------------------------------------------
# 03  Contig clean-up (chosen hifiasm param set)
#   1. Mitogenome: MitoHiFi (from contigs, falling back to reads); remove
#      mitochondrial contigs from the nuclear sets
#   2. NCBI FCS-adaptor + FCS-GX foreign-contamination screen (all four contig
#      sets screened together in one pass — hifiasm IDs are already distinct:
#      ptg/atg/h1tg/h2tg)
#   3. Optional purge_dups on the primary (off by default, see config)
# Nothing is silently discarded: every removed sequence goes to 03_clean/removed/
# Memory: FCS-GX holds its ~470 GB database in RAM.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample; chosen_asm
OUT="${SDIR}/03_clean"; mkdir -p "${OUT}"/{removed,mito,fcs}; cd "${OUT}"
need "${ASM_PRI}" "${ASM_ALT}" "${ASM_HAP1}" "${ASM_HAP2}" "${MITO_REF_FA}" "${FCS_GX_DB}/all.gxi"

# ---- 1. Mitogenome --------------------------------------------------------------
# Off by default: cerebro only runs admin-approved container images and has no
# MitoHiFi module. Mito contigs are still removed below by alignment to the mito
# reference; the curated mitogenome can be added later (RUN_MITOHIFI=true).
if [[ "${RUN_MITOHIFI}" == true && ! -s mito/final_mitogenome.fasta ]]; then
  use_container
  cat "${ASM_PRI}" "${ASM_ALT}" > mito/all_contigs.fa
  ( cd mito && ctr "${MITOHIFI_SIF}" mitohifi.py -c all_contigs.fa \
      -f "${MITO_REF_FA}" -g "${MITO_REF_GB}" -t "${THREADS}" -o 4 ) || true   # -o 4: coelenterate mito code
  if [[ ! -s mito/final_mitogenome.fasta ]]; then
    log "MitoHiFi found no mito contig; retrying from reads"
    ( cd mito && ctr "${MITOHIFI_SIF}" mitohifi.py -r "${READS}" \
        -f "${MITO_REF_FA}" -g "${MITO_REF_GB}" -t "${THREADS}" -o 4 )
  fi
fi

use_env "${ENV_ASM}"
# Contigs that are >=50% mitochondrial by alignment get removed from nuclear sets
cat "${ASM_PRI}" "${ASM_ALT}" "${ASM_HAP1}" "${ASM_HAP2}" > all_contigs.fa
samtools faidx all_contigs.fa
minimap2 -x asm20 -t "${THREADS}" "${MITO_REF_FA}" all_contigs.fa > mito/contigs_vs_mito.paf
awk '{cov[$1]+=$4-$3; len[$1]=$2} END{for(c in cov) if(cov[c]/len[c]>=0.5) print c}' \
  mito/contigs_vs_mito.paf | sort -u > removed/mito_contigs.txt
log "mito contigs removed: $(wc -l < removed/mito_contigs.txt)"
seqkit grep -f removed/mito_contigs.txt all_contigs.fa > removed/mito_contigs.fa
seqkit grep -v -f removed/mito_contigs.txt all_contigs.fa > nomito.fa

# ---- 2. FCS-adaptor then FCS-GX --------------------------------------------------
# Both screens use cerebro modules (admin-approved containers) and the shared GX database.
module load "${FCS_GX_MODULE}"
if [[ ! -s fcs/adaptor/fcs_adaptor_report.txt ]]; then
  ADAPTOR_SIF=$(ls "${FCS_ADAPTOR_DIR}"/*.sif | head -1)
  need "${FCS_ADAPTOR_DIR}/run_fcsadaptor.sh" "${ADAPTOR_SIF}"
  rm -rf fcs/adaptor; mkdir -p fcs/adaptor
  "${FCS_ADAPTOR_DIR}/run_fcsadaptor.sh" --fasta-input nomito.fa --output-dir fcs/adaptor \
    --euk --container-engine singularity --image "${ADAPTOR_SIF}"
fi
gx clean-genome --input nomito.fa --action-report fcs/adaptor/fcs_adaptor_report.txt \
  --output noadapt.fa --contam-fasta-out removed/adaptor.fa

if ! ls fcs/gx/*fcs_gx_report.txt >/dev/null 2>&1; then
  run_gx --fasta noadapt.fa --out-dir fcs/gx --gx-db "${FCS_GX_DB}" --tax-id "${TAXID}"
fi
gx clean-genome --input noadapt.fa --action-report fcs/gx/*fcs_gx_report.txt \
  --output clean_all.fa --contam-fasta-out removed/fcs_gx_contaminants.fa

# Split back into the four sets by hifiasm ID prefix
seqkit grep -r -p '^ptg'  clean_all.fa > "${S}.pri.clean.fa"
seqkit grep -r -p '^atg'  clean_all.fa > "${S}.alt.clean.fa"
seqkit grep -r -p '^h1tg' clean_all.fa > "${S}.hap1.clean.fa"
seqkit grep -r -p '^h2tg' clean_all.fa > "${S}.hap2.clean.fa"

# ---- 3. Optional purge_dups on the primary ---------------------------------------
if [[ "${RUN_PURGE_DUPS}" == true ]]; then
  mkdir -p purge && cd purge
  minimap2 -x map-hifi -t "${THREADS}" "../${S}.pri.clean.fa" "${READS}" | pigz > reads.paf.gz
  pbcstat reads.paf.gz && calcuts PB.stat > cutoffs 2> calcuts.log
  split_fa "../${S}.pri.clean.fa" > split.fa
  minimap2 -x asm5 -DP -t "${THREADS}" split.fa split.fa | pigz > self.paf.gz
  purge_dups -2 -T cutoffs -c PB.base.cov self.paf.gz > dups.bed 2> purge_dups.log
  get_seqs -e dups.bed "../${S}.pri.clean.fa"          # -> purged.fa, hap.fa
  cd ..
  cp purge/hap.fa removed/purge_dups_haplotigs.fa
  mv "${S}.pri.clean.fa" "${S}.pri.prepurge.fa"
  cp purge/purged.fa "${S}.pri.clean.fa"
  cat purge/hap.fa >> "${S}.alt.clean.fa"              # purged haplotigs join the alternate set
fi

[[ -s mito/final_mitogenome.fasta ]] && cp mito/final_mitogenome.fasta "${S}.mito.fa" || log "no MitoHiFi mitogenome (RUN_MITOHIFI=${RUN_MITOHIFI})"
rm -f all_contigs.fa nomito.fa noadapt.fa clean_all.fa
for fa in "${S}".{pri,alt,hap1,hap2}.clean.fa; do
  gfastats "$fa" --tabular > "${fa%.fa}.gfastats.tsv"
done
done_flag "${OUT}"
