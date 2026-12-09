#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=48
#SBATCH --mem=192G
#SBATCH --time=2-00:00:00
# -----------------------------------------------------------------------------
# 07  Assembly QC (final genome)
#   contiguity ........ gfastats (scaffold + contig level), QUAST vs reference
#   completeness ...... BUSCO (genome mode, each lineage) + compleasm
#   base accuracy ..... Merqury QV + k-mer completeness (primary; hap1+hap2 pair)
#   structure ......... HiFi read remapping -> mosdepth coverage windows,
#                       Inspector structural/small-error calls
#   telomeres ......... tidk explore (motif check) + tidk search (chromosome ends)
#   synteny ........... dotplots vs both references; contigs spanning >1
#                       reference chromosome (true rearrangement or ref error?)
#   summary ........... MultiQC + qc_summary.tsv
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/07_qc"; mkdir -p "${OUT}"/{busco,merqury,mapping,telomeres,synteny}; cd "${OUT}"
CONTIGS="${SDIR}/06_final/${P}.contigs.fa"
need "${FINAL_FA}" "${CONTIGS}" "${READS}"

# ---- gene-space completeness ---------------------------------------------------
use_env "${ENV_BUSCO}"
busco_lineages
for lin in ${BUSCO_LINEAGES}; do
  [[ -s "busco/${lin}/short_summary.specific.${lin}.${lin}.txt" ]] || \
    busco -i "${FINAL_FA}" -m genome -l "${lin}" -c "${THREADS}" -o "${lin}" \
          --out_path busco --offline --download_path "${BUSCO_DOWNLOADS}" -f
done
compleasm run -a "${FINAL_FA}" -o busco/compleasm_metazoa -l metazoa -t "${THREADS}" -L "${COMPLEASM_LIB}"

use_env "${ENV_QC}"
# ---- contiguity -----------------------------------------------------------------
gfastats "${FINAL_FA}" --tabular > "${P}.scaffolds.gfastats.tsv"
gfastats "${CONTIGS}"  --tabular > "${P}.contigs.gfastats.tsv"
quast.py --large --eukaryote -t "${THREADS}" -r "${REF_PRIMARY}" -o quast "${FINAL_FA}"

# ---- k-mer QV / completeness ------------------------------------------------------
( cd merqury && { [[ -s final.qv ]] || merqury.sh "${MERYL_DB}" "${FINAL_FA}" final; } )
mkdir -p merqury/haps
( cd merqury/haps && { [[ -s haps.qv ]] || merqury.sh "${MERYL_DB}" \
    "${SDIR}/03_clean/${S}.hap1.clean.fa" "${SDIR}/03_clean/${S}.hap2.clean.fa" haps; } )

# ---- read-based structural checks ---------------------------------------------------
BAM="mapping/${P}.hifi.bam"
if [[ ! -s "${BAM}.bai" ]]; then
  minimap2 -ax map-hifi -t "${THREADS}" "${FINAL_FA}" "${READS}" \
    | samtools sort -@ 8 -m 4G -o "${BAM}" - && samtools index "${BAM}"
fi
samtools flagstat -@ 8 "${BAM}" > mapping/flagstat.txt
mosdepth -t 8 -n --by 10000 -Q 10 mapping/${P} "${BAM}"
# Windows <0.25x or >2x the median coverage = candidate collapses/false duplications
zcat mapping/${P}.regions.bed.gz | sort -k4,4g | awk '{v[NR]=$4} END{print v[int(NR/2)]}' > mapping/median_cov.txt
med=$(cat mapping/median_cov.txt)
zcat mapping/${P}.regions.bed.gz | awk -v m="${med}" '$4<0.25*m || $4>2*m' > mapping/anomalous_coverage_windows.bed
inspector.py -c "${FINAL_FA}" -r "${READS}" -o inspector -t "${THREADS}" --datatype hifi \
  || log "WARNING: Inspector failed (non-fatal)"

# ---- telomeres -----------------------------------------------------------------------
tidk explore --minimum 5 --maximum 12 "${FINAL_FA}" > telomeres/tidk_explore.tsv
tidk search -s "${TELO_MOTIF}" -w 10000 -o "${P}" -d telomeres "${FINAL_FA}"

# ---- synteny vs references -----------------------------------------------------------
minimap2 -x asm10 -t "${THREADS}" --secondary=no "${REF_PRIMARY}" "${FINAL_FA}" > synteny/vs_ref1.paf
minimap2 -x asm10 -t "${THREADS}" --secondary=no "${REF_PRIMARY}" "${CONTIGS}"  > synteny/contigs_vs_ref1.paf
python3 "${PIPELINE_DIR}/bin/paf_tools.py" dotplot synteny/vs_ref1.paf synteny/dotplot_vs_ref1.png
python3 "${PIPELINE_DIR}/bin/paf_tools.py" spanning synteny/contigs_vs_ref1.paf \
  > synteny/contigs_spanning_ref_chromosomes.tsv
if [[ -n "${REF_SECONDARY}" && -s "${REF_SECONDARY}" ]]; then
  minimap2 -x asm10 -t "${THREADS}" --secondary=no "${REF_SECONDARY}" "${FINAL_FA}" > synteny/vs_ref2.paf
  python3 "${PIPELINE_DIR}/bin/paf_tools.py" dotplot synteny/vs_ref2.paf synteny/dotplot_vs_ref2.png
fi

# ---- summary --------------------------------------------------------------------------
multiqc -f -o multiqc busco quast mapping
python3 "${PIPELINE_DIR}/bin/qc_summary.py" final --sample "${S}" --prefix "${P}" \
  --workdir "${SDIR}" --telo-motif "${TELO_MOTIF}" --out qc_summary.tsv
column -t -s $'\t' qc_summary.tsv
done_flag "${OUT}"
