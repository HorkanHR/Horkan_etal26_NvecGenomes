#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=0-12:00:00
# -----------------------------------------------------------------------------
# 12  Build the final gene set (Hydractinia-paper logic: evidence-based models
#     first, then add lifted-over models at loci the predictor missed)
#   priority 1: BRAKER3            (all models)
#   priority 2: Liftoff            (only loci with no BRAKER3 model)
#   priority 3: Helixer (optional) (only loci with neither; >=100 aa)
# Then: drop models lacking start/stop or with in-frame stops, drop ORFs <50
# aa, assign stable IDs (<PREFIX>G..., <PREFIX>T...), and export protein/CDS/
# transcript FASTA (all isoforms + longest isoform per gene).
# Every gene carries model_source=BRAKER3|Liftoff|Helixer for traceability.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/12_genes"; mkdir -p "${OUT}"/tmp; cd "${OUT}"
BRAKER_GTF="${SDIR}/10_braker/${P}.braker.gtf"
LIFT_GFF="${SDIR}/09_liftoff/${P}.liftoff.coding.gff3"
HELIX_GFF="${SDIR}/11_helixer/${P}.helixer.gff3"
need "${FINAL_FA}" "${BRAKER_GTF}" "${LIFT_GFF}"
use_env "${ENV_ANNOT}"

# tag <in.gff3> <source> <out.gff3>: append model_source to every feature.
# Split on tabs only (Liftoff attributes contain spaces), and call every transcript
# "mRNA" (BRAKER writes "transcript"): agat_sp_complement_annotations only tests
# overlap between mRNAs, so a "transcript" never blocks a Liftoff/Helixer model.
tag() { awk -v s="$2" 'BEGIN{FS=OFS="\t"} /^#/ {print; next}
          NF==9 {if ($3=="transcript") $3="mRNA"; sub(/;?$/, ";model_source=" s, $9); print}' "$1" > "$3"; }
# Clear results of an earlier run so every step is redone (AGAT will not overwrite
# an existing output file: it keeps the old one and carries on)
rm -rf tmp/* agat_log_* agat_tmp_* "${P}".genes.* "${P}".*.fa

agat_convert_sp_gxf2gxf.pl -g "${BRAKER_GTF}" -o tmp/braker.gff3 > tmp/agat_braker.log 2>&1
agat_convert_sp_gxf2gxf.pl -g "${LIFT_GFF}"   -o tmp/liftoff.gff3 > tmp/agat_lift.log 2>&1
tag tmp/braker.gff3  BRAKER3 tmp/braker.tag.gff3
tag tmp/liftoff.gff3 Liftoff tmp/liftoff.tag.gff3

agat_sp_complement_annotations.pl --ref tmp/braker.tag.gff3 --add tmp/liftoff.tag.gff3 \
  -o tmp/merged1.gff3 > tmp/agat_merge1.log 2>&1
MERGED=tmp/merged1.gff3

if [[ "${RUN_HELIXER}" == true && -s "${HELIX_GFF}" ]]; then
  agat_convert_sp_gxf2gxf.pl -g "${HELIX_GFF}" -o tmp/helixer.gff3 > tmp/agat_helix.log 2>&1
  agat_sp_filter_by_ORF_size.pl --gff tmp/helixer.gff3 -s 100 -t ">=" -o tmp/helixer.100aa.gff3 > /dev/null 2>&1
  tag "$(ls tmp/helixer.100aa*.gff* | grep -v NOT | head -1)" Helixer tmp/helixer.tag.gff3
  agat_sp_complement_annotations.pl --ref "${MERGED}" --add tmp/helixer.tag.gff3 \
    -o tmp/merged2.gff3 > tmp/agat_merge2.log 2>&1
  MERGED=tmp/merged2.gff3
fi

# Quality filters
agat_sp_filter_incomplete_gene_coding_models.pl --gff "${MERGED}" -f "${FINAL_FA}" \
  -o tmp/complete.gff3 > tmp/agat_incomplete.log 2>&1
gffread tmp/complete.gff3 -g "${FINAL_FA}" -V --keep-genes -F -o tmp/nostop.gff3
agat_sp_filter_by_ORF_size.pl --gff tmp/nostop.gff3 -s 50 -t ">=" -o tmp/orf50.gff3 > /dev/null 2>&1
KEEP=$(ls tmp/orf50*.gff* | grep -v NOT | head -1)

# Stable IDs and sorted output
agat_sp_manage_IDs.pl --gff "${KEEP}" --prefix "${P}" --ensembl --type_dependent \
  -o tmp/renamed.gff3 > tmp/agat_ids.log 2>&1
agat_convert_sp_gxf2gxf.pl -g tmp/renamed.gff3 -o "${P}.genes.gff3" > /dev/null 2>&1
gffread "${P}.genes.gff3" -T -o "${P}.genes.gtf"

# Sequences (all isoforms)
gffread "${P}.genes.gff3" -g "${FINAL_FA}" -y tmp/prot.fa -x "${P}.cds.fa" -w "${P}.transcripts.fa"
sed '/^>/! s/[.*]//g' tmp/prot.fa > "${P}.proteins.fa"
# Longest isoform per gene (for BUSCO/OMArk/orthology)
agat_sp_keep_longest_isoform.pl --gff "${P}.genes.gff3" -o tmp/longest.gff3 > /dev/null 2>&1
gffread tmp/longest.gff3 -g "${FINAL_FA}" -y - | sed '/^>/! s/[.*]//g' > "${P}.proteins.longest_isoform.fa"

agat_sp_statistics.pl --gff "${P}.genes.gff3" -f "${FINAL_FA}" -o "${P}.genes.agat_stats.txt" > /dev/null 2>&1
log "genes by source:"; awk '$3=="gene"' "${P}.genes.gff3" | grep -o 'model_source=[^;]*' | sort | uniq -c
done_flag "${OUT}"
