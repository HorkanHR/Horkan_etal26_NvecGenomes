#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=48
#SBATCH --mem=128G
#SBATCH --time=3-00:00:00
# -----------------------------------------------------------------------------
# 15  Functional annotation (Hydractinia-paper tools, with DIAMOND vs
#     Swiss-Prot instead of BLAST vs nr for speed and curated names)
#   * InterProScan (domains, GO, pathways)
#   * eggNOG-mapper v2 (orthology-based names, GO, KEGG, COG)
#   * DIAMOND blastp vs UniProt Swiss-Prot (e <= 1e-5)
#   * bin/add_functional.py merges names/GO/Dbxrefs into a functional GFF3
#     (+ a per-gene annotation table)
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/15_functional"; mkdir -p "${OUT}"/{ips,eggnog,diamond}; cd "${OUT}"
GFF="${SDIR}/12_genes/${P}.genes.gff3"
PROT="${SDIR}/12_genes/${P}.proteins.fa"
need "${GFF}" "${PROT}" "${SWISSPROT_FA}"

# InterProScan: local EBI install from `setup func` if present, else the cerebro module
INTERPROSCAN_DIR="${INTERPROSCAN_DIR:-${REFDIR}/interproscan}"
if [[ -e "${INTERPROSCAN_DIR}/.setup_done" ]]; then
  use_env "${ENV_FUNC}"; export PATH="${INTERPROSCAN_DIR}:${PATH}"
elif [[ -n "${INTERPROSCAN_MODULE}" ]] && module load "${INTERPROSCAN_MODULE}"; then :
else echo "ERROR: no InterProScan; run ./submit.sh setup func" >&2; exit 1; fi
log "InterProScan: $(command -v interproscan.sh)"
# reuse InterProScan results only if they are newer than the protein set
[[ "ips/${P}.interpro.tsv" -nt "${PROT}" ]] || rm -f ips/"${P}".interpro.*
# -dp: compute nodes cannot reach the EBI precalculated-match lookup over https
[[ -s "ips/${P}.interpro.tsv" ]] || interproscan.sh -i "${PROT}" -f tsv,gff3 -goterms -pa -iprlookup -dp \
  -cpu "${THREADS}" -b "ips/${P}.interpro" -T "${TMPDIR:-/tmp}/ips_${S}_$$"

# eggNOG-mapper and DIAMOND: keep finished results that are newer than the protein set
use_env "${ENV_FUNC}"
if [[ "eggnog/${P}.emapper.annotations" -nt "${PROT}" ]]; then log "eggNOG: kept existing result"
else emapper.py -i "${PROT}" --itype proteins -m diamond --data_dir "${EGGNOG_DATA_DIR}" \
       --cpu "${THREADS}" --output_dir eggnog -o "${P}" --override --tax_scope Metazoa; fi

[[ -s diamond/uniprot_sprot.dmnd ]] || diamond makedb --in "${SWISSPROT_FA}" -d diamond/uniprot_sprot
if [[ "diamond/${P}.sprot.tsv" -nt "${PROT}" ]]; then log "DIAMOND: kept existing result"
else diamond blastp -q "${PROT}" -d diamond/uniprot_sprot -o "diamond/${P}.sprot.tsv" \
       --outfmt 6 --evalue 1e-5 --max-target-seqs 1 --sensitive -p "${THREADS}"; fi

# Merge into the GFF3 with bin/add_functional.py (standard library only). AGAT's
# agat_sp_manage_functional_annotation.pl hung for >11 h reading the InterProScan table
# (with -pa its pathway column reaches ~87 kb per line; 2.7 GB per sex).
python3 "${PIPELINE_DIR}/bin/add_functional.py" --gff "${GFF}" --diamond "diamond/${P}.sprot.tsv" \
  --sprot "${SWISSPROT_FA}" --ips "ips/${P}.interpro.tsv" --eggnog "eggnog/${P}.emapper.annotations" \
  --out-gff "${P}.genes.functional.gff3.part" --out-tsv "${P}.functional_annotation.tsv" 2> add_functional.log
mv "${P}.genes.functional.gff3.part" "${P}.genes.functional.gff3"
cat add_functional.log

n=$(grep -c '^>' "${PROT}")
nf=$(cut -f1 "ips/${P}.interpro.tsv" "diamond/${P}.sprot.tsv" \
       <(grep -v '^#' "eggnog/${P}.emapper.annotations" | cut -f1) | sort -u | wc -l)
log "proteins with >=1 functional annotation: ${nf}/${n}"
done_flag "${OUT}"
