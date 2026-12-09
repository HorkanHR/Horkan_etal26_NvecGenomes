#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=0-06:00:00
# -----------------------------------------------------------------------------
# 06  Finalise the assembly
#   * assign each scaffold to a reference chromosome by aligned bases
#     (independent of RagTag's names, so it survives patching)
#   * rename: <PREFIX>_chr1..15, <PREFIX>_scaf0001.. (unplaced, by size),
#     <PREFIX>_MT; drop sequences <1 kb (kept in removed_short.fa)
#   * write AGP (contigs + gaps), contig FASTA, name map, and carry the patch
#     provenance BEDs into the new names
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
require_sample
OUT="${SDIR}/06_final"; mkdir -p "${OUT}"; cd "${OUT}"
IN="${SDIR}/05_patch/${S}.patched.fa"
need "${IN}" "${REF_PRIMARY}" "${REF_CHR_MAP}"
MITO="${SDIR}/03_clean/${S}.mito.fa"   # optional (only if MitoHiFi ran)
use_env "${ENV_ASM}"

minimap2 -x asm10 -t "${THREADS}" --secondary=no "${REF_PRIMARY}" "${IN}" > scaffolds_vs_ref.paf

python3 "${PIPELINE_DIR}/bin/finalize_assembly.py" \
  --fasta "${IN}" --paf scaffolds_vs_ref.paf --chr-map "${REF_CHR_MAP}" \
  --mito "${MITO}" --prefix "${P}" --min-len 1000 \
  --bed "${SDIR}"/05_patch/patched_from_*.bed \
  --outdir .

samtools faidx "${P}.genome.fa"
gfastats "${P}.genome.fa" --tabular > "${P}.genome.gfastats.tsv"
cat "${P}.genome.gfastats.tsv"
done_flag "${OUT}"
