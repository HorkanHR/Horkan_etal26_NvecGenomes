#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=1-00:00:00
# -----------------------------------------------------------------------------
# 16  Male vs female whole-genome comparison (QC + groundwork for later
#     sex-determination work; not a sex-determination analysis itself)
#   * chromosome-level alignment (minimap2 asm5) -> SyRI structural variants
#     and rearrangements -> plotsr figure
#   * dotplot of the two assemblies
# Regions patched from the other sex (06_final/patched_from_*.bed) are NOT
# independent evidence of similarity — they are listed alongside the output.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
OUT="${WORKDIR}/compare_sexes"; mkdir -p "${OUT}"; cd "${OUT}"
M="${WORKDIR}/male/06_final/${PREFIX[male]}.genome.fa"
F="${WORKDIR}/female/06_final/${PREFIX[female]}.genome.fa"
need "$M" "$F"
use_env "${ENV_QC}"

# SyRI needs matching chromosome IDs: keep chromosomes only, strip the prefix
for x in male:"$M" female:"$F"; do
  s=${x%%:*}; fa=${x#*:}
  seqkit grep -r -p "_chr[0-9]+$" "$fa" | sed -E 's/^>[^_]+_/>/' > "${s}.chr.fa"
done

minimap2 -ax asm5 --eqx -t "${THREADS}" male.chr.fa female.chr.fa \
  | samtools sort -@ 8 -o female_vs_male.bam - && samtools index female_vs_male.bam
syri -c female_vs_male.bam -r male.chr.fa -q female.chr.fa -F B --prefix female_vs_male. --nc 8
printf '#file\tname\ttags\nmale.chr.fa\tmale\tlw:1.5\nfemale.chr.fa\tfemale\tlw:1.5\n' > genomes.txt
plotsr --sr female_vs_male.syri.out --genomes genomes.txt -o female_vs_male.plotsr.pdf -H 8 -W 6

minimap2 -x asm5 -t "${THREADS}" --secondary=no male.chr.fa female.chr.fa > female_vs_male.paf
python3 "${PIPELINE_DIR}/bin/paf_tools.py" dotplot female_vs_male.paf female_vs_male.dotplot.png

cp "${WORKDIR}"/*/06_final/patched_from_*.bed . 2>/dev/null || true
done_flag "${OUT}"
