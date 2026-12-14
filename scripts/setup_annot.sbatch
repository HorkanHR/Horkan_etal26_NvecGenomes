#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
# -----------------------------------------------------------------------------
# setup  One-off downloads and checks needed before phase 4 (annotation).
# Submit with:  ./submit.sh setup annot
# Every step is skipped if its output already exists, so it is safe to re-run.
#   1. Liftoff source: RefSeq jaNemVect1.1 gene models (names match REF_PRIMARY)
#   2. BRAKER protein evidence: OrthoDB Metazoa partition + cnidarian RefSeq proteomes
#   3. Public RNA-seq (data/rnaseq_runs.tsv) from ENA, first RNASEQ_MAX_PAIRS pairs per run;
#      every file is checked record by record once, and a corrupt one is downloaded again;
#      optional in-house reads (LOCAL_RNASEQ_TSV) are symlinked, not copied
#   4. Conda environments for stages 08/09/12-15 (created only if missing)
#   5. Record what the BRAKER/Helixer modules provide; fetch Helixer models
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
use_env "${ENV_ASM}"            # provides curl, seqkit
mkdir -p "$(dirname "${LIFTOFF_REF_GFF}")" "$(dirname "${ORTHODB_PROTEINS}")" "${RNASEQ_DIR}/.checked"

curl -sSf --max-time 30 -o /dev/null https://ftp.ncbi.nlm.nih.gov/ || {
  echo "ERROR: no internet access from $(hostname)." >&2; exit 1; }

# fetch <url> <out>: download to .part then rename, so a failed run never leaves a half file
fetch() { [[ -s "$2" ]] && return 0; log "downloading $(basename "$2")"
          curl -sSfL --retry 3 "$1" -o "$2.part" && mv "$2.part" "$2"; }

# ---- 1. Liftoff source annotation ---------------------------------------------------
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all
fetch "${NCBI}/GCF/932/526/225/GCF_932526225.1_jaNemVect1.1/GCF_932526225.1_jaNemVect1.1_genomic.gff.gz" \
      "${LIFTOFF_REF_GFF}.gz"
[[ -s "${LIFTOFF_REF_GFF}" ]] || gzip -dc "${LIFTOFF_REF_GFF}.gz" > "${LIFTOFF_REF_GFF}"
need "${LIFTOFF_REF_GFF}" "${LIFTOFF_REF_FA}"

# ---- 2. Protein evidence --------------------------------------------------------------
fetch "${ORTHODB_URL}" "${ORTHODB_PROTEINS}.gz"
[[ -s "${ORTHODB_PROTEINS}" ]] || gzip -dc "${ORTHODB_PROTEINS}.gz" > "${ORTHODB_PROTEINS}"
if [[ -n "${EXTRA_PROTEINS}" && ! -s "${EXTRA_PROTEINS}" ]]; then
  PDIR=$(dirname "${EXTRA_PROTEINS}")
  for acc in ${EXTRA_PROTEOMES}; do
    # NCBI FTP path: GCF/xxx/yyy/zzz/<acc>_<name>/<acc>_<name>_protein.faa.gz
    num=${acc#GCF_}; num=${num%.*}
    dir="${NCBI}/GCF/${num:0:3}/${num:3:3}/${num:6:3}"
    sub=$(curl -sSfL "${dir}/" | grep -o "${acc}_[^/\"]*" | head -1)
    fetch "${dir}/${sub}/${sub}_protein.faa.gz" "${PDIR}/${acc}.protein.faa.gz"
  done
  gzip -dc "${PDIR}"/GCF_*.protein.faa.gz > "${EXTRA_PROTEINS}.part" && mv "${EXTRA_PROTEINS}.part" "${EXTRA_PROTEINS}"
fi
need "${ORTHODB_PROTEINS}"

# ---- 3. RNA-seq -----------------------------------------------------------------------
# ENA drops long connections every few minutes, so each file is downloaded in resumable
# pieces (HTTP byte ranges appended to <out>.raw.gz) until it holds enough compressed data
# for RNASEQ_MAX_PAIRS reads; only that prefix is then kept. Runs go RNASEQ_PARALLEL at a
# time. A .raw.gz left by an interrupted job is resumed, not restarted.
LINES=$(( RNASEQ_MAX_PAIRS * 4 ))
fetch_mate() {   # fetch_mate <url> <out.gz> <expected reads> <file bytes> <reads in run>
  local u="$1" out="$2" want="$3" bytes="$4" total="$5" raw="${2%.fastq.gz}.raw.gz" stall=0 have endb n code
  # bytes needed for 'want' reads, +3% margin + 1 MB; the whole file if keeping every read
  if (( want >= total )); then endb=$(( bytes - 1 ))
  else endb=$(( bytes * want / total * 103 / 100 + 1048576 )); (( endb < bytes )) || endb=$(( bytes - 1 )); fi
  touch "${raw}"
  while :; do
    have=$(( $(wc -c < "${raw}") ))
    if (( have > endb )); then
      n=$(( $(gzip -dc "${raw}" 2>/dev/null | head -n "${LINES}" | wc -l) / 4 ))
      if (( n >= want )); then
        gzip -dc "${raw}" 2>/dev/null | head -n "${LINES}" | gzip -1 > "${out}.part" || true
        n=$(( $(gzip -dc "${out}.part" | wc -l) / 4 ))
        (( n == want )) && { mv "${out}.part" "${out}"; rm -f "${raw}"; return 0; }
        log "ERROR: $(basename "${out}") trimmed to ${n} of ${want} reads"; return 1
      fi
      (( endb >= bytes - 1 )) && { log "ERROR: $(basename "${out}") complete but only ${n} of ${want} reads"; return 1; }
      endb=$(( endb + bytes / 20 )); (( endb < bytes )) || endb=$(( bytes - 1 ))   # estimate was short; extend 5%
      continue
    fi
    # fetch the next piece; append only a genuine partial reply (206) so the file stays in order
    code=$(curl -sSL --max-time 1800 -r "${have}-${endb}" -o "${raw}.chunk" -w '%{http_code}' "https://${u}" 2>/dev/null) || true
    [[ "${code}" == 206 && -s "${raw}.chunk" ]] && cat "${raw}.chunk" >> "${raw}"
    rm -f "${raw}.chunk"
    if (( $(wc -c < "${raw}") > have )); then stall=0
    else stall=$(( stall + 1 )); (( stall >= 20 )) && { log "ERROR: $(basename "${out}") no progress in 20 tries"; return 1; }
         sleep 60; fi
  done
}
# fastq_ok <fastq.gz>: whole file decompresses and every record is @header / sequence / + /
# quality of the same length (a bad byte range once gave a record that crashed HISAT2 in BRAKER)
fastq_ok() {
  ( set -o pipefail
    gzip -dc "$1" | awk 'NR%4==1 && !/^@/ {bad=1; exit} NR%4==2 {l=length($0)}
                         NR%4==3 && !/^\+/ {bad=1; exit} NR%4==0 && length($0)!=l {bad=1; exit}
                         END {exit (bad || NR%4) ? 1 : 0}' )
}
# check_mate <fastq.gz>: check once (marker in .checked/); delete a bad file so it is fetched again
check_mate() {
  local f="$1" ok="${RNASEQ_DIR}/.checked/$(basename "$1")"
  [[ -s "$f" ]] || return 1
  [[ -e "$ok" ]] && return 0
  if fastq_ok "$f"; then touch "$ok"; return 0; fi
  log "WARNING: $(basename "$f") is corrupt; deleting it so it is downloaded again"
  rm -f "$f"; return 1
}
fetch_run() {    # fetch_run <run id>
  local id="$1" rep urls sizes total want m u b
  # a bad file is deleted here and fetched below (|| true: a failed check must not end the run)
  check_mate "${RNASEQ_DIR}/${id}_1.fastq.gz" || true; check_mate "${RNASEQ_DIR}/${id}_2.fastq.gz" || true
  [[ -s "${RNASEQ_DIR}/${id}_1.fastq.gz" && -s "${RNASEQ_DIR}/${id}_2.fastq.gz" ]] && return 0
  rep=$(curl -sSf --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${id}&result=read_run&fields=fastq_ftp,fastq_bytes,read_count&format=tsv" | tail -1)
  urls=$(cut -f2 <<< "${rep}"); sizes=$(cut -f3 <<< "${rep}"); total=$(cut -f4 <<< "${rep}")
  want=$(( total < RNASEQ_MAX_PAIRS ? total : RNASEQ_MAX_PAIRS ))
  for m in 1 2; do
    [[ -s "${RNASEQ_DIR}/${id}_${m}.fastq.gz" ]] && continue
    u=$(tr ';' '\n' <<< "${urls}" | grep -n "_${m}.fastq.gz$") || { log "ERROR: no mate ${m} file for ${id}"; return 1; }
    b=$(tr ';' '\n' <<< "${sizes}" | sed -n "${u%%:*}p"); u=${u#*:}
    log "RNA-seq ${id} mate ${m} (${want} reads)"
    fetch_mate "$u" "${RNASEQ_DIR}/${id}_${m}.fastq.gz" "${want}" "${b}" "${total}" || return 1
    check_mate "${RNASEQ_DIR}/${id}_${m}.fastq.gz" || { log "ERROR: ${id} mate ${m} corrupt after download"; return 1; }
  done
  log "  ${id}: ${want} pairs done"
}
rm -f "${RNASEQ_DIR}"/*.part   # leftovers from an interrupted trim (.raw.gz is resumed)
FAILED=()
for id in ${RNASEQ_PUBLIC_IDS//,/ }; do
  while (( $(jobs -rp | wc -l) >= RNASEQ_PARALLEL )); do sleep 10; done
  fetch_run "$id" &
done
wait
for id in ${RNASEQ_PUBLIC_IDS//,/ }; do
  [[ -s "${RNASEQ_DIR}/${id}_1.fastq.gz" && -s "${RNASEQ_DIR}/${id}_2.fastq.gz" ]] || FAILED+=("$id")
done
(( ${#FAILED[@]} == 0 )) || { echo "ERROR: RNA-seq not complete for: ${FAILED[*]} (re-submit; finished runs are kept and partial downloads resume)" >&2; exit 1; }

# ---- 3b. In-house RNA-seq already on disk: link, never copy ---------------------------
if [[ -n "${LOCAL_RNASEQ_TSV}" && -s "${LOCAL_RNASEQ_TSV}" ]]; then
  while IFS=$'\t' read -r id path _; do
    [[ -z "$id" || "$id" == \#* ]] && continue
    gzip -dc "$path" 2>/dev/null | head -4 | grep -q '^@' || { echo "ERROR: cannot read ${path}" >&2; exit 1; }
    ln -sfn "$path" "${RNASEQ_DIR}/${id}.fastq.gz"
  done < "${LOCAL_RNASEQ_TSV}"
  log "linked $(grep -vc '^#' "${LOCAL_RNASEQ_TSV}") in-house RNA-seq files from ${LOCAL_RNASEQ_TSV}"
fi

# ---- 4. Conda environments ------------------------------------------------------------
module load conda 2>/dev/null || true
for e in "${ENV_REPEATS}" "${ENV_ANNOT}" "${ENV_FUNC}"; do
  if conda env list | awk '{print $1}' | grep -qx "$e"; then log "conda env present: $e"
  else log "creating conda env $e"; conda env create -q -f "${PIPELINE_DIR}/envs/${e}.yml"; fi
done
# Dfam for RepeatClassifier/RepeatMasker (stage 08 also does this if it was skipped here)
( use_env "${ENV_REPEATS}" && setup_famdb )

# ---- 5. Modules -----------------------------------------------------------------------
# Written to a file so the stage 10/11 set-up can be checked before phase 4 is submitted.
INFO="${REFDIR}/annotation_modules.txt"
{ for m in "${BRAKER_MODULE}" "${HELIXER_MODULE}"; do
    echo "===== module show $m"; module show "$m" 2>&1
  done
  echo "===== BRAKER module environment"
  ( module load "${BRAKER_MODULE}" 2>&1; for c in braker.pl augustus hisat2 prothint.py gmes_petap.pl; do
      printf '%s\t%s\n' "$c" "$(command -v $c || echo MISSING)"; done
    echo "AUGUSTUS_CONFIG_PATH=${AUGUSTUS_CONFIG_PATH:-unset}"; echo "GENEMARK_PATH=${GENEMARK_PATH:-unset}"
    head -5 "$(command -v braker.pl)" 2>/dev/null )
  echo "===== Helixer module environment"
  ( module load "${HELIXER_MODULE}" 2>&1; for c in Helixer.py fetch_helixer_models.py; do
      printf '%s\t%s\n' "$c" "$(command -v $c || echo MISSING)"; done
    head -5 "$(command -v Helixer.py)" 2>/dev/null )
} > "${INFO}" 2>&1
log "module details written to ${INFO}"
( module load "${HELIXER_MODULE}" && fetch_helixer_models.py --lineage "${HELIXER_LINEAGE}" ) \
  || log "WARNING: could not fetch Helixer models here (see ${INFO}); stage 11 will report it"

log "setup annot complete: $(ls "${RNASEQ_DIR}"/*_1.fastq.gz | wc -l) paired + $(ls "${RNASEQ_DIR}" | grep -vc '_[12].fastq.gz$') single-end RNA-seq sets, proteins $(grep -c '>' "${ORTHODB_PROTEINS}") OrthoDB + $( [[ -s "${EXTRA_PROTEINS}" ]] && grep -c '>' "${EXTRA_PROTEINS}" || echo 0) cnidarian"
