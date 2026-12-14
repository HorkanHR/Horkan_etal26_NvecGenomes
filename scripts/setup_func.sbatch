#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
# -----------------------------------------------------------------------------
# setup func  Databases for stage 13 (OMArk) and stage 15 (function).
# Submit with:  ./submit.sh setup func   (phase4 then makes 13 and 15 wait for it)
# Every step is skipped if its output already exists, so it is safe to re-run.
#   1. UniProt Swiss-Prot FASTA                       -> SWISSPROT_FA
#   2. eggNOG-mapper 5.0.2 data (sqlite, taxa, DIAMOND db) -> EGGNOG_DATA_DIR
#   3. OMArk/OMAmer LUCA database                     -> OMARK_DB
#   4. InterProScan: use the site module (INTERPROSCAN_MODULE) if it runs; otherwise install the
#      official EBI release with all member databases -> INTERPROSCAN_DIR
# Downloads go to <file>.part and are renamed only when complete.
# -----------------------------------------------------------------------------
source "${PIPELINE_DIR}/scripts/common.sh"
INTERPROSCAN_DIR="${INTERPROSCAN_DIR:-${REFDIR}/interproscan}"
mkdir -p "$(dirname "${SWISSPROT_FA}")" "${EGGNOG_DATA_DIR}" "$(dirname "${OMARK_DB}")" "${INTERPROSCAN_DIR}"

# fetch <url> <out>: download to .part (resumed if interrupted) then rename.
# Some cerebro nodes refuse https to EBI hosts, so an https URL is retried over http.
fetch() { [[ -s "$2" ]] && return 0; log "downloading $(basename "$2")"
          local u
          for u in "$1" "${1/#https:/http:}"; do
            curl -sSfL --retry 5 --connect-timeout 30 -C - "$u" -o "$2.part" && { mv "$2.part" "$2"; return 0; }
            log "  failed: $u"
          done
          echo "ERROR: could not download $1 from $(hostname)" >&2; return 1; }
# list <url>: directory listing, https then http
list() { curl -sSfL --connect-timeout 30 "$1" 2>/dev/null || curl -sSfL --connect-timeout 30 "${1/#https:/http:}"; }
# gunz <file.gz> <out>: decompress once, via .part
gunz() { [[ -s "$2" ]] && return 0; gzip -dc "$1" > "$2.part" && mv "$2.part" "$2" && rm -f "$1"; }

# ---- 1. Swiss-Prot ------------------------------------------------------------------------
UNIPROT=https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete
fetch "${UNIPROT}/uniprot_sprot.fasta.gz" "${SWISSPROT_FA}.gz" ||   # Expasy mirror if UniProt is unreachable
  fetch "https://ftp.expasy.org/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz" "${SWISSPROT_FA}.gz"
gunz "${SWISSPROT_FA}.gz" "${SWISSPROT_FA}"
log "Swiss-Prot: $(grep -c '^>' "${SWISSPROT_FA}") sequences"

# ---- 2. eggNOG-mapper data (direct download; download_eggnog_data.py in 2.1.12 points to a dead host)
EGG=http://eggnog5.embl.de/download/emapperdb-5.0.2
cd "${EGGNOG_DATA_DIR}"
fetch "${EGG}/eggnog.db.gz" eggnog.db.gz;                     gunz eggnog.db.gz eggnog.db
fetch "${EGG}/eggnog_proteins.dmnd.gz" eggnog_proteins.dmnd.gz; gunz eggnog_proteins.dmnd.gz eggnog_proteins.dmnd
if [[ ! -s eggnog.taxa.db ]]; then
  fetch "${EGG}/eggnog.taxa.tar.gz" eggnog.taxa.tar.gz && tar -xzf eggnog.taxa.tar.gz && rm -f eggnog.taxa.tar.gz
fi
need eggnog.db eggnog_proteins.dmnd eggnog.taxa.db
log "eggNOG data ready in ${EGGNOG_DATA_DIR}"

# ---- 3. OMArk database -----------------------------------------------------------------
fetch https://omabrowser.org/All/LUCA.h5 "${OMARK_DB}"
log "OMArk database: $(du -h "${OMARK_DB}" | cut -f1)"

# ---- 4. InterProScan ---------------------------------------------------------------------
ips_ok() { interproscan.sh --version >/dev/null 2>&1; }
if [[ -x "${INTERPROSCAN_DIR}/interproscan.sh" && -e "${INTERPROSCAN_DIR}/.setup_done" ]]; then
  log "InterProScan already installed in ${INTERPROSCAN_DIR}"
elif [[ -n "${INTERPROSCAN_MODULE}" ]] && module load "${INTERPROSCAN_MODULE}" 2>/dev/null && ips_ok; then
  log "InterProScan: using module ${INTERPROSCAN_MODULE} ($(interproscan.sh --version 2>&1 | grep -m1 -i version))"
  module unload "${INTERPROSCAN_MODULE}" 2>/dev/null || true
else
  use_env "${ENV_FUNC}"                       # provides java (>=11) and python3
  command -v java >/dev/null || conda install -y -q -c conda-forge 'openjdk>=11,<22'
  IPS_FTP=https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5
  V=$(list "${IPS_FTP}/" | grep -oE '5\.[0-9]+-[0-9]+\.[0-9]+' | sort -t- -k2,2n -u | tail -1 || true)
  V="${V:-5.78-109.0}"
  log "installing InterProScan ${V} (about 7 GB download, ~25 GB unpacked) into ${INTERPROSCAN_DIR}"
  cd "${INTERPROSCAN_DIR}"
  fetch "${IPS_FTP}/${V}/interproscan-${V}-64-bit.tar.gz" ips.tar.gz
  tar -xzf ips.tar.gz --strip-components=1 && rm -f ips.tar.gz
  python3 setup.py -f interproscan.properties        # index the member-database HMMs
  touch .setup_done
  log "InterProScan ${V} installed"
fi
log "setup func finished"
