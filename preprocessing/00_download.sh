#!/usr/bin/env bash
# =============================================================================
# 00_download.sh - download paired-end FASTQ files from the NCBI SRA
#
# NOTE: no download script was kept from the thesis work; this step is a
# reconstruction of the method described in the thesis (Entrez Direct to list
# runs, SRA Toolkit to fetch them). Check it against your own records before
# relying on it to reproduce sample counts exactly.
#
# Usage:
#   00_download.sh -p <BioProject>                  list runs with Entrez Direct
#   00_download.sh -p <BioProject> -a runs.txt      use a list of run accessions
#                                                   (one per line, e.g. SRR1944673)
# Output (default ${WORK_DIR}/<project>/raw/):
#   <run>_1.fastq.gz, <run>_2.fastq.gz      paired reads
#   unpaired/                               runs without two mate files
#   accessions.txt                          the runs that were requested
#
# Requires: esearch/efetch (Entrez Direct; only without -a), prefetch and
# fasterq-dump (SRA Toolkit), pigz or gzip.
# =============================================================================
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib/common.sh"

usage() {
  cat >&2 <<EOF
Usage: $(basename "$0") -p <BioProject> [-a runs.txt] [-o out_dir]
  -p  BioProject accession (used for the output folder and, without -a,
      to list paired-end runs with Entrez Direct)
  -a  file of run accessions, one per line
  -o  output folder (default: \${WORK_DIR}/<project>/raw)
EOF
}

PROJECT="" ACCESSIONS="" OUT_DIR=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    -p|--project)    PROJECT="$2"; shift 2 ;;
    -a|--accessions) ACCESSIONS="$2"; shift 2 ;;
    -o|--output)     OUT_DIR="$2"; shift 2 ;;
    -h|--help)       usage; exit 0 ;;
    *) usage; die "unknown argument: $1" ;;
  esac
done
[[ -n "$PROJECT" ]] || { usage; die "--project is required"; }

load_config
project_dirs "$PROJECT"
OUT_DIR="${OUT_DIR:-$RAW_DIR}"
activate_env "$ENV_DOWNLOAD"
require_cmd prefetch fasterq-dump
[[ -n "$NCBI_API_KEY" ]] && export NCBI_API_KEY

mkdir -p "$OUT_DIR/unpaired"
ACC_FILE="$OUT_DIR/accessions.txt"

# ---- 1. Which runs? ------------------------------------------------------------
if [[ -n "$ACCESSIONS" ]]; then
  grep -v '^[[:space:]]*$' "$ACCESSIONS" | tr -d '\r' > "$ACC_FILE"
else
  # List the paired-end runs of the BioProject from the SRA run table.
  require_cmd esearch efetch
  log "listing paired-end runs for $PROJECT with Entrez Direct"
  esearch -db sra -query "$PROJECT" \
    | efetch -format runinfo \
    | awk -F',' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
                 $col["Run"] != "" && $col["LibraryLayout"] == "PAIRED" { print $col["Run"] }' \
    | sort -u > "$ACC_FILE"
fi
N_RUNS=$(wc -l < "$ACC_FILE")
[[ "$N_RUNS" -gt 0 ]] || die "no runs found for $PROJECT"
log "$N_RUNS runs to download into $OUT_DIR"

# ---- 2. Download and convert each run --------------------------------------------
TMP_DIR="$OUT_DIR/.sra_tmp"
mkdir -p "$TMP_DIR"
IDX=0
while read -r run; do
  IDX=$((IDX + 1))
  if [[ -e "$OUT_DIR/${run}${R1_SUFFIX}" && -e "$OUT_DIR/${run}${R2_SUFFIX}" ]]; then
    log "[$IDX/$N_RUNS] $run already downloaded; skipped"
    continue
  fi
  log "[$IDX/$N_RUNS] downloading $run"
  prefetch "$run" -O "$TMP_DIR"
  # --split-files writes <run>_1.fastq and <run>_2.fastq for paired runs.
  fasterq-dump "$TMP_DIR/$run" --split-files --threads "$THREADS" \
    --temp "$TMP_DIR" -O "$TMP_DIR"

  if [[ -e "$TMP_DIR/${run}_1.fastq" && -e "$TMP_DIR/${run}_2.fastq" ]]; then
    compress "$TMP_DIR/${run}_1.fastq" "$TMP_DIR/${run}_2.fastq"
    mv "$TMP_DIR/${run}_1.fastq.gz" "$OUT_DIR/${run}${R1_SUFFIX}"
    mv "$TMP_DIR/${run}_2.fastq.gz" "$OUT_DIR/${run}${R2_SUFFIX}"
  else
    # Not properly paired: keep whatever was produced, out of the main folder.
    warn "$run did not produce two mate files; moved to unpaired/"
    shopt -s nullglob
    for f in "$TMP_DIR/${run}"*.fastq; do compress "$f"; mv "$f.gz" "$OUT_DIR/unpaired/"; done
    shopt -u nullglob
  fi
  rm -rf "${TMP_DIR:?}/$run" "$TMP_DIR/${run}"*.fastq
done < "$ACC_FILE"
rm -rf "$TMP_DIR"

log "download complete: $(list_paired_samples "$OUT_DIR" | wc -l) paired samples in $OUT_DIR"
