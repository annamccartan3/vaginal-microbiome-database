#!/usr/bin/env bash
# =============================================================================
# 05_kneaddata.sh - remove contaminant reads and trim low-quality bases
#
# KneadData aligns reads with Bowtie 2 against each database in KNEADDATA_DBS
# (human, PhiX and a synthetic vector in the thesis; databases/README.md
# explains how to get them) and removes matching reads, then runs Trimmomatic:
#   ILLUMINACLIP  adapter clipping with TRIMMOMATIC_ADAPTERS
#   SLIDINGWINDOW:5:22  cut once the mean quality in a 5-base window drops below 22
#   MINLEN:60     drop reads shorter than 60 bases
#   AVGQUAL:25    drop reads with mean quality below 25
# (TRIMMOMATIC_STEPS in config.sh). Tandem-repeat removal (TRF) is bypassed.
# --cat-final-output writes all surviving reads (pairs and orphans) of a sample
# to one FASTQ; 06_classify.sh re-pairs them.
#
# Usage:
#   05_kneaddata.sh -p <project> [-i <dir>] [-o <dir>]
# Input  (default ${WORK_DIR}/<project>/depth_pass/)
# Output (default ${WORK_DIR}/<project>/kneaddata/):
#   <sample>.fastq.gz, <sample>.log, Kneaddata_summary.txt,
#   skipped_empty.txt (samples skipped because a file was < MIN_FILE_BYTES)
#
# Requires: kneaddata (with bowtie2 and Trimmomatic), pigz or gzip
# =============================================================================
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib/common.sh"

usage() {
  cat >&2 <<EOF
Usage: $(basename "$0") -p <project> [-i in_dir] [-o out_dir]
EOF
}

load_config
parse_step_args "$@"
activate_env "$ENV_KNEADDATA"
require_cmd kneaddata kneaddata_read_count_table
require_set TRIMMOMATIC_ADAPTERS
TRIM_DIR="$(trimmomatic_dir)" \
  || die "Trimmomatic not found: install it or set TRIMMOMATIC_DIR in config.sh"
[[ -f "$TRIMMOMATIC_ADAPTERS" ]] || die "adapter file not found: $TRIMMOMATIC_ADAPTERS"

# One -db option per database, each resolved to its Bowtie 2 index prefix
# (an entry may be a folder holding one index; see bt2_prefix in lib/common.sh).
DB_OPTS=()
for db in "${KNEADDATA_DBS[@]}"; do
  [[ "$db" != *"<"* ]] || die "set KNEADDATA_DBS in config.sh"
  prefix="$(bt2_prefix "$db")" \
    || die "no single Bowtie 2 index found at $db (see databases/README.md, or run 'bash setup.sh' to check)"
  log "decontamination index: $prefix"
  DB_OPTS+=(-db "$prefix")
done

IN_DIR="${IN_DIR:-$DEPTH_DIR}"
OUT_DIR="${OUT_DIR:-$QF_DIR}"
TMP_DIR="$PRJ_DIR/.kneaddata_tmp"
mkdir -p "$OUT_DIR" "$TMP_DIR"

# The adapter path is expanded here so Trimmomatic receives an absolute path.
TRIM_OPTS="ILLUMINACLIP:${TRIMMOMATIC_ADAPTERS}:${ILLUMINACLIP_SETTINGS} ${TRIMMOMATIC_STEPS}"

# ---- 1. Skip samples with an empty (or near-empty) read file -----------------------
mapfile -t ALL_SAMPLES < <(list_paired_samples "$IN_DIR")
SAMPLES=()
: > "$OUT_DIR/skipped_empty.txt"
for samp in "${ALL_SAMPLES[@]}"; do
  size1=$(stat -L --format=%s "$IN_DIR/$samp$R1_SUFFIX")
  size2=$(stat -L --format=%s "$IN_DIR/$samp$R2_SUFFIX")
  if (( size1 < MIN_FILE_BYTES || size2 < MIN_FILE_BYTES )); then
    warn "$samp has a file below $MIN_FILE_BYTES bytes; skipped"
    echo "$samp" >> "$OUT_DIR/skipped_empty.txt"
  else
    SAMPLES+=("$samp")
  fi
done
N=${#SAMPLES[@]}
[[ "$N" -gt 0 ]] || die "no usable paired samples in $IN_DIR"

# ---- 2. Run KneadData per sample -------------------------------------------------------
IDX=0
for samp in "${SAMPLES[@]}"; do
  IDX=$((IDX + 1))
  if [[ -s "$OUT_DIR/$samp.fastq.gz" ]]; then
    log "[$IDX/$N] $samp already processed; skipped"
    continue
  fi
  log "[$IDX/$N] kneaddata: $samp"

  kneaddata \
    --input1 "$IN_DIR/$samp$R1_SUFFIX" \
    --input2 "$IN_DIR/$samp$R2_SUFFIX" \
    --output "$TMP_DIR" \
    "${DB_OPTS[@]}" \
    --output-prefix "$samp" \
    --log "$TMP_DIR/$samp.log" \
    --threads "$KNEADDATA_THREADS" \
    --max-memory "$KNEADDATA_MAX_MEMORY" \
    --trimmomatic "$TRIM_DIR" \
    --trimmomatic-options="$TRIM_OPTS" \
    --remove-intermediate-output \
    --cat-final-output \
    --bypass-trf

  compress "$TMP_DIR/$samp.fastq"
  mv "$TMP_DIR/$samp.fastq.gz" "$OUT_DIR/$samp.fastq.gz"
  mv "$TMP_DIR/$samp.log" "$OUT_DIR/$samp.log"
  rm -rf "${TMP_DIR:?}/${samp}"*
done
rm -rf "$TMP_DIR"

# ---- 3. Read counts at each KneadData stage (parsed from the logs) -------------------
log "generating KneadData read-count table"
kneaddata_read_count_table --input "$OUT_DIR" --output "$OUT_DIR/Kneaddata_summary.txt"

log "kneaddata complete: $N samples in $OUT_DIR"
