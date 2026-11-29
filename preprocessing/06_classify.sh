#!/usr/bin/env bash
# =============================================================================
# 06_classify.sh - taxonomic classification (Kraken 2) and abundance
#                  re-estimation (Bracken)
#
# For each quality-filtered sample:
#   1. repair.sh (BBTools) re-pairs the KneadData output into R1, R2 and
#      singleton reads.
#   2. fuse.sh joins each pair into one read, R1 + "N" + reverse complement of
#      R2 (pad=1), so a pair is classified as a single sequence.
#   3. Fused pairs and singletons are combined and classified with Kraken 2
#      (confidence KRAKEN_CONFIDENCE, report including zero-count taxa).
#   4. Samples with fewer than MIN_CLASSIFIED_READS classified reads are moved
#      to kraken/low_reads/ and not passed to Bracken.
#   5. Bracken re-estimates abundances at BRACKEN_LEVEL.
# Finally, the percentage of classified reads per sample is tabulated and, if
# combine_bracken_outputs.py is available, the Bracken reports are merged.
#
# Usage:
#   06_classify.sh -p <project> [-i <dir>] [-o <dir>]
# Input  (default ${WORK_DIR}/<project>/kneaddata/): <sample>.fastq.gz
# Output (default ${WORK_DIR}/<project>/kraken/):
#   <sample>.kreport, <sample>.log        Kraken 2 report and log
#   bracken/<sample>.breport              Bracken abundance table
#   bracken/<sample>_bracken.kreport      Bracken-adjusted Kraken-style report
#   Kraken2_classifications.txt           SampleID, % classified reads
#   bracken/Bracken_combined.txt          all samples (if the merge script exists)
#
# Requires: repair.sh and fuse.sh (BBTools), kraken2, bracken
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
activate_env "$ENV_CLASSIFY"
require_set KRAKEN_DB
require_cmd kraken2 "$REPAIR_SH" "$FUSE_SH" "$BRACKEN"
kraken_db_ok || die "no Kraken 2 database in $KRAKEN_DB (see databases/README.md)"
[[ -f "$(bracken_kmer_file)" ]] \
  || die "Bracken file not found: $(bracken_kmer_file) (check BRACKEN_READ_LENGTH in config.sh)"

IN_DIR="${IN_DIR:-$QF_DIR}"
OUT_DIR="${OUT_DIR:-$KRAKEN_DIR}"
BRACKEN_DIR="$OUT_DIR/bracken"
LOW_DIR="$OUT_DIR/low_reads"
TMP_DIR="$PRJ_DIR/.classify_tmp"
mkdir -p "$OUT_DIR" "$BRACKEN_DIR" "$TMP_DIR"

# Java memory for repair.sh and fuse.sh. BBTools sizes it from the free memory
# it detects, which can come out at a few MB on virtual machines (warning
# "Detected memory too low"), making both tools extremely slow; BBTOOLS_MEMORY
# in config.sh sets it explicitly.
BB_OPTS=()
[[ -n "${BBTOOLS_MEMORY:-}" ]] && BB_OPTS+=("-Xmx${BBTOOLS_MEMORY}")

KRAKEN_OPTS=(--db "$KRAKEN_DB" --threads "$THREADS" --confidence "$KRAKEN_CONFIDENCE" --report-zero-counts)
[[ "$KRAKEN_MEMORY_MAPPING" == true ]] && KRAKEN_OPTS+=(--memory-mapping)

# Samples = KneadData final outputs (contaminant read files are excluded).
mapfile -t SAMPLES < <(
  find "$IN_DIR" -maxdepth 1 -name '*.fastq.gz' ! -name '*contam*' -printf '%f\n' \
    | sed 's/\.fastq\.gz$//' | sort
)
N=${#SAMPLES[@]}
[[ "$N" -gt 0 ]] || die "no .fastq.gz files in $IN_DIR"

IDX=0
for samp in "${SAMPLES[@]}"; do
  IDX=$((IDX + 1))
  log "[$IDX/$N] classifying $samp"
  t="$TMP_DIR/$samp"

  # 1. Re-pair reads (KneadData's concatenated output mixes pairs and orphans).
  "$REPAIR_SH" ${BB_OPTS[@]+"${BB_OPTS[@]}"} in="$IN_DIR/$samp.fastq.gz" \
    out1="${t}_R1.fastq.gz" out2="${t}_R2.fastq.gz" outs="${t}_singleton.fastq.gz" \
    repair overwrite=t

  # 2. Fuse each pair with a single N (R2 is reverse-complemented by default).
  "$FUSE_SH" ${BB_OPTS[@]+"${BB_OPTS[@]}"} in1="${t}_R1.fastq.gz" in2="${t}_R2.fastq.gz" \
    out="${t}_merged.fastq.gz" pad=1 fusepairs=t overwrite=t

  # 3. Fused pairs + singletons -> Kraken 2. Per-read output is not kept.
  cat "${t}_merged.fastq.gz" "${t}_singleton.fastq.gz" > "${t}_final.fastq.gz"
  kraken2 "${KRAKEN_OPTS[@]}" \
    --report "$OUT_DIR/$samp.kreport" \
    --output /dev/null \
    "${t}_final.fastq.gz" 2>&1 | tee "$OUT_DIR/$samp.log"
  rm -f "${t}"_*.fastq.gz

  # 4. Root clade read count = line 2, column 2 of the report
  #    (line 1 is "unclassified" because of --report-zero-counts).
  root_reads=$(sed -n '2p' "$OUT_DIR/$samp.kreport" | cut -f2)
  if (( ${root_reads:-0} < MIN_CLASSIFIED_READS )); then
    warn "$samp has ${root_reads:-0} classified reads (< $MIN_CLASSIFIED_READS); moved to low_reads/"
    mkdir -p "$LOW_DIR"
    mv "$OUT_DIR/$samp.kreport" "$OUT_DIR/$samp.log" "$LOW_DIR/"
    continue
  fi

  # 5. Bracken re-estimation.
  "$BRACKEN" -d "$KRAKEN_DB" \
    -i "$OUT_DIR/$samp.kreport" \
    -o "$BRACKEN_DIR/$samp.breport" \
    -w "$BRACKEN_DIR/${samp}_bracken.kreport" \
    -r "$BRACKEN_READ_LENGTH" \
    -l "$BRACKEN_LEVEL" \
    -t "$BRACKEN_THRESHOLD"
done
rm -rf "$TMP_DIR"

# ---- Percentage of classified reads per sample ------------------------------------------
# Line 1 of each report is the unclassified percentage; classified = 100 - that.
STATS="$OUT_DIR/Kraken2_classifications.txt"
printf 'SampleID\tClassification\n' > "$STATS"
shopt -s nullglob
for rep in "$OUT_DIR"/*.kreport; do
  samp="$(basename "$rep" .kreport)"
  unclassified=$(head -n 1 "$rep" | cut -f1 | tr -d ' ')
  awk -v s="$samp" -v u="$unclassified" 'BEGIN { printf "%s\t%.2f\n", s, 100 - u }' >> "$STATS"
done
BRACKEN_REPORTS=("$BRACKEN_DIR"/*.breport)
shopt -u nullglob
log "classification percentages written to $STATS"

# ---- Merge Bracken reports (optional) ------------------------------------------------------
if command -v "$COMBINE_BRACKEN" >/dev/null 2>&1 && [[ ${#BRACKEN_REPORTS[@]} -gt 0 ]]; then
  "$COMBINE_BRACKEN" --files "${BRACKEN_REPORTS[@]}" -o "$BRACKEN_DIR/Bracken_combined.txt"
  log "combined Bracken table: $BRACKEN_DIR/Bracken_combined.txt"
fi

log "classification complete for $PROJECT"
