#!/usr/bin/env bash
# =============================================================================
# 04_filter_depth.sh - keep samples within the read-count limits
#
# A sample passes if BOTH its forward and reverse files have more than
# MIN_READS and fewer than MAX_READS reads. Samples below the lower limit carry
# too little taxonomic information; samples above the upper limit are costly to
# process. Passing samples are linked (not copied) into the output folder.
#
# Usage:
#   04_filter_depth.sh -p <project> [-i <dir>] [-o <dir>] [-c <counts.tsv>]
# Input (default): the Cutadapt output if RUN_CUTADAPT=true, else the raw reads.
# Counts: read from -c, or from the 02_count_reads.sh table if it exists,
#         otherwise counted here.
# Output (default ${WORK_DIR}/<project>/depth_pass/): links to passing files
#   ${WORK_DIR}/<project>/reports/<project>_depth_filter.tsv:
#   sample, r1_reads, r2_reads, status (pass | below_min | above_max)
# =============================================================================
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib/common.sh"

usage() {
  cat >&2 <<EOF
Usage: $(basename "$0") -p <project> [-i in_dir] [-o out_dir] [-c counts.tsv]
EOF
}

COUNTS=""
ARGS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    -c|--counts) COUNTS="$2"; shift 2 ;;
    *) ARGS+=("$1"); shift ;;
  esac
done

load_config
parse_step_args "${ARGS[@]}"

if [[ -z "$IN_DIR" ]]; then
  if [[ "$RUN_CUTADAPT" == true ]]; then IN_DIR="$CUTADAPT_DIR"; else IN_DIR="$RAW_DIR"; fi
fi
OUT_DIR="${OUT_DIR:-$DEPTH_DIR}"
COUNTS="${COUNTS:-$REPORT_DIR/${PROJECT}_orig_seqs.tsv}"
SUMMARY="$REPORT_DIR/${PROJECT}_depth_filter.tsv"
mkdir -p "$OUT_DIR" "$REPORT_DIR"
IN_ABS="$(cd "$IN_DIR" && pwd)"

mapfile -t SAMPLES < <(list_paired_samples "$IN_DIR")
N=${#SAMPLES[@]}
[[ "$N" -gt 0 ]] || die "no paired samples in $IN_DIR"

# Look up counts from the 02 table when available.
declare -A R1_COUNT=() R2_COUNT=()
if [[ -f "$COUNTS" ]]; then
  log "using read counts from $COUNTS"
  while IFS=$'\t' read -r s r1 r2; do
    [[ "$s" == "sample" ]] && continue
    R1_COUNT["$s"]="$r1"; R2_COUNT["$s"]="$r2"
  done < "$COUNTS"
fi

printf 'sample\tr1_reads\tr2_reads\tstatus\n' > "$SUMMARY"
N_PASS=0 IDX=0
for samp in "${SAMPLES[@]}"; do
  IDX=$((IDX + 1))
  r1="${R1_COUNT[$samp]:-$(count_reads "$IN_DIR/$samp$R1_SUFFIX")}"
  r2="${R2_COUNT[$samp]:-$(count_reads "$IN_DIR/$samp$R2_SUFFIX")}"

  if (( r1 > MIN_READS && r2 > MIN_READS && r1 < MAX_READS && r2 < MAX_READS )); then
    status="pass"
    ln -sf "$IN_ABS/$samp$R1_SUFFIX" "$OUT_DIR/$samp$R1_SUFFIX"
    ln -sf "$IN_ABS/$samp$R2_SUFFIX" "$OUT_DIR/$samp$R2_SUFFIX"
    N_PASS=$((N_PASS + 1))
  elif (( r1 <= MIN_READS || r2 <= MIN_READS )); then
    status="below_min"
    log "$samp dropped (not above $MIN_READS reads)"
  else
    status="above_max"
    log "$samp dropped (not below $MAX_READS reads)"
  fi
  printf '%s\t%s\t%s\t%s\n' "$samp" "$r1" "$r2" "$status" >> "$SUMMARY"
  log "[$IDX/$N] filtered"
done

log "$N_PASS of $N samples passed; summary in $SUMMARY"
