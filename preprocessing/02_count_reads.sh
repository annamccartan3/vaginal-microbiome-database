#!/usr/bin/env bash
# =============================================================================
# 02_count_reads.sh - count reads in each forward and reverse FASTQ file
#
# Usage:
#   02_count_reads.sh -p <project> [-i <dir>] [-o <file.tsv>]
# Input (default): the Cutadapt output if RUN_CUTADAPT=true, else the raw reads.
# Output (default ${WORK_DIR}/<project>/reports/<project>_orig_seqs.tsv):
#   tab-separated, with a header: sample, r1_reads, r2_reads
#
# The same counts are used by 04_filter_depth.sh, which reads this table if it
# exists instead of counting again.
# =============================================================================
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib/common.sh"

usage() {
  cat >&2 <<EOF
Usage: $(basename "$0") -p <project> [-i in_dir] [-o out_file.tsv]
EOF
}

load_config
parse_step_args "$@"

if [[ -z "$IN_DIR" ]]; then
  if [[ "$RUN_CUTADAPT" == true ]]; then IN_DIR="$CUTADAPT_DIR"; else IN_DIR="$RAW_DIR"; fi
fi
OUT_FILE="${OUT_DIR:-$REPORT_DIR/${PROJECT}_orig_seqs.tsv}"
mkdir -p "$(dirname "$OUT_FILE")"

mapfile -t SAMPLES < <(list_paired_samples "$IN_DIR")
N=${#SAMPLES[@]}
[[ "$N" -gt 0 ]] || die "no paired samples in $IN_DIR"

printf 'sample\tr1_reads\tr2_reads\n' > "$OUT_FILE"
IDX=0
for samp in "${SAMPLES[@]}"; do
  IDX=$((IDX + 1))
  r1=$(count_reads "$IN_DIR/$samp$R1_SUFFIX")
  r2=$(count_reads "$IN_DIR/$samp$R2_SUFFIX")
  printf '%s\t%s\t%s\n' "$samp" "$r1" "$r2" >> "$OUT_FILE"
  log "[$IDX/$N] $samp: $r1 / $r2 reads"
done

log "read counts written to $OUT_FILE"
