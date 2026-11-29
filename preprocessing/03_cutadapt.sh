#!/usr/bin/env bash
# =============================================================================
# 03_cutadapt.sh - remove adapters and reads with many N bases (Cutadapt)
#
# For each read pair:
#   -a/-A file:<adapters>  remove 3' adapters from forward/reverse reads
#                          (only if CUTADAPT_ADAPTERS is set)
#   --max-n                discard reads with more than CUTADAPT_MAX_N N bases
#   -n                     remove each adapter at most CUTADAPT_TIMES times
#   -e                     maximum adapter-matching error rate
#   -m                     discard reads shorter than CUTADAPT_MIN_LENGTH
# Pairs are kept or discarded together.
#
# Usage:
#   03_cutadapt.sh -p <project> [-i <dir>] [-o <dir>]
# Input  (default ${WORK_DIR}/<project>/raw/):      <sample>_1/_2.fastq.gz
# Output (default ${WORK_DIR}/<project>/cutadapt/): <sample>_cutadapt_1/_2.fastq.gz
#                                                   logs/<sample>.log
# The "_cutadapt" suffix is kept in sample names downstream; the R code removes
# it (SAMPLE_NAME_SUFFIX in R/00_setup.R).
#
# Requires: cutadapt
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
activate_env "$ENV_CUTADAPT"
require_cmd cutadapt

IN_DIR="${IN_DIR:-$RAW_DIR}"
OUT_DIR="${OUT_DIR:-$CUTADAPT_DIR}"
mkdir -p "$OUT_DIR/logs"

# Adapter options (empty array if no adapter file is configured).
ADAPTER_OPTS=()
if [[ -n "$CUTADAPT_ADAPTERS" ]]; then
  [[ -f "$CUTADAPT_ADAPTERS" ]] || die "adapter file not found: $CUTADAPT_ADAPTERS"
  ADAPTER_OPTS=(-a "file:$CUTADAPT_ADAPTERS" -A "file:$CUTADAPT_ADAPTERS")
else
  warn "CUTADAPT_ADAPTERS is empty: filtering on N content and length only"
fi

mapfile -t SAMPLES < <(list_paired_samples "$IN_DIR")
N=${#SAMPLES[@]}
[[ "$N" -gt 0 ]] || die "no paired samples in $IN_DIR"

IDX=0
for samp in "${SAMPLES[@]}"; do
  IDX=$((IDX + 1))
  out_samp="${samp}_cutadapt"
  log "[$IDX/$N] cutadapt: $samp"
  cutadapt \
    "${ADAPTER_OPTS[@]}" \
    -o "$OUT_DIR/${out_samp}${R1_SUFFIX}" \
    -p "$OUT_DIR/${out_samp}${R2_SUFFIX}" \
    -j "$CUTADAPT_THREADS" \
    --max-n "$CUTADAPT_MAX_N" \
    -n "$CUTADAPT_TIMES" \
    -e "$CUTADAPT_ERROR_RATE" \
    -m "$CUTADAPT_MIN_LENGTH" \
    "$IN_DIR/$samp$R1_SUFFIX" "$IN_DIR/$samp$R2_SUFFIX" \
    > "$OUT_DIR/logs/$samp.log"
done

log "cutadapt complete: $N samples written to $OUT_DIR"
