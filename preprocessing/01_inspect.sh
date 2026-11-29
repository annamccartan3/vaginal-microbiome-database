#!/usr/bin/env bash
# =============================================================================
# 01_inspect.sh - quality reports with FastQC, summarised per project by MultiQC
#
# Run on the raw reads before filtering and again on the KneadData output to
# confirm that adapters and low-quality regions were removed.
#
# Usage:
#   01_inspect.sh -p <project> --stage raw     inspect ${WORK_DIR}/<project>/raw
#   01_inspect.sh -p <project> --stage qf      inspect ${WORK_DIR}/<project>/kneaddata
#   01_inspect.sh -p <project> -i <dir> [-o <dir>]
# Output (default ${WORK_DIR}/<project>/reports/):
#   <project>_multiqc_report.html       (raw)
#   QF_<project>_multiqc_report.html    (quality-filtered)
#   fastqc_<stage>/                     per-file FastQC reports (deleted after
#                                       MultiQC if KEEP_FASTQC_REPORTS=false)
#
# Requires: fastqc, multiqc
# =============================================================================
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib/common.sh"

usage() {
  cat >&2 <<EOF
Usage: $(basename "$0") -p <project> [--stage raw|qf] [-i in_dir] [-o out_dir]
  --stage raw  inspect raw reads (default)
  --stage qf   inspect quality-filtered (KneadData) reads
EOF
}

STAGE="raw"
ARGS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --stage) STAGE="$2"; shift 2 ;;
    *) ARGS+=("$1"); shift ;;
  esac
done

load_config
parse_step_args "${ARGS[@]}"
activate_env "$ENV_FASTQC"
require_cmd fastqc multiqc

case "$STAGE" in
  raw) IN_DIR="${IN_DIR:-$RAW_DIR}"; REPORT_NAME="${PROJECT}_multiqc_report.html" ;;
  qf)  IN_DIR="${IN_DIR:-$QF_DIR}";  REPORT_NAME="QF_${PROJECT}_multiqc_report.html" ;;
  *)   die "--stage must be raw or qf" ;;
esac
OUT_DIR="${OUT_DIR:-$REPORT_DIR}"
FASTQC_DIR="$OUT_DIR/fastqc_$STAGE"
mkdir -p "$FASTQC_DIR"

shopt -s nullglob
FILES=("$IN_DIR"/*.fastq.gz)
shopt -u nullglob
[[ ${#FILES[@]} -gt 0 ]] || die "no .fastq.gz files in $IN_DIR"
log "${#FILES[@]} files to inspect in $IN_DIR"

fastqc "${FILES[@]}" --threads "$THREADS" --outdir "$FASTQC_DIR"
multiqc "$FASTQC_DIR" --force --outdir "$OUT_DIR" --filename "$REPORT_NAME"

# The MultiQC report holds the FastQC results of every file, so the per-file
# reports can be deleted to save disk space.
if [[ "${KEEP_FASTQC_REPORTS:-true}" == false ]]; then
  rm -rf "$FASTQC_DIR"
  log "per-file FastQC reports deleted (KEEP_FASTQC_REPORTS=false)"
fi

log "MultiQC report: $OUT_DIR/$REPORT_NAME"
