#!/usr/bin/env bash
# =============================================================================
# run_example.sh - run the whole workflow on the synthetic example data
#
# Two commands, each in its own conda environment (README.md, "Setup"):
#
#   conda activate preproc
#   bash example/run_example.sh preprocess   # databases + pre-processing
#
#   conda activate ranalysis
#   bash example/run_example.sh analysis     # R analysis
#
# preprocess
#   1. Builds the example databases (scripts/build_example_databases.sh).
#   2. Links each run's reads into example/output/work/<BioProject>/raw/, in
#      place of the SRA download step.
#   3. Runs preprocessing/run_pipeline.sh for the four example BioProjects,
#      from raw-read QC to the Bracken reports.
# analysis
#   4. Runs the R analysis (run_all.R) on those Bracken reports and
#      example/samples.tsv: conversion to phyloseq, database construction,
#      figures and tables.
#
# All output goes to example/output/ (ignored by git); delete the folder to
# start again. Settings: example/example_config.sh. Runtime is a few minutes
# on a laptop.
# =============================================================================
set -euo pipefail
EXAMPLE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$EXAMPLE_DIR/.." && pwd)"
export PREPROC_CONFIG="$EXAMPLE_DIR/example_config.sh"
source "$REPO/preprocessing/lib/common.sh"
load_config

usage() {
  cat >&2 <<EOF
Usage: bash example/run_example.sh preprocess|analysis
  preprocess  databases + pre-processing (in the preproc environment)
  analysis    R analysis (in the ranalysis environment), after preprocess
EOF
}
MODE="${1:-}"
case "$MODE" in
  preprocess|analysis) ;;
  -h|--help) usage; exit 0 ;;
  *) usage; die "give preprocess or analysis" ;;
esac

METADATA="$EXAMPLE_DIR/samples.tsv"
PROJECT_LIST="$EXAMPLE_OUT/projects.txt"
mkdir -p "$EXAMPLE_OUT"

# BioProjects in the example metadata (column "bioproject").
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "bioproject") c = i; next }
            { print $c }' "$METADATA" | sort -u > "$PROJECT_LIST"

if [[ "$MODE" == preprocess ]]; then
  banner "example: databases"
  bash "$EXAMPLE_DIR/scripts/build_example_databases.sh"

  banner "example: linking reads"
  while read -r prj; do
    project_dirs "$prj"
    mkdir -p "$RAW_DIR"
    for f in "$EXAMPLE_DIR/reads/$prj"/*.fastq.gz; do
      ln -sf "$f" "$RAW_DIR/"
    done
    log "$prj: $(find "$RAW_DIR" -name '*.fastq.gz' | wc -l | tr -d ' ') read files in $RAW_DIR"
  done < "$PROJECT_LIST"

  # Every step except the SRA download.
  bash "$REPO/preprocessing/run_pipeline.sh" --projects "$PROJECT_LIST" \
    --steps inspect_raw,cutadapt,count,filter,kneaddata,inspect_qf,classify

  banner "example: pre-processing finished"
  log "Bracken reports: $WORK_DIR/<BioProject>/kraken/bracken/"
  log "next: conda activate ranalysis; bash example/run_example.sh analysis"
fi

if [[ "$MODE" == analysis ]]; then
  banner "example: R analysis"
  require_cmd Rscript kraken-biom
  compgen -G "$WORK_DIR/*/kraken/bracken/*_bracken.kreport" >/dev/null \
    || die "no Bracken reports in $WORK_DIR (run first: bash example/run_example.sh preprocess)"
  # The R code reads its paths from VMB_* variables (R/00_setup.R). R gives
  # .Renviron files priority over the shell environment, so the example paths
  # are written to their own Renviron file, used instead of the repository's
  # .Renviron (which may point at the real data). ~/.Renviron is copied in first
  # so that settings such as R_LIBS_USER still apply.
  RENVIRON="$EXAMPLE_OUT/example.Renviron"
  { [[ -f "$HOME/.Renviron" ]] && cat "$HOME/.Renviron"
    printf 'VMB_BRACKEN_DIR=%s\nVMB_DATA_DIR=%s\nVMB_RESULT_DIR=%s\nVMB_METADATA=%s\n' \
      "$WORK_DIR" "$EXAMPLE_OUT/data" "$EXAMPLE_OUT/results" "$METADATA"
  } > "$RENVIRON"
  ( cd "$REPO" && R_ENVIRON_USER="$RENVIRON" Rscript run_all.R )

  banner "example: R analysis finished"
  log "figures: $EXAMPLE_OUT/results/figures/, tables: $EXAMPLE_OUT/results/tables/"
fi
