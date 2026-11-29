#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh - run the pre-processing steps for one or more BioProjects
#
# Steps (run in this order; choose a subset with --steps):
#   download     00  download paired reads from the SRA
#   inspect_raw  01  FastQC/MultiQC on the raw reads
#   cutadapt     03  adapter and N removal (skipped if RUN_CUTADAPT=false)
#   count        02  read counts per file
#   filter       04  read-depth filter
#   kneaddata    05  decontamination and quality trimming
#   inspect_qf   01  FastQC/MultiQC on the quality-filtered reads
#   classify     06  Kraken 2 + Bracken
#
# The Bracken reports written by the classify step are the input of the R
# analysis (R/01_build_phyloseq.R converts them to phyloseq objects).
#
# READ_CLEANUP in config.sh can delete read files that are no longer needed,
# to save disk space: "intermediate" deletes the Cutadapt and depth-filter reads
# after KneadData; "all" also deletes the raw and KneadData reads after
# classification. Logs, QC reports and Kraken 2/Bracken reports are kept.
#
# Usage:
#   run_pipeline.sh -p PRJNA275349
#   run_pipeline.sh --projects projects.txt --steps inspect_raw
#   run_pipeline.sh -p PRJNA275349 --steps classify
#
# If S3_BUCKET is set in config.sh, each step's inputs are pulled from the
# bucket when they are missing locally and outputs are pushed after the step
# (layout in README.md). If EC2_ON_FINISH is stop/terminate, the instance is
# stopped/terminated when all projects are done.
# =============================================================================
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib/common.sh"

ALL_STEPS="download,inspect_raw,cutadapt,count,filter,kneaddata,inspect_qf,classify"

usage() {
  cat >&2 <<EOF
Usage: $(basename "$0") (-p <project> | --projects <file>) [--steps a,b,...] [--accessions <file>]
  -p            one BioProject accession
  --projects    file with one BioProject accession per line
  --steps       comma-separated steps (default: $ALL_STEPS)
  --accessions  run accessions for the download step (single project only)
EOF
}

PROJECTS=() STEPS="$ALL_STEPS" ACCESSIONS=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    -p|--project)  PROJECTS+=("$2"); shift 2 ;;
    --projects)    mapfile -t -O "${#PROJECTS[@]}" PROJECTS < <(grep -v '^[[:space:]]*$' "$2" | tr -d '\r'); shift 2 ;;
    --steps)       STEPS="$2"; shift 2 ;;
    --accessions)  ACCESSIONS="$2"; shift 2 ;;
    -h|--help)     usage; exit 0 ;;
    *) usage; die "unknown argument: $1" ;;
  esac
done
[[ ${#PROJECTS[@]} -gt 0 ]] || { usage; die "give -p or --projects"; }
[[ -z "$ACCESSIONS" || ${#PROJECTS[@]} -eq 1 ]] || die "--accessions only works with a single project"

load_config
HERE="$PREPROC_DIR"
READ_CLEANUP="${READ_CLEANUP:-none}"
case "$READ_CLEANUP" in none|intermediate|all) ;; *) die "READ_CLEANUP must be none, intermediate or all" ;; esac

# Validate step names.
IFS=',' read -r -a STEP_LIST <<< "$STEPS"
for s in "${STEP_LIST[@]}"; do
  [[ ",$ALL_STEPS," == *",$s,"* ]] || die "unknown step: $s"
done
want() { [[ ",$STEPS," == *",$1,"* ]]; }

# Pull FASTQ files from S3 only when the local folder has none.
pull_if_missing() {
  local src="$1" dest="$2"
  if ! compgen -G "$dest/*.fastq.gz" >/dev/null; then s3_pull_fastq "$src" "$dest"; fi
}

for PRJ in "${PROJECTS[@]}"; do
  banner "project $PRJ"
  project_dirs "$PRJ"
  S3="${S3_BUCKET%/}"

  if want download; then
    banner "$PRJ: download"
    if [[ -n "$ACCESSIONS" ]]; then
      bash "$HERE/00_download.sh" -p "$PRJ" -a "$ACCESSIONS"
    else
      bash "$HERE/00_download.sh" -p "$PRJ"
    fi
    s3_push "$RAW_DIR" "$S3/Raw_data/$PRJ"
  fi

  if want inspect_raw || want cutadapt || want count || want filter; then
    pull_if_missing "$S3/Raw_data/$PRJ" "$RAW_DIR"
  fi

  if want inspect_raw; then
    banner "$PRJ: inspect raw reads"
    bash "$HERE/01_inspect.sh" -p "$PRJ" --stage raw
    s3_push "$REPORT_DIR/${PRJ}_multiqc_report.html" "$S3/Raw_data/Multiqc_results/"
  fi

  if want cutadapt && [[ "$RUN_CUTADAPT" == true ]]; then
    banner "$PRJ: cutadapt"
    bash "$HERE/03_cutadapt.sh" -p "$PRJ"
  fi

  if want count; then
    banner "$PRJ: count reads"
    bash "$HERE/02_count_reads.sh" -p "$PRJ"
    s3_push "$REPORT_DIR/${PRJ}_orig_seqs.tsv" "$S3/Raw_data/Raw_sequence_counts/"
  fi

  if want filter; then
    banner "$PRJ: read-depth filter"
    bash "$HERE/04_filter_depth.sh" -p "$PRJ"
  fi

  if want kneaddata; then
    banner "$PRJ: kneaddata"
    bash "$HERE/05_kneaddata.sh" -p "$PRJ"
    s3_push "$QF_DIR" "$S3/QF/QF_$PRJ"
    if [[ "$READ_CLEANUP" == intermediate || "$READ_CLEANUP" == all ]]; then
      delete_reads "$CUTADAPT_DIR" "$DEPTH_DIR"
    fi
  fi

  if want inspect_qf || want classify; then
    pull_if_missing "$S3/QF/QF_$PRJ" "$QF_DIR"
  fi

  if want inspect_qf; then
    banner "$PRJ: inspect quality-filtered reads"
    bash "$HERE/01_inspect.sh" -p "$PRJ" --stage qf
    s3_push "$REPORT_DIR/QF_${PRJ}_multiqc_report.html" "$S3/QF/Multiqc_results/"
  fi

  if want classify; then
    banner "$PRJ: classify"
    bash "$HERE/06_classify.sh" -p "$PRJ"
    s3_push "$KRAKEN_DIR" "$S3/Classification/Classify_$PRJ"
  fi

  if want classify && [[ "$READ_CLEANUP" == all ]]; then
    delete_reads "$RAW_DIR" "$CUTADAPT_DIR" "$DEPTH_DIR" "$QF_DIR"
  fi
done

banner "all projects done"
finish_instance
