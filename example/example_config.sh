#!/usr/bin/env bash
# shellcheck disable=SC2034  # variables are used by the scripts that source this file
# =============================================================================
# example/example_config.sh - pipeline settings for the synthetic example
#
# Used by run_example.sh (through PREPROC_CONFIG); not edited by hand.
#
# Starts from your own preprocessing/config.sh if it exists (so the conda
# environments, tool paths and TRIMMOMATIC_DIR you set there are reused), or
# from config.example.sh otherwise. It then points every folder at
# example/output/ and adapts the settings that depend on the size of the data
# set. Every other analysis parameter keeps its thesis value.
# =============================================================================

if [[ -f "${PREPROC_DIR}/config.sh" ]]; then
  # shellcheck disable=SC1091
  source "${PREPROC_DIR}/config.sh"
else
  # shellcheck disable=SC1091
  source "${PREPROC_DIR}/config.example.sh"
fi

EXAMPLE_DIR="${REPO_DIR}/example"
EXAMPLE_OUT="${EXAMPLE_DIR}/output"

# ---- Folders: everything goes to example/output/ (ignored by git) -----------------
WORK_DIR="${EXAMPLE_OUT}/work"
DB_DIR="${EXAMPLE_OUT}/databases"

# ---- Databases built from example/references/ by scripts/build_example_databases.sh --
KNEADDATA_DBS=(
  "${DB_DIR}/human_mock"
  "${DB_DIR}/phix_mock"
  "${DB_DIR}/synthetic_vector_mock"
)
KRAKEN_DB="${DB_DIR}/kraken2_mock"
BRACKEN_READ_LENGTH=100       # the example reads are 100 bp

# ---- Small data set: modest resources, local files only ---------------------------
THREADS=2
CUTADAPT_THREADS=2
KNEADDATA_THREADS=2
KNEADDATA_MAX_MEMORY="2000m"
BBTOOLS_MEMORY="1g"           # repair.sh, fuse.sh (automatic detection can fail on VMs)
KRAKEN_MEMORY_MAPPING=false
S3_BUCKET=""
EC2_INSTANCE_ID=""
EC2_ON_FINISH="none"

# ---- Disk space: the per-file FastQC reports are most of the example's output,
# and the MultiQC reports keep their results. Read files are kept so that each
# step's output can be inspected (they are small).
KEEP_FASTQC_REPORTS=false
READ_CLEANUP="none"

# ---- Thresholds scaled to 1,500 read pairs per run (thesis values in brackets) ----
MIN_READS=1000                # [100,000]
MAX_READS=2000                # [40,000,000]
BRACKEN_THRESHOLD=10          # [50]
