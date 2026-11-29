#!/usr/bin/env bash
# =============================================================================
# lib/common.sh - shared helpers for the pre-processing scripts
#
# Sourced by every step script. Loads the configuration and defines small
# functions for logging, sample discovery, read counting, compression,
# conda activation, S3 transfer and EC2 shutdown.
# =============================================================================

# Folder that holds the pipeline scripts (one level up from lib/) and the
# repository root (one level above that). config.sh can use both.
PREPROC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REPO_DIR="$(cd "$PREPROC_DIR/.." && pwd)"
export PREPROC_DIR REPO_DIR

# ---- Logging -----------------------------------------------------------------

log()  { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" >&2; }
warn() { log "WARNING: $*"; }
die()  { log "ERROR: $*"; exit 1; }

banner() {
  local line="=========================================================================="
  printf '\n%s\n%s\n%s\n' "$line" "$*" "$line" >&2
}

# ---- Configuration -------------------------------------------------------------

# Make a path absolute: relative paths are taken from the repository root.
# Empty values and <placeholders> are returned unchanged.
abs_path() {
  if [[ -z "$1" || "$1" == /* || "$1" == *"<"* ]]; then
    printf '%s' "$1"
  else
    printf '%s' "$REPO_DIR/${1#./}"
  fi
}

# Load config.sh (or $PREPROC_CONFIG), make its paths absolute and check that
# placeholders were filled in.
load_config() {
  local cfg="${PREPROC_CONFIG:-$PREPROC_DIR/config.sh}" name i
  [[ -f "$cfg" ]] || die "config not found: $cfg (run 'bash setup.sh' in the repository root)"
  # shellcheck disable=SC1090,SC1091
  source "$cfg"
  for name in WORK_DIR DB_DIR KRAKEN_DB TRIMMOMATIC_DIR \
              CUTADAPT_ADAPTERS TRIMMOMATIC_ADAPTERS; do
    [[ -n "${!name+x}" ]] && printf -v "$name" '%s' "$(abs_path "${!name}")"
  done
  for i in "${!KNEADDATA_DBS[@]}"; do
    KNEADDATA_DBS[i]="$(abs_path "${KNEADDATA_DBS[i]}")"
  done
  [[ "$WORK_DIR" != *"<"* ]] || die "set WORK_DIR in $cfg"
}

# Fail if a configured value still contains a <placeholder>.
require_set() {
  local name value
  for name in "$@"; do
    value="${!name}"
    [[ -n "$value" && "$value" != *"<"* ]] || die "set $name in config.sh"
  done
}

# Fail early if a required program is missing.
require_cmd() {
  local cmd
  for cmd in "$@"; do
    command -v "$cmd" >/dev/null 2>&1 || die "'$cmd' not found on PATH"
  done
}

# ---- Databases and tools -------------------------------------------------------------

# Print the Bowtie 2 index prefix for a KNEADDATA_DBS entry. The entry is either
# the prefix itself (files <prefix>.1.bt2 ..., or .bt2l for large indexes) or a
# folder holding exactly one index. Returns 1 if no single index is found.
bt2_prefix() {
  local db="$1" f
  local hits=()
  if [[ -e "$db.1.bt2" || -e "$db.1.bt2l" ]]; then
    printf '%s\n' "$db"
    return 0
  fi
  [[ -d "$db" ]] || return 1
  shopt -s nullglob
  for f in "$db"/*.1.bt2 "$db"/*.1.bt2l; do
    [[ "$f" == *.rev.1.bt2* ]] && continue
    hits+=("${f%.1.bt2*}")
  done
  shopt -u nullglob
  [[ ${#hits[@]} -eq 1 ]] || return 1
  printf '%s\n' "${hits[0]}"
}

# True if KRAKEN_DB holds a Kraken 2 database.
kraken_db_ok() { [[ -f "$KRAKEN_DB/hash.k2d" && -f "$KRAKEN_DB/taxo.k2d" ]]; }

# Bracken k-mer distribution file for BRACKEN_READ_LENGTH.
bracken_kmer_file() { printf '%s\n' "$KRAKEN_DB/database${BRACKEN_READ_LENGTH}mers.kmer_distrib"; }

# Folder holding the Trimmomatic .jar: TRIMMOMATIC_DIR if set, otherwise the
# folder of the trimmomatic found on PATH (the conda package keeps the .jar
# next to its launcher script). Returns 1 if none is found.
trimmomatic_dir() {
  local exe dir
  if [[ -n "$TRIMMOMATIC_DIR" ]]; then
    printf '%s\n' "$TRIMMOMATIC_DIR"
    return 0
  fi
  exe="$(command -v trimmomatic 2>/dev/null)" || return 1
  dir="$(dirname "$(readlink -f "$exe")")"
  compgen -G "$dir/*.jar" >/dev/null || return 1
  printf '%s\n' "$dir"
}

# ---- Project folder layout ---------------------------------------------------------
# All folders for one project live under ${WORK_DIR}/<project>/.

# shellcheck disable=SC2034
project_dirs() {
  local prj="$1"
  PRJ_DIR="$WORK_DIR/$prj"
  RAW_DIR="$PRJ_DIR/raw"                 # downloaded paired reads
  CUTADAPT_DIR="$PRJ_DIR/cutadapt"       # after Cutadapt
  DEPTH_DIR="$PRJ_DIR/depth_pass"        # samples within the read-count limits
  QF_DIR="$PRJ_DIR/kneaddata"            # quality-filtered reads (final QC output)
  KRAKEN_DIR="$PRJ_DIR/kraken"           # Kraken 2 reports and logs
  BRACKEN_DIR="$PRJ_DIR/kraken/bracken"  # Bracken re-estimated abundances
  REPORT_DIR="$PRJ_DIR/reports"          # MultiQC reports and read-count tables
}

# ---- Conda --------------------------------------------------------------------------

# Activate a conda environment if CONDA_BASE and the environment name are set.
activate_env() {
  local env="$1"
  [[ -z "$CONDA_BASE" || -z "$env" ]] && return 0
  # conda's activation scripts use unset variables, so relax `set -u` briefly.
  set +u
  # shellcheck disable=SC1091
  source "$CONDA_BASE/bin/activate" || die "cannot source $CONDA_BASE/bin/activate"
  conda activate "$env" || die "cannot activate conda environment '$env'"
  set -u
}

# ---- Samples -------------------------------------------------------------------------

# Print the sample names in a folder: every <sample>${R1_SUFFIX} that has a
# matching <sample>${R2_SUFFIX}. Warns about R1 files without a mate.
list_paired_samples() {
  local dir="$1" r1 samp
  shopt -s nullglob
  for r1 in "$dir"/*"$R1_SUFFIX"; do
    samp="$(basename "$r1" "$R1_SUFFIX")"
    if [[ -e "$dir/$samp$R2_SUFFIX" ]]; then
      printf '%s\n' "$samp"
    else
      warn "no mate for $r1; skipped"
    fi
  done
  shopt -u nullglob
}

# Number of reads in a (gzipped) FASTQ file: line count / 4.
count_reads() {
  local lines
  lines=$(gzip -cdf "$1" | wc -l)
  echo $(( lines / 4 ))
}

# Delete the read files (*.fastq.gz, *.fastq, and links to them) in the given
# folders, keeping everything else (logs, reports). Used by READ_CLEANUP.
delete_reads() {
  local dir n
  for dir in "$@"; do
    [[ -d "$dir" ]] || continue
    n=$(find "$dir" \( -name '*.fastq.gz' -o -name '*.fastq' \) | wc -l | tr -d ' ')
    (( n > 0 )) || continue
    find "$dir" \( -name '*.fastq.gz' -o -name '*.fastq' \) -delete
    log "READ_CLEANUP: deleted $n read files in $dir"
  done
}

# ---- Compression -----------------------------------------------------------------------

# Compress files in place with pigz if available, otherwise gzip.
compress() {
  if command -v pigz >/dev/null 2>&1; then
    pigz -f -p "$THREADS" "$@"
  else
    gzip -f "$@"
  fi
}

# ---- Cloud storage and compute (optional) ---------------------------------------------

s3_enabled() { [[ -n "$S3_BUCKET" && "$S3_BUCKET" != *"<"* ]]; }

# Copy FASTQ files from an S3 prefix to a local folder (no-op without S3_BUCKET).
s3_pull_fastq() {
  local src="$1" dest="$2"
  s3_enabled || return 0
  mkdir -p "$dest"
  log "syncing $src -> $dest"
  aws s3 sync "$src" "$dest" --exclude "*" --include "*.fastq.gz"
}

# Copy a local file or folder to an S3 prefix (no-op without S3_BUCKET).
s3_push() {
  local src="$1" dest="$2"
  s3_enabled || return 0
  log "uploading $src -> $dest"
  if [[ -d "$src" ]]; then
    aws s3 sync "$src" "$dest"
  else
    aws s3 cp "$src" "$dest"
  fi
}

# Stop or terminate the EC2 instance if configured.
finish_instance() {
  case "${EC2_ON_FINISH:-none}" in
    none) return 0 ;;
    stop|terminate)
      require_set EC2_INSTANCE_ID
      log "running: aws ec2 ${EC2_ON_FINISH}-instances --instance-ids $EC2_INSTANCE_ID"
      aws ec2 "${EC2_ON_FINISH}-instances" --instance-ids "$EC2_INSTANCE_ID"
      ;;
    *) die "EC2_ON_FINISH must be none, stop or terminate" ;;
  esac
}

# ---- Argument parsing shared by the step scripts ----------------------------------------
# Usage in a step script:  parse_step_args "$@"
# Sets PROJECT, IN_DIR and OUT_DIR (IN_DIR/OUT_DIR may be empty, in which case
# the step falls back to its default folders from project_dirs).

# shellcheck disable=SC2034
parse_step_args() {
  PROJECT="" IN_DIR="" OUT_DIR=""
  while [[ $# -gt 0 ]]; do
    case "$1" in
      -p|--project) PROJECT="$2"; shift 2 ;;
      -i|--input)   IN_DIR="$2";  shift 2 ;;
      -o|--output)  OUT_DIR="$2"; shift 2 ;;
      -h|--help)    usage; exit 0 ;;
      *) usage; die "unknown argument: $1" ;;
    esac
  done
  [[ -n "$PROJECT" ]] || { usage; die "--project is required"; }
  project_dirs "$PROJECT"
}
