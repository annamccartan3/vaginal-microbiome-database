#!/usr/bin/env bash
# =============================================================================
# setup.sh - create the local settings files and folder structure
#
# Usage (from anywhere; safe to re-run):
#   bash setup.sh
#
# 1. Copies the templates to the local settings files, if they do not exist
#    yet (existing files are never overwritten):
#      preprocessing/config.example.sh -> preprocessing/config.sh
#      .Renviron.example               -> .Renviron
# 2. Creates the folders named in section 1 of preprocessing/config.sh
#    (defaults shown; all are ignored by git):
#      preprocessing/databases/<name>/   one folder per decontamination index
#      preprocessing/databases/kraken2/  Kraken 2 + Bracken database
#      work/                             pipeline output, per BioProject (the
#                                        Bracken reports are the R analysis input)
#      data/                             R intermediate files
#      results/{figures,tables,maaslin2} R analysis output
# 3. Reports which databases are in place and which are still missing.
#
# To keep databases or intermediate files elsewhere (e.g. on a larger disk),
# edit the paths in section 1 of preprocessing/config.sh and run this again.
# =============================================================================
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$REPO/preprocessing/lib/common.sh"

# ---- 1. Local settings files ----------------------------------------------------
copy_template() {
  local src="$REPO/$1" dest="$REPO/$2"
  if [[ -e "$dest" ]]; then
    log "keeping existing $2"
  else
    cp "$src" "$dest"
    log "created $2 from $1"
  fi
}
copy_template preprocessing/config.example.sh preprocessing/config.sh
copy_template .Renviron.example .Renviron

load_config

# ---- 2. Folders ---------------------------------------------------------------------
# A KNEADDATA_DBS entry that is not an existing index prefix is treated as a
# folder to hold one index.
mkdir -p "$WORK_DIR" "$DB_DIR" "$KRAKEN_DB" "$REPO/data" \
         "$REPO"/results/{figures,tables,maaslin2}
for db in "${KNEADDATA_DBS[@]}"; do
  [[ "$db" == *"<"* ]] && continue
  bt2_prefix "$db" >/dev/null 2>&1 || mkdir -p "$db"
done
log "folders ready (paths set in preprocessing/config.sh, section 1)"

# ---- 3. Database check -----------------------------------------------------------------
# Paths are shown relative to the repository root where possible.
show() { printf '%s' "${1#"$REPO"/}"; }
missing=0
printf '\nDecontamination indexes (KNEADDATA_DBS):\n'
for db in "${KNEADDATA_DBS[@]}"; do
  if prefix="$(bt2_prefix "$db")"; then
    printf '  ok       %s\n' "$(show "$prefix")"
  else
    printf '  MISSING  %s/  (no single Bowtie 2 index found)\n' "$(show "$db")"
    missing=1
  fi
done

printf '\nClassification database (KRAKEN_DB):\n'
if kraken_db_ok; then
  printf '  ok       %s\n' "$(show "$KRAKEN_DB")"
  if [[ -f "$(bracken_kmer_file)" ]]; then
    printf '  ok       %s\n' "$(show "$(bracken_kmer_file)")"
  else
    printf '  MISSING  %s  (check BRACKEN_READ_LENGTH)\n' "$(show "$(bracken_kmer_file)")"
    missing=1
  fi
else
  printf '  MISSING  %s/  (no hash.k2d / taxo.k2d)\n' "$(show "$KRAKEN_DB")"
  missing=1
fi

printf '\n'
if (( missing )); then
  log "some databases are missing: see preprocessing/databases/README.md, then run 'bash setup.sh' again"
else
  log "all databases found"
fi
if [[ "$WORK_DIR" != "$REPO/work" ]]; then
  log "WORK_DIR is $WORK_DIR: set VMB_BRACKEN_DIR=$WORK_DIR in .Renviron so that the R analysis finds the Bracken reports"
fi
log "next: review section 1 of preprocessing/config.sh, then run preprocessing/run_pipeline.sh (see preprocessing/README.md)"
