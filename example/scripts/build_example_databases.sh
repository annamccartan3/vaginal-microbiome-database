#!/usr/bin/env bash
# =============================================================================
# build_example_databases.sh - build the databases for the synthetic example
#
# Builds, from the FASTA and taxonomy files in example/references/, into the
# folders named in example/example_config.sh (example/output/databases/):
#   human_mock/, phix_mock/, synthetic_vector_mock/
#                   Bowtie 2 indexes for KneadData (bowtie2-build)
#   kraken2_mock/   Kraken 2 database with the mock taxonomy (kraken2-build)
#                   and a Bracken k-mer distribution for 100 bp reads
#                   (bracken-build)
# Databases that already exist are kept. Takes about a minute.
#
# Usage:   bash example/scripts/build_example_databases.sh
# Requires: bowtie2, kraken2, bracken (in the KneadData and classification
#           environments of preprocessing/config.sh, or on PATH)
# =============================================================================
set -euo pipefail
EXAMPLE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PREPROC_CONFIG="${PREPROC_CONFIG:-$EXAMPLE_DIR/example_config.sh}"
source "$EXAMPLE_DIR/../preprocessing/lib/common.sh"
load_config

REF="$EXAMPLE_DIR/references"

# ---- Bowtie 2 decontamination indexes ----------------------------------------------
activate_env "$ENV_KNEADDATA"
require_cmd bowtie2-build
for db in "${KNEADDATA_DBS[@]}"; do
  name="$(basename "$db")"
  if bt2_prefix "$db" >/dev/null; then
    log "Bowtie 2 index exists: $db"
    continue
  fi
  [[ -f "$REF/$name.fa" ]] || die "no reference FASTA for $name: $REF/$name.fa"
  mkdir -p "$db"
  log "bowtie2-build $name"
  bowtie2-build --quiet "$REF/$name.fa" "$db/$name"
done

# ---- Kraken 2 + Bracken database ------------------------------------------------------
activate_env "$ENV_CLASSIFY"
require_cmd kraken2-build bracken-build
if kraken_db_ok && [[ -f "$(bracken_kmer_file)" ]]; then
  log "Kraken 2 database exists: $KRAKEN_DB"
else
  rm -rf "$KRAKEN_DB"
  mkdir -p "$KRAKEN_DB/taxonomy"
  cp "$REF/taxonomy/names.dmp" "$REF/taxonomy/nodes.dmp" "$KRAKEN_DB/taxonomy/"
  log "kraken2-build: adding the mock genomes"
  # Sequence headers carry their taxon ID (">name|kraken:taxid|<id>"). The random
  # mock genomes have no low-complexity regions, so masking is skipped.
  kraken2-build --add-to-library "$REF/kraken_library.fa" --db "$KRAKEN_DB" --no-masking
  log "kraken2-build: building the database"
  kraken2-build --build --db "$KRAKEN_DB" --threads "$THREADS"
  log "bracken-build: k-mer distribution for ${BRACKEN_READ_LENGTH} bp reads"
  bracken-build -d "$KRAKEN_DB" -t "$THREADS" -l "$BRACKEN_READ_LENGTH"
fi

log "example databases ready in $DB_DIR"
