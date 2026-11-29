# Databases

The pipeline needs two kinds of database. Neither is distributed with this repository:

- **Bowtie 2 decontamination indexes**, used by KneadData (`05_kneaddata.sh`). Reads that align to any of them are removed. The thesis used three: human DNA, PhiX spike-in and a synthetic viral insertion vector.
- **A Kraken 2 database with a Bracken k-mer distribution**, used for classification (`06_classify.sh`).

`bash setup.sh` (repository root) creates one empty folder for each database. Put each database in its folder with the commands below, run from `preprocessing/`, then run `bash setup.sh` again to check that all of them are found. Everything in this folder except this README is ignored by git.

```
databases/
  human/                  KneadData human index        (KNEADDATA_DBS)
  phix/                   PhiX index                   (KNEADDATA_DBS)
  synthetic_db_june_26/   synthetic-vector index       (KNEADDATA_DBS)
  kraken2/                Kraken 2 + Bracken database  (KRAKEN_DB)
```

These folders are the defaults in section 1 of `config.sh`. Each `KNEADDATA_DBS` entry can be a folder holding one Bowtie 2 index, so you do not need to know the index file names. To keep large databases elsewhere, change `DB_DIR`, `KRAKEN_DB` or the `KNEADDATA_DBS` entries. To add a decontamination index, build it into a new folder here and add that folder to `KNEADDATA_DBS`.

The commands need Bowtie 2 (2.5.5 in the thesis), KneadData and Entrez Direct, all in the `preproc` conda environment (`conda activate preproc`; see the main `README.md`, "Setup").

## Human DNA

KneadData downloads a pre-built human Bowtie 2 index:

``` bash
kneaddata_database --download human_genome bowtie2 databases/human
```

## PhiX spike-in

PhiX reference genome (NCBI RefSeq NC_001422.1):

``` bash
efetch -db nuccore -id NC_001422.1 -format fasta > databases/phix/phix.fa
bowtie2-build databases/phix/phix.fa databases/phix/phix
```

## Synthetic viral insertion vector

The synthetic-vector index used in the thesis (`synthetic_db_june_26`) contains three coding sequences from GenBank records of synthetic constructs:

| GenBank record | Protein ID | Construct | Length (bp) |
|----|----|----|----|
| KC962561.1 | AGN51314.1 | GFP-P2A-DDC (green fluorescent protein-P2A-diaminopimelate decarboxylase) | 2,238 |
| MN996851.1 | QJX60194.1 | MCP-tevS-cNOT7-E2A-MCP-tvmvS-cNOT7-F2A-nTEVp-FRB-T2A-FKBP-cTEVp-P2A-L7Ae-SMASh | 5,496 |
| PX095323.1 | XYO09847.1 | AkaLuc-Nluc | 2,586 |

To rebuild it, download the coding sequences of the three records, keep only these three (a record can contain other coding sequences), and build the index:

``` bash
efetch -db nuccore -id KC962561.1,MN996851.1,PX095323.1 -format fasta_cds_na \
  | awk '/^>/ { keep = /protein_id=(AGN51314\.1|QJX60194\.1|XYO09847\.1)\]/ } keep' \
  > databases/synthetic_db_june_26/synthetic_db_june_26.fa
bowtie2-build databases/synthetic_db_june_26/synthetic_db_june_26.fa \
  databases/synthetic_db_june_26/synthetic_db_june_26
bowtie2-inspect -s databases/synthetic_db_june_26/synthetic_db_june_26
# should list three sequences (2,238, 5,496 and 2,586 bp)
```

## Kraken 2 + Bracken database

The thesis used an in-house Kraken 2 database with GTDB nomenclature, which is not publicly available. Pre-built Kraken 2/Bracken databases, including one built from GTDB, are available at <https://benlangmead.github.io/aws-indexes/k2>. Download an archive from that page and extract it into `databases/kraken2/`:

``` bash
tar -xzf <downloaded_archive>.tar.gz -C databases/kraken2
ls databases/kraken2    # hash.k2d, opts.k2d, taxo.k2d, database<length>mers.kmer_distrib, ...
```

A database you already have elsewhere can be used in place: set `KRAKEN_DB` in `config.sh` to its folder.

The Bracken file must match `BRACKEN_READ_LENGTH` in `config.sh`. The thesis used 151; the pre-built databases include files for 100, 150 and 200, so set `BRACKEN_READ_LENGTH=150`, or build a 151 file with `bracken-build -d databases/kraken2 -l 151`. For the disk space and memory a database needs, see the main `README.md`, "Disk space and memory". With a different database, taxon names and IDs differ from the thesis (see the main `README.md`, "What you need to run the analysis").
