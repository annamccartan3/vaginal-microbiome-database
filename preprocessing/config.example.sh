#!/usr/bin/env bash
# shellcheck disable=SC2034  # variables are used by the scripts that source this file
# =============================================================================
# config.example.sh - settings for the read pre-processing pipeline
#
# `bash setup.sh` (repository root) copies this file to config.sh, which is
# ignored by git, and creates the folders named in section 1. Every script
# sources config.sh through lib/common.sh. To use a config file somewhere
# else, set PREPROC_CONFIG=/path/to/config.sh.
#
#   Section 1  settings for your machine and databases. Check these before the
#              first run; the defaults work with the folders setup.sh creates.
#   Section 2  analysis parameters, set to the thesis values. Change them only
#              to depart from the thesis methods.
#
# Paths can be absolute or relative to the repository root. Use $HOME rather
# than ~ inside quotes. ${REPO_DIR} (repository root) and ${PREPROC_DIR}
# (this folder) are set by lib/common.sh before this file is read. After
# changing a path in section 1, run `bash setup.sh` again to create the
# folder and check the databases.
# =============================================================================


# #############################################################################
# 1. SETTINGS FOR YOUR MACHINE AND DATABASES
# #############################################################################

# ---- Folders -----------------------------------------------------------------
# Intermediate files, one folder per BioProject: ${WORK_DIR}/<BioProject>/raw,
# cutadapt, ... (layout in preprocessing/README.md). Needs the most disk space.
WORK_DIR="${REPO_DIR}/work"

# The Bracken reports in ${WORK_DIR}/<BioProject>/kraken/bracken/ are the input
# of the R analysis. If you change WORK_DIR, set VMB_BRACKEN_DIR in .Renviron
# to the same folder so that R finds them.

# Databases: one sub-folder per database (layout in databases/README.md).
DB_DIR="${PREPROC_DIR}/databases"

# ---- Decontamination databases (step 05, KneadData) --------------------------
# Bowtie 2 indexes; reads aligning to any of them are removed. Each entry is
# either a folder holding one index or an index prefix (<folder>/<name>, for
# files <name>.1.bt2 ...). The thesis used human DNA, PhiX spike-in and a
# synthetic viral insertion vector; databases/README.md explains how to get
# each one. To add an index, put it in a new folder under ${DB_DIR} and add
# the folder here.
KNEADDATA_DBS=(
  "${DB_DIR}/human"
  "${DB_DIR}/phix"
  "${DB_DIR}/synthetic_db_june_26"
)

# ---- Classification database (step 06, Kraken 2 + Bracken) --------------------
# Folder with hash.k2d, opts.k2d and taxo.k2d, plus the Bracken file
# database${BRACKEN_READ_LENGTH}mers.kmer_distrib.
KRAKEN_DB="${DB_DIR}/kraken2"
# Read length of the Bracken k-mer distribution. The thesis used 151; pre-built
# databases include 100, 150 and 200 instead, so use 150 with those, or build
# a 151 file with `bracken-build -d <database> -l 151`.
BRACKEN_READ_LENGTH=151

# ---- Trimmomatic (step 05) -----------------------------------------------------
# Folder holding the Trimmomatic .jar (passed to kneaddata --trimmomatic).
# Leave empty to use the trimmomatic found on PATH (e.g. the conda package).
TRIMMOMATIC_DIR=""

# ---- Computing resources --------------------------------------------------------
THREADS=16                    # FastQC, Kraken 2, pigz
CUTADAPT_THREADS=5
KNEADDATA_THREADS=8
KNEADDATA_MAX_MEMORY="10000m"
# Java memory for BBTools repair.sh and fuse.sh (step 06), e.g. "8g". Empty:
# BBTools chooses from the free memory it detects (as in the thesis). Set it if
# step 06 prints "Detected memory too low" and seems to hang, which is common
# on virtual machines. repair.sh holds reads in memory until their mates are
# found, so large samples can need several GB.
BBTOOLS_MEMORY=""
# true: memory-map the Kraken 2 database instead of loading it into RAM
# (slower per sample, but needs far less memory). The thesis used false.
KRAKEN_MEMORY_MAPPING=false

# ---- Disk space --------------------------------------------------------------------
# Each project's reads are stored up to three times: raw/, after Cutadapt and
# after KneadData. To save space, delete read files once they are no longer
# needed (logs, QC reports and Kraken 2/Bracken reports are always kept):
#   none          keep all read files (as in the thesis)
#   intermediate  after KneadData, delete the Cutadapt and depth-filter reads
#   all           also delete the raw and KneadData reads after classification
# Steps whose input reads were deleted cannot be re-run without downloading the
# reads again (step 00).
READ_CLEANUP="none"
# false: delete the per-file FastQC reports once MultiQC has summarised them
# (the MultiQC reports keep all FastQC results).
KEEP_FASTQC_REPORTS=true

# ---- Conda environments (optional) ---------------------------------------------
# Leave these empty when the preproc environment is active (README.md, "Setup":
# conda activate preproc). Otherwise give the conda install folder and the
# environment that holds each tool; each step then activates its own
# environment, and steps with an empty name use the current one.
CONDA_BASE=""                 # e.g. "$HOME/miniconda3"
ENV_DOWNLOAD=""               # Entrez Direct, SRA Toolkit
ENV_FASTQC=""                 # FastQC, MultiQC
ENV_CUTADAPT=""               # Cutadapt
ENV_KNEADDATA=""              # KneadData, Bowtie 2, Trimmomatic
ENV_CLASSIFY=""               # Kraken 2, Bracken, BBTools

# ---- NCBI (step 00, optional) -----------------------------------------------------
# API key; raises the E-utilities request limit.
NCBI_API_KEY=""

# ---- Cloud storage and compute (optional) -----------------------------------------
# Leave empty to work only with local files. If set, run_pipeline.sh pulls
# inputs from and pushes outputs to this bucket using the AWS CLI (layout in
# preprocessing/README.md).
S3_BUCKET=""                  # e.g. "s3://<your-bucket>"
# Stop or terminate an EC2 instance when run_pipeline.sh finishes.
EC2_INSTANCE_ID=""            # e.g. "<i-xxxxxxxxxxxxxxxxx>"
EC2_ON_FINISH="none"          # none | stop | terminate


# #############################################################################
# 2. ANALYSIS PARAMETERS (thesis values)
# #############################################################################

# ---- File naming ---------------------------------------------------------------
# Paired-end files are expected as <sample>${R1_SUFFIX} / <sample>${R2_SUFFIX},
# which is what fasterq-dump --split-files produces after compression.
R1_SUFFIX="_1.fastq.gz"
R2_SUFFIX="_2.fastq.gz"

# ---- 03 Cutadapt ------------------------------------------------------------------
RUN_CUTADAPT=true
CUTADAPT_MAX_N=20             # discard reads with more than this many N bases
CUTADAPT_ERROR_RATE=0.01      # maximum adapter-matching error rate (-e)
CUTADAPT_TIMES=1              # times to remove an adapter from each read (-n)
CUTADAPT_MIN_LENGTH=60        # discard reads shorter than this after trimming (-m)
CUTADAPT_ADAPTERS="${PREPROC_DIR}/adapters/NexteraTruSeq-comb.fa"   # -a/-A

# ---- 04 Read-depth filter -----------------------------------------------------------
# Samples are kept if BOTH read files have more than MIN_READS and fewer than
# MAX_READS reads.
MIN_READS=100000
MAX_READS=40000000

# ---- 05 KneadData / Trimmomatic -------------------------------------------------------
# Adapter FASTA used by Trimmomatic ILLUMINACLIP.
TRIMMOMATIC_ADAPTERS="${PREPROC_DIR}/adapters/NexteraTruSeq-comb.fa"
ILLUMINACLIP_SETTINGS="2:30:10"
# Trimmomatic steps after ILLUMINACLIP.
TRIMMOMATIC_STEPS="SLIDINGWINDOW:5:22 MINLEN:60 AVGQUAL:25"
# Files smaller than this (bytes) are treated as empty and skipped.
MIN_FILE_BYTES=100

# ---- 06 Kraken 2 + Bracken --------------------------------------------------------------
KRAKEN_CONFIDENCE=0.1
# Samples whose Kraken 2 report has fewer than this many classified reads are
# not passed to Bracken.
MIN_CLASSIFIED_READS=200
BRACKEN_THRESHOLD=50          # minimum reads for a taxon to be re-estimated (-t)
BRACKEN_LEVEL=S               # taxonomic level (S = species)

# ---- Tool names ---------------------------------------------------------------------------
# Names or full paths, if they are not on your PATH.
REPAIR_SH="repair.sh"         # BBTools
FUSE_SH="fuse.sh"             # BBTools
BRACKEN="bracken"
COMBINE_BRACKEN="combine_bracken_outputs.py"
