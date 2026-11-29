# Read pre-processing: download, quality filtering and classification

Command-line pipeline that takes public shotgun metagenomes from the NCBI Sequence Read Archive (SRA) to Bracken species counts, as used in the MSc thesis *Constructing and Mining a Novel Vaginal Microbiome Database*. It ends with one folder of Bracken reports per BioProject (`kraken/bracken/`), the input of the R analysis in the repository root (see the main `README.md`), which converts them to phyloseq objects. The whole pipeline runs in the `preproc` conda environment.

```         
 00 download        Entrez Direct + SRA Toolkit        raw/
 01 inspect (raw)   FastQC + MultiQC                   reports/<PRJ>_multiqc_report.html
 03 cutadapt        adapter + N removal                cutadapt/
 02 count           reads per file                     reports/<PRJ>_orig_seqs.tsv
 04 filter          read-depth limits                  depth_pass/
 05 kneaddata       Bowtie 2 decontamination           kneaddata/
                    + Trimmomatic quality trimming
 01 inspect (QF)    FastQC + MultiQC                   reports/QF_<PRJ>_multiqc_report.html
 06 classify        BBTools re-pair/fuse,              kraken/, kraken/bracken/  -> R analysis
                    Kraken 2 + Bracken
```

The step numbers follow the scripts' roles; `run_pipeline.sh` runs them in the order above (counting happens after Cutadapt, so the depth filter sees post-Cutadapt read counts).

## Repository layout

```         
preprocessing/
  README.md
  .gitignore                keeps config.sh, databases and read/report files out of git
  config.example.sh         settings template; setup.sh copies it to config.sh (ignored by git)
  run_pipeline.sh           run any subset of steps for one or more BioProjects
  00_download.sh            list runs (Entrez Direct) and download paired FASTQ (SRA Toolkit)
  01_inspect.sh             FastQC per file, MultiQC per project (raw or quality-filtered)
  02_count_reads.sh         read counts for each forward/reverse file
  03_cutadapt.sh            Cutadapt: adapters, N content, minimum length
  04_filter_depth.sh        keep samples within MIN_READS-MAX_READS
  05_kneaddata.sh           KneadData: Bowtie 2 contaminant removal + Trimmomatic
  06_classify.sh            repair/fuse pairs, Kraken 2, Bracken, % classified
  lib/common.sh             shared functions (config, logging, samples, cleanup, S3, EC2)
  adapters/
    NexteraTruSeq-comb.fa   Nextera + TruSeq adapters (from Trimmomatic)
    README.md
  databases/
    README.md               how to get the decontamination indexes and the Kraken 2 database
    human/ phix/ synthetic_db_june_26/ kraken2/   (created by setup.sh; not tracked)
```

Each step script can be run on its own (`<script> -h` for options). By default a step reads from and writes to the project folders below; `-i` and `-o` override them.

## Requirements

The scripts are written for Linux. They need bash 4 or later and the GNU versions of standard command-line tools such as `stat` and `find`, and they do not run on macOS.

Versions used in the thesis (Materials & Methods):

| Tool | Version | Used for |
|----|----|----|
| Entrez Direct | 16.2 | listing SRA runs per BioProject |
| SRA Toolkit | 3.4.1 | `prefetch`, `fasterq-dump` |
| FastQC | 0.11.5 | per-file quality reports |
| MultiQC | 1.19 | per-project summary reports |
| Cutadapt | 5.2 | adapter and N removal |
| KneadData | 0.12.0 | decontamination wrapper |
| Bowtie 2 | 2.5.5 | contaminant databases and alignment |
| Trimmomatic | 0.40 | quality trimming inside KneadData |
| Kraken 2 | 2.0.9-beta | taxonomic classification |
| Bracken | 2.5.3 | abundance re-estimation |
| pigz | any | parallel compression (falls back to gzip) |

All are installed from Bioconda by `../envs/preproc.yml`, without version pins (see "Setup").

The AWS CLI is needed only if you use the optional S3/EC2 settings.

### Databases

You need to provide:

- **Bowtie 2 indexes of contaminant sequences** for KneadData (`KNEADDATA_DBS`). The thesis used human DNA, PhiX spike-in and a synthetic viral insertion vector. `databases/README.md` gives the commands to download the human index with KneadData and to build the PhiX and synthetic-vector indexes from their NCBI records with `bowtie2-build`, each into its own folder under `databases/`.
- **A Kraken 2 database** (`KRAKEN_DB`, default `databases/kraken2/`) with a Bracken k-mer distribution for `BRACKEN_READ_LENGTH`. For the memory this needs, see the main `README.md`, "Disk space and memory". The thesis used an in-house database with GTDB nomenclature, which is not publicly available; any Kraken 2 database will work, but taxon names and IDs (and therefore `CONTAMINANT_TAXA` in the R code) will differ. `databases/README.md` points to pre-built databases.

## Setup

The same steps as in the main `README.md`, "Setup".

**1. Software.** Install conda, then:

``` bash
# Once, from the repository root:
conda env create -f envs/preproc.yml                    # pre-processing pipeline
conda env create -f envs/ranalysis.yml                  # R analysis
conda run -n ranalysis Rscript envs/install_codaseq.R   # CoDaSeq, which is only on GitHub
```

Each part of the workflow runs in its own environment. Activate it before running that part:

| To run | Activate first |
|----|----|
| `setup.sh`, the pipeline (`preprocessing/`), `bash example/run_example.sh preprocess` | `conda activate preproc` |
| the R analysis (`run_all.R`, `R/`), `bash example/run_example.sh analysis` | `conda activate ranalysis` |

The pipeline ends with the Bracken reports, and the R analysis starts from them. This is the same for the example data and for your own data.

**2. Folders and settings.** From the repository root:

``` bash
bash setup.sh
```

This copies `config.example.sh` to `config.sh` (an existing `config.sh` is kept), creates the database, working and output folders, and lists any databases that are still missing (see the main `README.md`, "Setup"). Add the databases as described in `databases/README.md` and run `bash setup.sh` again to check them.

`config.sh` has two sections:

1.  **Settings for your machine and databases**, at the top: folders (`WORK_DIR`, `DB_DIR`), databases (`KNEADDATA_DBS`, `KRAKEN_DB`, `BRACKEN_READ_LENGTH`), `TRIMMOMATIC_DIR`, threads and memory (including `BBTOOLS_MEMORY` for step 06; see the main `README.md`, "Disk space and memory"), disk space (`READ_CLEANUP`, `KEEP_FASTQC_REPORTS`; see below), conda environments, and the optional NCBI, S3 and EC2 settings. The defaults work with the folders `setup.sh` creates; change a path (for example to keep databases or reads on a larger disk) and run `bash setup.sh` again to create it.
2.  **Analysis parameters**, set to the thesis values (below). Change them only to depart from the thesis methods.

Paths can be absolute or relative to the repository root.

## Running

To try the pipeline on a small synthetic data set first, see `../example/README.md` (`bash example/run_example.sh preprocess` from the repository root).

The commands below are run from `preprocessing/`, with the `preproc` environment active (the scripts can also be called from any other folder, e.g. `bash preprocessing/run_pipeline.sh` from the repository root).

``` bash
# Whole pipeline for one BioProject
bash run_pipeline.sh -p PRJNA275349

# Download from a list of run accessions instead of querying Entrez
bash run_pipeline.sh -p PRJNA275349 --accessions runs_PRJNA275349.txt

# Raw-read QC only, for every project in a list (one accession per line)
bash run_pipeline.sh --projects projects.txt --steps download,inspect_raw

# Re-run classification
bash run_pipeline.sh -p PRJNA275349 --steps classify

# A single step on any folder of paired files
bash 03_cutadapt.sh -p myproject -i /data/reads -o /data/cutadapt
```

`run_accessions.txt` in the repository root lists the runs used in the thesis; `samples.tsv` gives the BioProject of each run, so per-project accession lists can be made with, for example:

``` bash
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
            $c["bioproject"] == "PRJNA275349" { print $c["run_accession"] }' \
    ../samples.tsv > runs_PRJNA275349.txt
```

Steps that write one output per sample (download, KneadData) skip samples whose output already exists, so an interrupted run can be restarted.

### Folder layout

For each project, under `WORK_DIR` (default `work/` in the repository root):

```         
<project>/
  raw/            <run>_1.fastq.gz, <run>_2.fastq.gz; unpaired/; accessions.txt
  cutadapt/       <run>_cutadapt_1/_2.fastq.gz; logs/
  depth_pass/     links to the samples that passed the read-depth filter
  kneaddata/      <sample>.fastq.gz, <sample>.log, Kneaddata_summary.txt, skipped_empty.txt
  kraken/         <sample>.kreport, <sample>.log, Kraken2_classifications.txt; low_reads/
    bracken/      <sample>.breport, <sample>_bracken.kreport, Bracken_combined.txt
  reports/        MultiQC reports, <project>_orig_seqs.tsv, <project>_depth_filter.tsv
```

`kraken/bracken/` is the input of the R analysis: `R/01_build_phyloseq.R` reads the `<sample>_bracken.kreport` files of every project folder in `WORK_DIR` (set `VMB_BRACKEN_DIR` in `.Renviron` if you move `WORK_DIR`). Sample names keep the `_cutadapt` suffix after Cutadapt; the R code strips it (`SAMPLE_NAME_SUFFIX` in `R/00_setup.R`).

### Disk space

Each project's reads are stored up to three times (`raw/`, `cutadapt/`, `kneaddata/`). To save space, set in section 1 of `config.sh`:

- `READ_CLEANUP="intermediate"`: after KneadData, delete the Cutadapt reads and the depth-filter links;
- `READ_CLEANUP="all"`: also delete the raw and KneadData reads once the project is classified;
- `KEEP_FASTQC_REPORTS=false`: delete the per-file FastQC reports once MultiQC has summarised them.

Logs, QC reports and the Kraken 2/Bracken reports are always kept, so the R analysis is not affected. `run_pipeline.sh` finishes one project before starting the next, so with `READ_CLEANUP="all"` only one project's reads are on disk at a time. Steps whose input reads were deleted cannot be re-run without downloading the reads again (step 00). The default (`none`, `true`) keeps everything, as in the thesis.

### Optional: S3 and EC2

The thesis ran on AWS. If `S3_BUCKET` is set, `run_pipeline.sh` pulls inputs that are missing locally and uploads outputs with this layout:

```         
<bucket>/Raw_data/<project>/                 raw reads
<bucket>/Raw_data/Multiqc_results/           raw MultiQC reports
<bucket>/Raw_data/Raw_sequence_counts/       read-count tables
<bucket>/QF/QF_<project>/                    KneadData output
<bucket>/QF/Multiqc_results/                 QF MultiQC reports
<bucket>/Classification/Classify_<project>/  Kraken 2 / Bracken output
```

Databases kept in a bucket can be mounted with s3fs before running (for example `s3fs <db-bucket> <mount point> -o allow_other`). Set `EC2_INSTANCE_ID` and `EC2_ON_FINISH=stop` (or `terminate`) to shut the instance down when the run ends. Leave all of these empty to run locally (section 1 of `config.sh`).

## Methods summary

- **Download** (`00`): paired-end runs of each BioProject are listed from the SRA run table (`esearch -db sra | efetch -format runinfo`, `LibraryLayout == PAIRED`) or read from an accession list, fetched with `prefetch` and split into mate files with `fasterq-dump --split-files`. Runs that do not yield two mate files are set aside in `raw/unpaired/`.
- **Inspection** (`01`): FastQC on every file; MultiQC combines them per project. Repeated after KneadData to confirm adapter removal and quality improvement.
- **Cutadapt** (`03`): Nextera and TruSeq 3' adapters removed from both reads (`-a`/`-A file:adapters/NexteraTruSeq-comb.fa`, `-n 1`, maximum error rate `-e 0.01`); reads with more than 20 N bases (`--max-n 20`) or shorter than 60 bases after trimming (`-m 60`) are discarded, with their mates.
- **Read-depth filter** (`04`): samples are kept if both files have more than 100,000 and fewer than 40,000,000 reads.
- **KneadData** (`05`): samples with a read file under 100 bytes are skipped. Reads aligning (Bowtie 2) to any of the contaminant databases (human, PhiX and the synthetic vector) are removed; Trimmomatic (Beier et al. 2026) then applies `ILLUMINACLIP:<adapters>:2:30:10 SLIDINGWINDOW:5:22 MINLEN:60 AVGQUAL:25`. Tandem-repeat filtering is bypassed; intermediate files are removed and all surviving reads of a sample are written to one file.
- **Classification** (`06`): `repair.sh` re-pairs reads; `fuse.sh` (`pad=1 fusepairs=t`) joins each pair into one sequence with a single N, reverse-complementing R2; fused pairs and singletons are classified with Kraken 2 (`--confidence 0.1 --report-zero-counts`). Samples with fewer than 200 reads at the root of the report are set aside; the rest are re-estimated with Bracken (`-r 151 -l S -t 50`). The percentage of classified reads is 100 minus the unclassified percentage in each report.

The Bracken reports are converted to phyloseq objects at the start of the R analysis (main `README.md`, "Methods summary").

Sample counts in the thesis (Table 2): 2,468 accessions; 5 improperly paired, 38 above 40 M reads and 241 below 100 k reads dropped; 2,184 samples after quality filtering; 2,125 classified samples after excluding non-vaginal samples and those with zero classified reads.

## References

- Andrews S (2010) FastQC: a quality control tool for high throughput sequence data. <https://www.bioinformatics.babraham.ac.uk/projects/fastqc/>
- Beier S, Bolger AM, Bolger ME, Schwacke R, Usadel B (2026) Trimmomatic: a decade of feature-rich, high-performance NGS read preprocessing. *Bioinformatics* 42:btag331. <https://doi.org/10.1093/bioinformatics/btag331>
- Bushnell B. BBTools (BBMap). <https://sourceforge.net/projects/bbmap/>
- Ewels P, Magnusson M, Lundin S, Käller M (2016) MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* 32:3047–3048. <https://doi.org/10.1093/bioinformatics/btw354>
- Kans J (2013–) Entrez Direct: E-utilities on the Unix command line. In: *Entrez Programming Utilities Help*. NCBI. <https://www.ncbi.nlm.nih.gov/books/NBK179288/>
- KneadData. The Huttenhower Lab. <https://huttenhower.sph.harvard.edu/kneaddata>
- Langmead B, Salzberg SL (2012) Fast gapped-read alignment with Bowtie 2. *Nat Methods* 9:357–359. <https://doi.org/10.1038/nmeth.1923>
- Leinonen R, Sugawara H, Shumway M (2011) The Sequence Read Archive. *Nucleic Acids Res* 39:D19–D21. <https://doi.org/10.1093/nar/gkq1019>
- Lu J, Breitwieser FP, Thielen P, Salzberg SL (2017) Bracken: estimating species abundance in metagenomics data. *PeerJ Comput Sci* 3:e104. <https://doi.org/10.7717/peerj-cs.104>
- Martin M (2011) Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 17:10–12. <https://doi.org/10.14806/ej.17.1.200>
- Wood DE, Lu J, Langmead B (2019) Improved metagenomic analysis with Kraken 2. *Genome Biol* 20:257. <https://doi.org/10.1186/s13059-019-1891-0>
