# Constructing and mining a novel vaginal microbiome database

Code that builds the database and reproduces the figures and statistics in the MSc thesis *Constructing and Mining a Novel Vaginal Microbiome Database*.

Shotgun metagenomes from 2,468 public samples (17 BioProjects) were quality-filtered and classified with Kraken 2/Bracken against a GTDB database. The repository has two parts:

- **`preprocessing/`** (Bash): download from the SRA accession list, quality filtering and taxonomic classification. Covers everything from run accessions to one folder of Bracken reports per BioProject (`work/<BioProject>/kraken/bracken/`). See [`preprocessing/README.md`](preprocessing/README.md).
- **`R/`** (R, documented in this file): starts from the Bracken reports and covers conversion to phyloseq objects, database construction (merging, metadata, filtering), summaries of the community state types (CSTs), database summaries, alpha and beta diversity, and taxon–metadata associations with MaAsLin2 and generalised additive models (GAMs).

CSTs were assigned with VALENCIA (France et al. 2020) and are pre-supplied in the sample metadata. See [Community state types](#community-state-types) to assign them for new data.

**Start here.** To read the analysis, start with the [Figure and table map](#figure-and-table-map), which links each thesis figure and table to the script that makes it. To see the workflow run, [`example/`](example/README.md) runs everything on a small synthetic data set on a Linux laptop or virtual machine; its outputs are in [`example/expected_output/`](example/expected_output/) for browsing without running anything.

## Repository layout

```         
README.md                    this file (R analysis)
setup.sh                     create local settings files and folders; check databases
run_all.R                    run the whole R analysis in order
samples.tsv                  sample metadata, one row per run accession, incl. CST
project_summary.tsv          per-BioProject summary (publication, region, instrument, sample counts)
run_accessions.txt           run accessions of the public samples (for download)
.Renviron.example            template for local paths (copy to .Renviron)
.gitignore                   keeps .Renviron, data/, results/ and work/ out of git
envs/
  preproc.yml                conda environment: pre-processing pipeline
  ranalysis.yml              conda environment: R analysis
  install_codaseq.R          installs CoDaSeq (GitHub only) into ranalysis
R/
  00_setup.R                 packages, paths, constants, palettes, plot theme
  functions.R                shared helper functions (metadata, models, plots, I/O)
  01_build_phyloseq.R        convert Bracken reports to phyloseq, merge projects, add metadata and CSTs, remove contaminants, filter taxa
  02_cst_summary.R           Table 4, Figure 6
  03_database_summary.R      Figures 4, 5; taxonomic summary in the Results text
  04_alpha_diversity.R       Figures 7, 8, 9
  05_taxa_pregnancy.R        Figure 10
  06_taxa_age.R              Figures 11, 12; Appendix Figure 1
preprocessing/               download, quality filtering, classification (own README)
example/                     small synthetic data set to run the whole workflow on a Linux laptop (own README)
  expected_output/           figures, tables and Bracken reports from one run of the example
work/                        pre-processing output, one folder per BioProject (not tracked by git)
data/                        R intermediate files (not tracked by git; see below)
results/                     outputs (not tracked by git)
  figures/  tables/  maaslin2/
```

## Figure and table map

| Thesis output | Script | Output files (`results/`) |
|----|----|----|
| Methods: 2,125 samples / 12,396 taxa; 244 taxa / 2,122 samples after filtering | `01_build_phyloseq.R` | printed to the console |
| Table 4 CST counts | `02_cst_summary.R` | `tables/table4_cst_counts.csv` |
| Fig. 6 Composition by CST | `02_cst_summary.R` | `figures/fig6_*` |
| Fig. 4a Samples and mean read depth per BioProject | `03_database_summary.R` | `figures/fig4a_*`, `tables/fig4a_mean_read_depth.csv` |
| Fig. 4b PCA by BioProject; PERMANOVA and dispersion tests | `03_database_summary.R` | `figures/fig4b_*`, `tables/fig4b_beta_diversity_tests.csv` |
| Fig. 5 Samples per region, sequencer, age group, BMI category | `03_database_summary.R` | `figures/fig5_*` |
| Results text: phyla/genera counts, prevalence | `03_database_summary.R` | `tables/taxonomy_*.csv` |
| Fig. 7 Alpha diversity by pregnancy (Wilcoxon) | `04_alpha_diversity.R` | `figures/fig7_*`, `tables/fig7_*` |
| Fig. 8 Alpha diversity vs BMI (Spearman) | `04_alpha_diversity.R` | `figures/fig8_*`, `tables/fig8_*` |
| Fig. 9 Alpha diversity vs age (GAM) | `04_alpha_diversity.R` | `figures/fig9_*`, `tables/fig9_*` |
| Fig. 10 Taxa by pregnancy (MaAsLin2) | `05_taxa_pregnancy.R` | `figures/fig10{a,b}_*`, `tables/fig10{a,b}_*`, `tables/maaslin2_pregnancy_*` |
| Fig. 11 Taxa vs age (GAM; MaAsLin2 for *L. iners*) | `06_taxa_age.R` | `figures/fig11{a,b,c}_*`, `tables/fig11{a,b}_*`, `tables/maaslin2_age_*` |
| Fig. 12 Age × pregnancy | `06_taxa_age.R` | `figures/fig12{a,b,c}_*`, `tables/fig12bc_*` |
| Appendix Fig. 1 *Lactobacillus* vs age by BioProject / sequencer | `06_taxa_age.R` | `figures/appendix_fig1_*` |

Figures 1–3 are schematics and are not generated by code. The statistics tables printed beneath the thesis figures are written to `results/tables/` as CSV files; panel letters and table layout were added outside R. The read counts in Table 2 come from the pre-processing pipeline (`preprocessing/`).

## Requirements

The shell scripts (`setup.sh`, `preprocessing/`, `example/`) are written for Linux. They need bash 4 or later and the GNU versions of standard command-line tools such as `stat` and `find`, and they do not run on macOS.

All software is installed with conda (see [Setup](#setup), step 1). Versions used in the thesis for the R analysis (tools for `preprocessing/` are listed in its README):

| Package       | Version | Source                    |
|---------------|---------|---------------------------|
| R             | 4.6.1   |                           |
| phyloseq      | 1.56.0  | Bioconductor              |
| Maaslin2      | 1.26.0  | Bioconductor              |
| mgcv          | 1.9.4   | CRAN                      |
| vegan         | 2.7.5   | CRAN                      |
| FactoMineR    | 2.16    | CRAN                      |
| zCompositions | 1.6.2   | CRAN                      |
| CoDaSeq       | 0.99.7  | GitHub (`ggloor/CoDaSeq`) |
| dplyr         | 1.2.1   | CRAN                      |
| ggplot2       | 4.0.3   | CRAN                      |
| patchwork     | 1.3.2   | CRAN                      |
| Polychrome    | 1.6.1   | CRAN                      |
| ggokabeito    | 0.1.0   | CRAN                      |
| kraken-biom   | 1.2.0 (recommended; version used in the thesis not recorded) | Bioconda (command-line tool) |

`envs/ranalysis.yml` installs these without version pins (except kraken-biom), so a new installation gets current versions. It also pins `r-directlabels` (an ALDEx2 dependency) to 2025.6.24, because the 2026 conda builds fail to load on ARM64 Linux.

## What you need to run the analysis

Included in this repository:

- the run accessions of the public samples (`run_accessions.txt`, with each run's BioProject in `samples.tsv`); `preprocessing/00_download.sh` downloads the reads from the SRA;
- the sample metadata, including the pre-assigned CSTs (`samples.tsv`);
- the adapter sequences used by Cutadapt and Trimmomatic (`preprocessing/adapters/`).

To be supplied by the user:

1.  **Software**: the two conda environments in `envs/` (see [Setup](#setup), step 1).
2.  **Three Bowtie 2 decontamination indexes** (human DNA, PhiX spike-in and a synthetic viral insertion vector). `preprocessing/databases/README.md` gives the commands to download the human index and to build the other two from their NCBI records.
3.  **A Kraken 2 database with a Bracken k-mer distribution.** The in-house GTDB database used in the thesis is not publicly available. Pre-built Kraken 2/Bracken databases, including one built from GTDB, are available at <https://benlangmead.github.io/aws-indexes/k2>. These come with Bracken files for 100-, 150- and 200-mers, so set `BRACKEN_READ_LENGTH` in `preprocessing/config.sh` to 150 (the thesis used 151), or build a 151-mer file with `bracken-build -d <database> -l 151`. With a different database, taxon IDs and names will differ. Update `CONTAMINANT_TAXA` in `R/00_setup.R` (the IDs of the *Homo sapiens* and *Betacoronavirus pandemicum* entries), and check the taxa named in `R/05_taxa_pregnancy.R` and `R/06_taxa_age.R`: these use the GTDB names of the thesis database (for example *Bifidobacterium vaginale*, *Bifidobacterium* sp947292085 and *Limosilactobacillus vaginalis*), and `find_taxa()` stops with an error if a name is not in the database.
4.  **Computing resources**: disk space for the reads and databases, and enough memory to load the Kraken 2 database. See [Disk space and memory](#disk-space-and-memory). The thesis ran on AWS (see `preprocessing/README.md`, "Optional: S3 and EC2"), but the workflow also runs on a local Linux machine or virtual machine.

Classification results depend on the Kraken 2 database, so with another database the taxon counts, filtering results and downstream statistics will differ from those reported in the thesis.

## Setup

### 1. Software

Install [conda](https://docs.conda.io/projects/conda/en/latest/user-guide/install/) (for example Miniconda or Miniforge), then:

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

### 2. Folders and settings

After cloning, run this once from the repository root:

``` bash
bash setup.sh
```

It creates the local settings files from their templates (existing files are kept) and the folders below, all ignored by git, then lists which databases are found and which are still missing. It is safe to re-run, for example after adding a database.

```         
preprocessing/config.sh               pipeline settings; edit section 1 at the top of the file
.Renviron                             R paths (optional; see "Input data")
preprocessing/databases/
  human/                              human Bowtie 2 index            ┐
  phix/                               PhiX Bowtie 2 index             │ how to get them:
  synthetic_db_june_26/               synthetic-vector Bowtie 2 index │ preprocessing/databases/README.md
  kraken2/                            Kraken 2 + Bracken database     ┘
work/<BioProject>/                    pre-processing output (raw/, kneaddata/, kraken/, ...);
                                      kraken/bracken/ holds the reports the R analysis reads
data/                                 R intermediate files (bracken_phyloseqs/, ps_merged*.rds)
results/figures/ tables/ maaslin2/    R analysis output
```

Put each database in its folder and run `bash setup.sh` again to check it. Outputs are then organised automatically: each pre-processing step writes to its own folder under `work/<BioProject>/`, and the R analysis reads the Bracken reports from there, writes intermediate files to `data/` and figures and tables to `results/`. To keep databases or intermediate files on another disk, change the folder paths in section 1 of `preprocessing/config.sh` and run `bash setup.sh` again; if you move `WORK_DIR`, also set `VMB_BRACKEN_DIR` in `.Renviron` (see "Input data"). To add a decontamination index, put it in a new folder under `preprocessing/databases/` and add that folder to `KNEADDATA_DBS`.

### 3. Running

The full run is then:

``` bash
conda activate preproc
bash setup.sh                                          # folders, settings, database check
bash preprocessing/run_pipeline.sh -p PRJNA275349      # repeat for each BioProject (or --projects <file>)

conda activate ranalysis
Rscript run_all.R                                      # phyloseq conversion, database, figures and tables
```

## Example run

`example/` holds a small synthetic data set: 66 simulated runs of 1,500 read pairs (10 MB), with mock databases built on the fly. It runs the whole workflow, from raw reads to every figure and table, on a Linux laptop or virtual machine in about 6 minutes, using about 90 MB of disk space. With the conda environments created ([Setup](#setup), step 1):

``` bash
conda activate preproc
bash example/run_example.sh preprocess

conda activate ranalysis
bash example/run_example.sh analysis
```

Output goes to `example/output/`; the outputs of one run are in [`example/expected_output/`](example/expected_output/) for comparison. The data are simulated, so the results are not biologically meaningful. See [`example/README.md`](example/README.md) for what the data contain and which settings differ from the thesis.

## Disk space and memory

**Example data.** The example needs about 10 MB for its reads (in the repository) and about 90 MB for its output, and little memory: the Java tools are capped at 2 GB (Trimmomatic, `KNEADDATA_MAX_MEMORY`) and 1 GB (BBTools, `BBTOOLS_MEMORY`) in `example/example_config.sh`. A Linux virtual machine with 2 CPU cores is enough.

**Full data.** Most space goes to reads and databases:

- **Reads.** The pipeline stores each project's reads up to three times: raw, after Cutadapt and after KneadData. Two settings in section 1 of `preprocessing/config.sh` reduce this. `READ_CLEANUP="intermediate"` deletes the Cutadapt and depth-filter reads once KneadData has run. `READ_CLEANUP="all"` also deletes the raw and KneadData reads once a project is classified, keeping only logs, QC reports and the Kraken 2/Bracken reports that the R analysis needs. `KEEP_FASTQC_REPORTS=false` deletes the per-file FastQC reports once MultiQC has summarised them. `run_pipeline.sh` finishes one project before starting the next, so with `READ_CLEANUP="all"` only one project's reads are on disk at a time. Steps whose input reads were deleted cannot be re-run without downloading the reads again.
- **Kraken 2 database.** Kraken 2 loads its database into memory. Of the pre-built databases at <https://benlangmead.github.io/aws-indexes/k2>, the capped versions (for example Standard-8 and PlusPF-8) have indexes of about 7.5 GB, so they suit a machine with 8 GB or more of memory; larger databases need correspondingly more. With `KRAKEN_MEMORY_MAPPING=true` the database is read from disk instead, which needs far less memory but is slower. These databases use NCBI taxonomy names, so the GTDB taxon names in `R/05_taxa_pregnancy.R` and `R/06_taxa_age.R` need changing (see "What you need to run the analysis", item 3); the same page also has a GTDB-based database.
- **Human decontamination index.** The KneadData human index takes a few GB.
- **BBTools memory.** `repair.sh` and `fuse.sh` (step 06) choose their Java memory from the free memory they detect. On virtual machines this can come out at a few MB (step 06 prints "Detected memory too low" and seems to hang); set `BBTOOLS_MEMORY` in section 1 of `preprocessing/config.sh` (for example `"8g"`) to set it yourself. `repair.sh` holds reads in memory until their mates are found, so large samples can need several GB.

## Input data

| File | Contents |
|----|----|
| `samples.tsv` (repository root) | sample metadata, one row per run accession (columns below). Another file can be used by setting `VMB_METADATA`; `.csv` and `.tsv` are both read. |
| `work/<BioProject>/kraken/bracken/*_bracken.kreport` | Bracken-adjusted Kraken-style reports, one per sample, as written by `preprocessing/06_classify.sh`. `R/01_build_phyloseq.R` converts each project's reports into `data/bracken_phyloseqs/<BioProject>.rds` (a phyloseq object of Bracken species counts, samples as rows) and merges all `.rds` files in that folder. A project is converted again only when its reports change. |

To keep data elsewhere, set the paths in `.Renviron` (copy `.Renviron.example` to `.Renviron` and edit; `.Renviron` is ignored by git): `VMB_BRACKEN_DIR` for the folder holding the `<BioProject>/kraken/bracken/` folders (the pipeline's `WORK_DIR`), `VMB_DATA_DIR` for `data/` and `VMB_RESULT_DIR` for `results/`. Phyloseq objects built in another way can be used by putting them in `data/bracken_phyloseqs/` as `.rds` files.

Raw reads are public under the accessions in `run_accessions.txt` (BioProjects in `project_summary.tsv` and the thesis, Table 1); `preprocessing/` downloads, filters and classifies them. Reads were classified using an in-house Kraken 2 database that is not publicly available, so the Bracken reports are not distributed; another Kraken 2 database can be used instead (see `preprocessing/README.md`, "Databases").

**Taxonomy table** columns: `Kingdom`, `Phylum`, `Class`, `Order`, `Family`, `Genus`, `Species`

**Metadata columns** used (not all columns in `samples.tsv` are used):

| Column | Description |
|----|----|
| `run_accession` | run accession; must match the sample names (after removing `SAMPLE_NAME_SUFFIX`) |
| `bioproject` | BioProject accession |
| `geographic_region` | continent-level region of sample collection |
| `sequencing_instrument` | instrument model, e.g. `Illumina NovaSeq 6000` |
| `sex` | `F`/`M`; only `F` samples are kept |
| `age_years`, `bmi` | numeric, `NA` if not reported |
| `pregnant` | subject pregnancy status, `Y`/`N` |
| `cst` | VALENCIA community state type: `I`, `II`, `III`, `IV`, `V` (sub-types such as `IV-B` or `III-A` are accepted and pooled into the parent CST). `NA` for samples that are not in the filtered database. |

`samples.tsv` also holds descriptive columns that the analysis does not use: `biosample`, `sample_label` (sample name in the original study), `publication`, `country`, `sequencer_bin` (instrument family; recomputed by the code), `body_site` and `ethnicity` (as reported in each study's public records, not harmonised). `body_site`, `ethnicity` and `cst` were compiled only for the 2,122 samples in the filtered database and are `NA` for the other 346 samples; `ethnicity` is also `NA` where the study did not report it.

If your file uses different column names, change the names on the left of `METADATA_COLUMNS` in `R/00_setup.R`. Other settings that depend on the input (also in `R/00_setup.R`): `SAMPLE_NAME_SUFFIX`, `CONTAMINANT_TAXA` (taxon IDs specific to the Kraken 2 database used), `FILTER_ABUNDANCE`, `FILTER_PREVALENCE`; instrument families are set in `bin_sequencer()` (`R/functions.R`).

## Running

``` bash
conda activate ranalysis
Rscript run_all.R
```

Step 01 converts the Bracken reports of any project that is new or has changed (the others are reused from `data/bracken_phyloseqs/`), then rebuilds the merged and filtered database, so changes to the reports or the metadata (for example, added CSTs) are always picked up. Scripts can also be run one at a time from the repository root, in numerical order. MaAsLin2 writes its full output to `results/maaslin2/<analysis>/`.

## Community state types

The CSTs in `samples.tsv` were assigned with VALENCIA (France et al. 2020), a nearest-centroid classifier: each sample's relative-abundance profile is compared with reference centroids for 13 sub-CSTs, and the sample is placed in the most similar one. VALENCIA reports both the sub-CST and the CST (I, II, III, IV-A, IV-B, IV-C, V). In the thesis, CSTs were assigned on the filtered table (`ps_merged_filtered.rds`, 2,122 samples), and IV-A, IV-B and IV-C were pooled as CST IV. The method and the reference centroids are described in the VALENCIA paper and repository (<https://github.com/ravel-lab/VALENCIA>).

To assign CSTs to new data yourself:

1.  Run `R/01_build_phyloseq.R` with the `cst` column left as `NA`. It warns that CSTs are missing but still writes `ps_merged_filtered.rds`; scripts 02, 05 and 06 will not run until CSTs are added.

2.  Export the filtered counts in VALENCIA's input format: a CSV with one row per sample, a `sampleID` column, a `read_count` column (total reads) and one count column per taxon, with taxa named as in VALENCIA's reference centroids (`CST_centroids_012920.csv`). Check the VALENCIA repository for the exact format.

3.  Match your taxon names to VALENCIA's. VALENCIA's centroids use NCBI-style names, so GTDB names need converting. In the thesis, for example, *Bifidobacterium vaginale*, *B. swidsinskii* and *B. leopoldii* were summed as *Gardnerella vaginalis*, and *Fannyhessea vaginae* was renamed *Atopobium vaginae*; each VALENCIA column at genus or higher rank received all reads in that taxon.

4.  Run VALENCIA (Python 3 with pandas, scipy and matplotlib; it fails with `KeyError: 0` under pandas 3 or later, so install `pandas<3`):

    ``` bash
    python3 Valencia.py -ref CST_centroids_012920.csv -i valencia_input.csv -o valencia_results
    ```

    This writes `valencia_results.csv`, with the `sampleID` and `CST` of each sample.

5.  Copy the CSTs into the metadata by accession, then run `run_all.R` again:

    ``` r
    valencia <- read.csv("valencia_results.csv")
    samples  <- read.delim("samples.tsv", check.names = FALSE)
    samples$cst <- valencia$CST[match(samples$run_accession, valencia$sampleID)]
    write.table(samples, "samples.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    ```

## Methods summary

Download, quality filtering and classification are summarised in `preprocessing/README.md`. The R analysis:

- **Conversion** (`01`): each project's Bracken-adjusted Kraken-style reports (`<sample>_bracken.kreport`, species-level estimates only) are combined into one BIOM table with kraken-biom (default settings, JSON output) and read with `phyloseq::import_biom()`. Taxonomy columns are named Kingdom–Species from their `k__`…`s__` prefixes, which are then removed (kraken-biom stores the species epithet without the genus name); file-name suffixes such as `_bracken` and `_species` are removed from sample names; the OTU table is stored with samples as rows and taxa named by taxon ID.
- **Database construction** (`01`): per-project phyloseqs are merged; the suffix `_cutadapt` (added by `preprocessing/03_cutadapt.sh`) is removed from sample names; metadata (including CSTs) are attached by run accession (samples without both counts and metadata are dropped); *Homo sapiens* and *Betacoronavirus pandemicum* taxa and male samples are removed.
- **Metadata bins**: age groups `<20` (age \< 20), `20-30` (20 ≤ age ≤ 30), `30-40` (30 \< age ≤ 40), `40-50` (40 \< age ≤ 50), `>50`; BMI categories Underweight (\< 18.5), Healthy Weight (18.5–25), Overweight (\> 25 to 30), Obese (\> 30); all Illumina HiSeq models are pooled as one sequencer.
- **Filtering**: keep taxa with more than `FILTER_ABUNDANCE` of all reads, and taxa with more than one read in more than `FILTER_PREVALENCE` of samples; drop samples with no remaining reads.
- **CSTs** (`02`): pre-assigned with VALENCIA (see above); VALENCIA sub-types IV-A, IV-B and IV-C are pooled as CST IV.
- **Alpha diversity** (simple taxa richness = observed taxa; Shannon) is computed on the unfiltered table so that rare taxa are counted.
- **Beta diversity**: zeros in the filtered count table are replaced (zCompositions, CZM), the table is CLR-transformed (CoDaSeq), and a PCA is run on the CLR values. Grouping is tested with PERMANOVA (`adonis2`, Euclidean distance on CLR values, 999 permutations); dispersion with `betadisper` on Euclidean distances in the space of the first three principal components.
- **MaAsLin2** (Mallick et al. 2021): variable of interest (e.g. Pregnant, Age) as a fixed effect; BioProject, sequencer and geographic region as random intercepts; otherwise defaults (TSS normalisation, log2 transform, linear model, Benjamini–Hochberg correction). Age is standardised by MaAsLin2's default, so age coefficients are per 1 SD of age. Pregnancy uses `N` as the reference level.
- **GAMs** (mgcv; Wood 2011): `y ~ s(Age) + s(BioProject, bs = "re") + s(SequencerBin, bs = "re") + s(Geography, bs = "re")`, fitted by REML, where `y` is a diversity index or a taxon's percentage of relative abundance. Fig. 12 fits the model separately within pregnant and non-pregnant samples.
- Relative abundance is computed over the taxa in the filtered table (or the genus-agglomerated filtered table), not over all classified reads.

## Steps not included in this repository

- CST assignment with VALENCIA (results supplied in `samples.tsv`; see [Community state types](#community-state-types)).

## Reproducibility notes

- Fig. 6 taxon colours beyond the eight Okabe–Ito colours are generated by `Polychrome::createPalette()`, which is random. A seed is set (`SEED` in `00_setup.R`), so colours are reproducible.
- PERMANOVA p-values depend on random permutations; a seed is set for reproducibility.

## Use of AI assistance

Claude (Claude Opus 5.5, an AI assistant made by Anthropic) was used in November 2026 to prepare this repository for publication. Claude:

- wrote the README files and designed the repository layout;
- wrote and revised the comments in the code;
- restructured the original scripts into the numbered, configurable scripts here (shared helper functions, `setup.sh`, the conda environment files in `envs/`, `preprocessing/config.example.sh`, `.Renviron.example`), keeping the analysis methods and parameters of the original code;
- added the `cst`, `body_site` and `ethnicity` columns to `samples.tsv` from the thesis metadata;
- created the synthetic example data set and its scripts (`example/`), and selected the example outputs in `example/expected_output/`.

AI-assisted changes were reviewed by Anna McCartan, who is responsible for the content of this repository.

## References

- Dabdoub SM (2016) kraken-biom: enabling interoperative format conversion for Kraken results. <https://github.com/smdabdoub/kraken-biom>
- France MT et al. (2020) VALENCIA: a nearest centroid classification method for vaginal microbial communities based on composition. *Microbiome* 8:166. <https://doi.org/10.1186/s40168-020-00934-6>
- Mallick H et al. (2021) Multivariable association discovery in population-scale meta-omics studies. *PLoS Comput Biol* 17:e1009442. <https://doi.org/10.1371/journal.pcbi.1009442>
- McMurdie PJ, Holmes S (2013) phyloseq: an R package for reproducible interactive analysis and graphics of microbiome census data. *PLoS One* 8:e61217. <https://doi.org/10.1371/journal.pone.0061217>
- Wood SN (2011) Fast stable restricted maximum likelihood and marginal likelihood estimation of semiparametric generalized linear models. *J R Stat Soc B* 73:3–36. <https://doi.org/10.1111/j.1467-9868.2010.00749.x>
