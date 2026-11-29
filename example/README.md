# Synthetic example data set

A small, entirely synthetic data set for running the whole workflow on a Linux laptop or virtual machine: pre-processing from raw reads to Bracken reports, then the R analysis that produces every thesis figure and table. Two commands run it in about 6 minutes on 2 CPU cores, using about 90 MB of disk space, with no cloud resources and no downloads.

**The data are simulated. None of the example results are biologically meaningful,** and none of them correspond to the thesis results. The example shows that the code runs and how the steps fit together.

## Running it

The example needs Linux, like the rest of the workflow (bash 4 or later and GNU command-line tools; see "Requirements" in the main `README.md`), and the same two conda environments as the full analysis. Install conda, then:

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

Then, from the repository root:

``` bash
conda activate preproc
bash example/run_example.sh preprocess   # about 5 minutes

conda activate ranalysis
bash example/run_example.sh analysis     # about 1 minute
```

`preprocess`:

1.  builds the example databases from `references/` (`scripts/build_example_databases.sh`);
2.  links each run's reads into `output/work/<BioProject>/raw/`, in place of the SRA download step;
3.  runs `preprocessing/run_pipeline.sh` for the four example BioProjects (raw-read QC, Cutadapt, read counts, depth filter, KneadData, QC, Kraken 2/Bracken), ending with the Bracken reports in `output/work/<BioProject>/kraken/bracken/`.

`analysis`:

4.  runs `run_all.R` on those Bracken reports and `samples.tsv`: conversion to phyloseq objects, database construction, then every figure and table.

Everything is written to `output/` (about 90 MB, ignored by git); delete it to start again. Nothing outside `example/output/` is changed. The R step uses its own paths even if `.Renviron` in the repository root points elsewhere.

```         
output/
  databases/          mock Bowtie 2 indexes and Kraken 2/Bracken database
  work/<BioProject>/  pre-processing output and reports (layout in preprocessing/README.md);
                      kraken/bracken/ holds the Bracken reports
  data/               bracken_phyloseqs/<BioProject>.rds, ps_merged.rds, ps_merged_filtered.rds
  results/            figures/, tables/, maaslin2/, sessionInfo.txt
```

## Expected output

`expected_output/` holds the outputs of one run of the example, so the results can be browsed without running anything. It has the same layout as `output/`, but keeps only the small, readable files:

- `results/figures/`: every figure (PDF), named after the thesis figure it reproduces;
- `results/tables/`: every table and statistics summary (CSV);
- `results/maaslin2/<analysis>/`: MaAsLin2 `all_results.tsv` and `significant_results.tsv`;
- `results/sessionInfo.txt`: R and package versions of the run (local paths replaced by `<conda>`);
- `work/<BioProject>/kraken/bracken/`: the Bracken reports, where pre-processing hands over to the R analysis;
- `work/<BioProject>/reports/`: read counts before filtering (`*_orig_seqs.tsv`) and after the depth filter (`*_depth_filter.tsv`).

Reads, databases, intermediate files, logs, `.rds` files and MultiQC reports are left out; running the example re-creates them. The run was on ARM64 Linux (Ubuntu 26.04, R 4.5.3). On another machine the Bracken reports and counts should be identical, and statistics should agree to about nine significant digits; later digits can differ between processors and maths libraries. As above, **these are results from simulated data, not thesis results.**

## Contents

```         
example/
  README.md                         this file
  run_example.sh                    run everything (above)
  expected_output/                  outputs of one example run (see "Expected output")
  example_config.sh                 pipeline settings for the example
  samples.tsv                       sample metadata (same columns as ../samples.tsv)
  reads/<BioProject>/               paired FASTQ files, <run>_1.fastq.gz and <run>_2.fastq.gz (9.7 MB)
  references/
    kraken_library.fa               mock genomes for the Kraken 2 database
    taxonomy/names.dmp, nodes.dmp   mock taxonomy
    human_mock.fa, phix_mock.fa,    mock decontamination references
    synthetic_vector_mock.fa
  scripts/
    make_example_data.py            generates reads/, references/ and samples.tsv
    build_example_databases.sh      builds the databases from references/
```

## The synthetic data

- **Runs**: 66 runs in four mock BioProjects of 16–17 runs each. Each project has its own country, region and sequencing instrument, and its own random multipliers on taxon abundance (a mock batch effect). Each run has 1,500 read pairs of 100 bp.

  | BioProject | Region        | Instrument            |
  |------------|---------------|-----------------------|
  | EXPRJ01    | North America | Illumina NovaSeq 6000 |
  | EXPRJ02    | Europe        | Illumina HiSeq 2500   |
  | EXPRJ03    | Africa        | Illumina NextSeq 500  |
  | EXPRJ04    | Asia          | Illumina HiSeq 4000   |

- **Genomes**: random DNA sequences, 30 kb per species. Species of one genus are copies of a random genus sequence with 8% of positions changed. Taxa carry the GTDB names used in the thesis, because `R/05_taxa_pregnancy.R` and `R/06_taxa_age.R` look taxa up by name. These include *Lactobacillus crispatus*, *L. iners*, *L. jensenii* and *L. gasseri*; *Bifidobacterium vaginale*, *B. swidsinskii*, *B. leopoldii* and *B.* sp947292085; and *Limosilactobacillus vaginalis*, *Prevotella amnii* and *Sneathia vaginalis*. The *Homo sapiens* and SARS-CoV-2 (*Betacoronavirus pandemicum*) entries use the taxon IDs in `CONTAMINANT_TAXA` (`R/00_setup.R`), so the R code needs no changes. Other taxon IDs are small numbers with no meaning outside the example.

- **Communities**: each sample is given a community state type (CST) and a composition typical of it: *L. crispatus* (I), *L. gasseri* (II), *L. iners* (III), mixed anaerobes (IV) or *L. jensenii* (V). Pregnancy makes Lactobacillus-dominated CSTs and *Limosilactobacillus vaginalis* more likely, and *Streptococcus*, *Sneathia*, *P. amnii* and *B.* sp947292085 less likely. Bifidobacterium increases with age, *L. crispatus* decreases, and CST IV becomes more common above 40. The CSTs in `samples.tsv` are the simulated ones; VALENCIA was not run.

- **Metadata**: about half the women are pregnant (ages 19–33); the others are 18–62. Age is missing for 3 runs and BMI for 7.

- **Reads**: simulated with position-dependent, binned base qualities and matching errors. The mix includes:

  - fragments shorter than the read, so the read runs into the adapter;
  - reads with low-quality tails;
  - human (2–12%), PhiX (1%) and synthetic-vector reads;
  - reads from organisms that are not in the database (3–25%, left unclassified);
  - SARS-CoV-2 reads in a few samples.

Every filter in the workflow removes something:

| Step | What is removed | Runs |
|----|----|----|
| Pairing check (03) | run without a reverse-read file | EXR051 |
| Read-depth filter (04) | runs outside `MIN_READS`–`MAX_READS` | EXR011 (too few), EXR026 (too many) |
| Cutadapt (03) / Trimmomatic (05) | adapters, short and low-quality reads | all |
| KneadData (05) | human, PhiX and synthetic-vector reads | all |
| Classified-read minimum (06) | run with fewer than 200 classified reads | EXR061 |
| `CONTAMINANT_TAXA` (R, 01) | *Homo sapiens* and SARS-CoV-2 taxa | e.g. EXR004 |
| Sex filter (R, 01) | male samples | EXR033, EXR034 |
| Prevalence filter (R, 01) | *Escherichia coli* (in 2 of 60 samples) |  |

This leaves 60 samples and 15 taxa for the analysis.

## Settings that differ from the thesis

`example_config.sh` starts from your `preprocessing/config.sh`, if it exists, or else from `config.example.sh`. This reuses any conda environments and tool paths you have set there. It then sends all output to `output/` and changes only the settings that depend on the size of the data set:

| Setting                           | Example       | Thesis               |
|-----------------------------------|---------------|----------------------|
| `MIN_READS` / `MAX_READS`         | 1,000 / 2,000 | 100,000 / 40,000,000 |
| `BRACKEN_THRESHOLD`               | 10            | 50                   |
| `BRACKEN_READ_LENGTH`             | 100           | 151                  |
| `THREADS`, `KNEADDATA_MAX_MEMORY` | 2, 2000m      | 16, 10000m           |
| `BBTOOLS_MEMORY`                  | 1g            | automatic            |
| `KEEP_FASTQC_REPORTS`             | false         | true                 |

`KEEP_FASTQC_REPORTS=false` deletes the per-file FastQC reports once MultiQC has summarised them; they would otherwise be most of the example's output. `BBTOOLS_MEMORY` sets the Java memory of BBTools `repair.sh` and `fuse.sh` in step 06: their automatic setting can come out at a few MB on virtual machines, which makes the step appear to hang. S3 and EC2 settings are switched off. All other parameters, and all R settings, are the thesis values.

## Regenerating the data

The data are generated by `scripts/make_example_data.py`, which needs only the Python 3 standard library. Its output is identical for the same `--seed` (default 2026).

``` bash
python3 example/scripts/make_example_data.py              # rewrite reads/, references/, samples.tsv
python3 example/scripts/make_example_data.py --seed 7 --out /tmp/other_example
```
