# =============================================================================
# 00_setup.R
# Shared configuration for every analysis script: packages, file paths,
# analysis constants, colour palettes and the ggplot2 theme.
#
# Each numbered script starts with source("R/00_setup.R"). Run scripts from
# the repository root (or use run_all.R).
# =============================================================================

suppressPackageStartupMessages({
  library(phyloseq)    # microbiome data container
  library(ggplot2)     # plotting
  library(patchwork)   # combining plots: `+`, `/`, plot_layout()
  library(dplyr)       # data manipulation
  library(Polychrome)  # createPalette(): large qualitative palettes
  library(ggokabeito)  # colour-blind-safe Okabe-Ito scales
})

source("R/functions.R")

# ---- File paths ----------------------------------------------------------------
# Paths are read from environment variables so that no machine-specific path is
# stored in the code. Set them in a .Renviron file in the repository root (see
# .Renviron.example), e.g.
#   VMB_BRACKEN_DIR=/path/to/your/work
#   VMB_DATA_DIR=/path/to/your/data
#   VMB_RESULT_DIR=/path/to/your/results
#   VMB_METADATA=/path/to/your/metadata.tsv
# If unset, ./work, ./data, ./results and ./samples.tsv (relative to the
# repository root) are used.
BRACKEN_REPORT_DIR <- Sys.getenv("VMB_BRACKEN_DIR", unset = "work")    # pipeline WORK_DIR
DATA_DIR           <- Sys.getenv("VMB_DATA_DIR",    unset = "data")
RESULT_DIR         <- Sys.getenv("VMB_RESULT_DIR",  unset = "results")

# Inputs (see README, "Input data")
# Bracken reports: <BRACKEN_REPORT_DIR>/<BioProject>/kraken/bracken/<sample>_bracken.kreport,
# as written by preprocessing/06_classify.sh. 01_build_phyloseq.R converts each
# project's reports into BRACKEN_PS_DIR/<BioProject>.rds (with kraken-biom) and
# merges every .rds file in BRACKEN_PS_DIR.
BRACKEN_REPORT_PATTERN <- "_bracken(_species)?\\.kreport$"
KRAKEN_BIOM    <- Sys.getenv("VMB_KRAKEN_BIOM", unset = "kraken-biom")   # kraken-biom executable
BRACKEN_PS_DIR <- file.path(DATA_DIR, "bracken_phyloseqs")                 # per-project phyloseqs (*.rds) of Bracken counts
METADATA_PATH  <- Sys.getenv("VMB_METADATA", unset = "samples.tsv")       # one row per run accession, incl. pre-assigned CST

# Intermediate files, in the order they are written
PS_ALL_PATH      <- file.path(DATA_DIR, "ps_merged.rds")           # 01: all classified samples, raw Bracken counts
PS_FILTERED_PATH <- file.path(DATA_DIR, "ps_merged_filtered.rds")  # 01: after abundance/prevalence filtering (used by 02-06)

FIG_DIR     <- file.path(RESULT_DIR, "figures")
TABLE_DIR   <- file.path(RESULT_DIR, "tables")
MAASLIN_DIR <- file.path(RESULT_DIR, "maaslin2")
for (d in c(FIG_DIR, TABLE_DIR, MAASLIN_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- Database construction (01_build_phyloseq.R) -----------------------------------
# Column headers in samples.tsv (left) -> names used in the code (right).
# Every column listed is required, except cst, which may be absent before CSTs
# are assigned (README.md, "Community state types"). To use a metadata file
# with other headers, change the names on the left.
METADATA_COLUMNS <- c(
  run_accession         = "Accession",            # run accession; must match the sample names
  bioproject            = "BioProject",           # BioProject accession
  geographic_region     = "Geography",            # continent-level region
  sequencing_instrument = "SequencingInstrument", # instrument model, e.g. "Illumina NovaSeq 6000"
  sex                   = "Sex",                  # F / M; only F samples are kept
  age_years             = "Age",                  # numeric, NA if not reported
  bmi                   = "BMI",                  # numeric, NA if not reported
  pregnant              = "Pregnant",             # Y / N
  cst                   = "CST"                   # VALENCIA CST (I-V; sub-types such as IV-B are pooled)
)

# Text removed from the end of sample names in the Bracken phyloseqs, so that they
# match the run accessions in the metadata (added by preprocessing/03_cutadapt.sh).
SAMPLE_NAME_SUFFIX <- "_cutadapt"

# Taxon IDs removed from the merged table: the Homo sapiens and Betacoronavirus
# pandemicum (SARS-CoV-2) entries of the custom Kraken 2 database used in the
# thesis. IDs are database-specific; replace them if you use another database.
CONTAMINANT_TAXA <- c("2086542672", "341128742")

# Taxon filtering
FILTER_ABUNDANCE  <- 0.0001  # keep taxa with > 0.01% of all reads in the table
FILTER_PREVALENCE <- 0.05    # keep taxa with > 1 read in more than 5% of samples

# ---- Analysis constants ----------------------------------------------------------
# Technical/batch covariates. Used as random intercepts in MaAsLin2 and as
# random-effect smooths, s(x, bs = "re"), in the mgcv GAMs. The order sets the
# row order of the GAM summary tables (as shown under the thesis figures).
RANDOM_EFFECTS <- c("BioProject", "SequencerBin", "Geography")

# sample_data columns that the analysis scripts expect (AgeBin, BMIBin and
# SequencerBin are created in 01_build_phyloseq.R; CST comes from the metadata)
REQUIRED_SAMPLE_COLS <- c(
  "BioProject",        # BioProject accession
  "Geography",         # continent-level region
  "SequencerBin",      # instrument family (HiSeq models pooled)
  "Pregnant",          # "Y" / "N"
  "Age", "BMI",        # numeric; NA where not reported
  "AgeBin", "BMIBin",  # categorical bins of Age and BMI
  "CST"                # community state type (I-V), assigned beforehand with VALENCIA
)

SEED <- 12  # fixes palette generation and PERMANOVA permutations

# ---- Colour palettes -----------------------------------------------------------------
okabe_ito <- palette.colors(palette = "Okabe-Ito")[2:9]  # Okabe-Ito without black (8 colours)

# One colour per BioProject; the first 8 projects (alphabetically) get the
# Okabe-Ito colours, the rest are generated by Polychrome.
make_project_palette <- function(projects, seed = SEED) {
  projects <- sort(unique(as.character(projects)))
  set.seed(seed)
  pal <- createPalette(length(projects), seedcolors = okabe_ito, range = c(20, 80))
  setNames(unname(pal), projects)
}

cst_levels   <- c("I", "II", "III", "IV", "V")
cst_palette  <- setNames(okabe_ito[c(1, 2, 3, 6, 7)], cst_levels)  # orange, sky blue, bluish green, vermillion, reddish purple
preg_palette <- c(N = "#D3D3D3", Y = unname(okabe_ito[2]))          # grey, sky blue
smooth_colour <- "#D35D0D"                                          # orange trend lines (Figs. 8, 9, 11c)

# ---- Plot theme ----------------------------------------------------------------------------
# Large text sizes: figures were exported at a large size and scaled down in the thesis.
common_theme <- function(legend_position = "right") {
  theme_classic() + theme(
    plot.title      = element_text(size = 24, face = "bold"),
    plot.subtitle   = element_text(size = 18),
    axis.title.x    = element_text(size = 24, face = "bold"),
    axis.title.y    = element_text(size = 24, face = "bold"),
    axis.text.y     = element_text(size = 24),
    axis.text.x     = element_text(size = 24, angle = 45, hjust = 1, vjust = 1),
    strip.text.x    = element_text(size = 18, face = "bold"),
    legend.position = legend_position,
    legend.title    = element_text(size = 24, face = "bold"),
    legend.text     = element_text(size = 24)
  )
}
