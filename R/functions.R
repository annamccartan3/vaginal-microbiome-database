# =============================================================================
# functions.R
# Helper functions shared by the analysis scripts. Sourced by 00_setup.R.
#
# Bracken reports -> phyloseq
#   bracken_to_phyloseq()    combine Bracken reports into one phyloseq (kraken-biom)
#   import_bracken_projects() convert each project's reports, skipping up-to-date ones
# Metadata
#   read_sample_metadata()   read the metadata table and standardise column names
#   bin_age(), bin_bmi()     categorical age groups and BMI categories
#   bin_sequencer()          pool instrument models into families
#   pool_cst()               collapse VALENCIA sub-CSTs (e.g. IV-B) into CSTs I-V
# Data access
#   check_sample_data()      stop early if expected sample_data columns are missing
#   check_cst()              stop early if any sample has no CST
#   otu_samples_by_row()     OTU table as a data.frame, samples as rows
#   relative_abundance()     OTU table as % relative abundance, samples as rows
#   find_taxa()              taxon IDs for a genus (and optionally species)
#   taxon_data()             sample_data + % abundance of one taxon
# Models
#   run_maaslin_analysis()   MaAsLin2 mixed model for one fixed effect
#   maaslin_stats()          coefficient / q-value for selected taxa
#   fit_gam()                mgcv GAM: response ~ s(x) + random-effect smooths
#   gam_smooth_table()       edf and p-value per smooth term (thesis tables)
# Plots and output
#   plot_taxon_by_group()    box + jitter of one taxon by pregnancy (Fig. 10)
#   plot_taxon_by_age()      scatter + smoother of one taxon vs age (Figs. 11, 12)
#   save_plot(), save_table()
#
# Functions use objects defined in 00_setup.R (palettes, theme, RANDOM_EFFECTS,
# METADATA_COLUMNS, MAASLIN_DIR, FIG_DIR, TABLE_DIR).
# =============================================================================

# ---- Bracken reports -> phyloseq --------------------------------------------------------
# Converts the Bracken-adjusted, Kraken-style reports written by the pipeline
# (preprocessing/06_classify.sh: <sample>_bracken.kreport) into a phyloseq
# object of species counts:
#   1. kraken-biom (Dabdoub 2016) combines the reports into one BIOM table (JSON).
#   2. phyloseq::import_biom() reads it (McMurdie & Holmes 2013).
#   3. Taxonomy columns are named by rank (Kingdom ... Species) from the prefix
#      of their entries (k__, p__, ... s__), and the prefixes are removed.
#      kraken-biom stores the species epithet only (e.g. "crispatus").
#   4. Common file-name suffixes (_bracken, _species, _kraken2, _L00#, ...) are
#      removed from the sample names. The "_cutadapt" suffix added by the
#      pipeline is kept here and removed in 01_build_phyloseq.R
#      (SAMPLE_NAME_SUFFIX).
#   5. The OTU table is stored with samples as rows (taxa_are_rows = FALSE);
#      taxa are named by the taxon IDs of the Kraken 2 database.
# Only the Bracken reports are used, which hold the species-level Bracken
# estimates; reads that Kraken 2 could not place at species level are not
# included.
bracken_to_phyloseq <- function(report_files, kraken_biom = KRAKEN_BIOM) {
  if (length(report_files) == 0) stop("No Bracken reports given", call. = FALSE)
  if (Sys.which(kraken_biom) == "") {
    stop("kraken-biom not found: ", kraken_biom,
         " (it is in envs/ranalysis.yml; see README.md, 'Setup')", call. = FALSE)
  }

  # 1. Reports -> BIOM. kraken-biom names each sample after its file name
  #    without the extension.
  json <- tempfile(fileext = ".json")
  on.exit(unlink(json), add = TRUE)
  status <- system2(kraken_biom, c(shQuote(report_files), "-o", shQuote(json), "--fmt", "json"),
                    stdout = FALSE)
  if (status != 0 || !file.exists(json)) {
    stop("kraken-biom failed (exit status ", status, ")", call. = FALSE)
  }

  # 2. Read the BIOM table.
  ps <- import_biom(json)

  # 3. Taxonomy: name columns by rank from their prefixes (the ranks present
  #    depend on the database), then remove the prefixes.
  rank_names    <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  rank_prefixes <- c("k", "p", "c", "o", "f", "g", "s")
  tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
  for (col in seq_len(ncol(tax))) {
    first <- tax[[col]][!is.na(tax[[col]])][1]  # first non-missing entry of the column
    hit <- which(vapply(rank_prefixes,
                        function(p) isTRUE(grepl(paste0("^[", p, toupper(p), "]__"), first)),
                        logical(1)))
    if (length(hit) == 1) colnames(tax)[col] <- rank_names[hit]
  }
  unnamed <- setdiff(colnames(tax), rank_names)
  if (length(unnamed) > 0) warning("Taxonomy column(s) without a recognised rank prefix: ",
                                   paste(unnamed, collapse = ", "), call. = FALSE)
  tax[] <- lapply(tax, function(x) sub("^[kKpPcCoOfFgGsS]__", "", x))
  tax <- as.matrix(tax)

  # 4. Sample names (taxa as rows while renaming).
  otu <- as(otu_table(ps), "matrix")
  if (!taxa_are_rows(ps)) otu <- t(otu)
  samples <- gsub("_L00[0-9]|_final|\\.fastq|_kraken2?|_bracken|_species", "", colnames(otu))
  samples <- sub("[_.-]+$", "", samples)  # then any trailing _ . -
  if (anyDuplicated(samples)) {
    stop("Sample names are not unique after removing suffixes: ",
         paste(unique(samples[duplicated(samples)]), collapse = ", "), call. = FALSE)
  }
  colnames(otu) <- samples

  # 5. Samples as rows.
  otu <- t(otu)
  stopifnot("taxon IDs differ between the OTU and taxonomy tables" =
              all(colnames(otu) %in% rownames(tax)))
  phyloseq(otu_table(otu, taxa_are_rows = FALSE), tax_table(tax))
}

# Convert the Bracken reports of every project into one phyloseq per project.
# Projects are the sub-folders of `report_dir` (the pipeline's WORK_DIR) that
# contain kraken/bracken/ with files matching `pattern`. Each is saved as
# <ps_dir>/<project>.rds and is only rebuilt when a report is newer than it.
# Returns the project names found (invisibly); none is fine when ps_dir already
# holds .rds files (e.g. phyloseqs built elsewhere).
import_bracken_projects <- function(report_dir = BRACKEN_REPORT_DIR, ps_dir = BRACKEN_PS_DIR,
                                    pattern = BRACKEN_REPORT_PATTERN) {
  dir.create(ps_dir, showWarnings = FALSE, recursive = TRUE)
  project_dirs <- list.dirs(report_dir, recursive = FALSE)
  project_dirs <- project_dirs[dir.exists(file.path(project_dirs, "kraken", "bracken"))]
  if (length(project_dirs) == 0) {
    message("No Bracken report folders (<project>/kraken/bracken/) in ", report_dir,
            "; using the .rds files already in ", ps_dir)
    return(invisible(character(0)))
  }
  for (d in project_dirs) {
    project <- basename(d)
    reports <- list.files(file.path(d, "kraken", "bracken"), pattern = pattern, full.names = TRUE)
    out <- file.path(ps_dir, paste0(project, ".rds"))
    if (length(reports) == 0) {
      message(project, ": no Bracken reports; skipped")
    } else if (file.exists(out) && file.mtime(out) >= max(file.mtime(reports))) {
      message(project, ": ", basename(out), " is up to date")
    } else {
      message(project, ": converting ", length(reports), " Bracken reports with kraken-biom")
      ps <- bracken_to_phyloseq(reports)
      saveRDS(ps, out)
      message(project, ": ", nsamples(ps), " samples, ", ntaxa(ps), " taxa -> ", out)
    }
  }
  invisible(basename(project_dirs))
}

# ---- Metadata ------------------------------------------------------------------------

# Read the sample metadata (.tsv/.txt = tab-separated, otherwise comma-separated).
# Columns listed in `column_map` (METADATA_COLUMNS in 00_setup.R) are renamed to
# the names used in the code; any other columns are kept as they are. "" and "NA"
# are read as missing. Rows are named by run accession.
read_sample_metadata <- function(path, column_map = METADATA_COLUMNS) {
  if (!file.exists(path)) stop("Metadata file not found: ", path, call. = FALSE)
  sep  <- if (grepl("\\.(tsv|txt)$", path, ignore.case = TRUE)) "\t" else ","
  meta <- read.table(path, sep = sep, header = TRUE, quote = "\"", comment.char = "",
                     na.strings = c("", "NA"), check.names = FALSE, stringsAsFactors = FALSE)

  hit <- names(meta) %in% names(column_map)
  names(meta)[hit] <- unname(column_map[names(meta)[hit]])

  # A missing CST column is allowed (e.g. before CSTs have been assigned); it is
  # filled with NA and 01_build_phyloseq.R warns about it.
  if (!"CST" %in% names(meta)) {
    message("No CST column in ", path, "; CST set to NA")
    meta$CST <- NA_character_
  }

  required <- unique(unname(column_map))
  missing_cols <- setdiff(required, names(meta))
  if (length(missing_cols) > 0) {
    stop("Metadata is missing column(s): ", paste(missing_cols, collapse = ", "),
         "\nSee README.md, 'Input data'.", call. = FALSE)
  }
  if (anyDuplicated(meta$Accession)) stop("Duplicated run accessions in ", path, call. = FALSE)
  rownames(meta) <- meta$Accession
  meta
}

# Missing values stay NA in all of the binning functions below.

# Age groups (years):  <20 | 20-30 | 30-40 | 40-50 | >50
# Boundaries: age < 20; 20 <= age <= 30; 30 < age <= 40; 40 < age <= 50; age > 50.
bin_age <- function(age) {
  out <- rep(NA_character_, length(age))
  out[which(age < 20)]                <- "<20"
  out[which(age >= 20 & age <= 30)]   <- "20-30"
  out[which(age >  30 & age <= 40)]   <- "30-40"
  out[which(age >  40 & age <= 50)]   <- "40-50"
  out[which(age >  50)]               <- ">50"
  factor(out, levels = c("<20", "20-30", "30-40", "40-50", ">50"))
}

# BMI categories (kg/m^2). Boundaries: BMI < 18.5; 18.5 <= BMI <= 25; 25 < BMI <= 30; BMI > 30.
bin_bmi <- function(bmi) {
  out <- rep(NA_character_, length(bmi))
  out[which(bmi < 18.5)]               <- "Underweight"
  out[which(bmi >= 18.5 & bmi <= 25)]  <- "Healthy Weight"
  out[which(bmi >  25 & bmi <= 30)]    <- "Overweight"
  out[which(bmi >  30)]                <- "Obese"
  factor(out, levels = c("Underweight", "Healthy Weight", "Overweight", "Obese"))
}

# Instrument families (Fig. 5b). All HiSeq models are pooled; other models are
# renamed to their family. Instruments not listed here become NA (with a warning):
# add them to `families` when using other data.
bin_sequencer <- function(instrument,
                          families = c("Illumina HiSeq 2000"   = "Illumina HiSeq",
                                       "Illumina HiSeq 2500"   = "Illumina HiSeq",
                                       "Illumina HiSeq 4000"   = "Illumina HiSeq",
                                       "Illumina HiSeq X Ten"  = "Illumina HiSeq",
                                       "Illumina NovaSeq 6000" = "Illumina NovaSeq",
                                       "Illumina NextSeq 500"  = "Illumina NextSeq",
                                       "Illumina MiSeq"        = "Illumina MiSeq",
                                       "454 GS FLX Titanium"   = "454 GS FLX Titanium")) {
  out <- unname(families[as.character(instrument)])
  unknown <- unique(instrument[is.na(out) & !is.na(instrument)])
  if (length(unknown) > 0) warning("Unmapped sequencing instrument(s): ", paste(unknown, collapse = ", "))
  factor(out, levels = unique(families))
}

# Community state types. VALENCIA reports CSTs I, II, III, IV-A, IV-B, IV-C and V
# (and finer sub-CSTs such as I-A or IV-C3). Everything after the first "-" is
# dropped, so sub-types are pooled into the five CSTs used in the thesis.
# Values that are not a known CST stop with an error.
pool_cst <- function(cst, levels = cst_levels) {
  cst <- trimws(as.character(cst))
  out <- sub("-.*$", "", cst)
  bad <- unique(cst[!is.na(out) & !out %in% levels])
  if (length(bad) > 0) stop("Unrecognised CST value(s): ", paste(bad, collapse = ", "), call. = FALSE)
  factor(out, levels = levels)
}

# ---- Data access ------------------------------------------------------------------

check_sample_data <- function(ps, cols = REQUIRED_SAMPLE_COLS) {
  missing_cols <- setdiff(cols, colnames(sample_data(ps)))
  if (length(missing_cols) > 0) {
    stop("sample_data is missing column(s): ", paste(missing_cols, collapse = ", "),
         "\nSee README.md, 'Input data'.", call. = FALSE)
  }
  invisible(ps)
}

# Stop if any sample lacks a CST (needed by 02, 05 and 06).
check_cst <- function(ps) {
  check_sample_data(ps, "CST")
  n_missing <- sum(is.na(sample_data(ps)$CST))
  if (n_missing > 0) {
    stop(n_missing, " of ", nsamples(ps), " samples have no CST. Add CSTs to the metadata ",
         "(README.md, 'Community state types'), then rebuild the database with ",
         "R/01_build_phyloseq.R.", call. = FALSE)
  }
  invisible(ps)
}

# OTU table as a data.frame with samples as rows, whatever the phyloseq orientation.
otu_samples_by_row <- function(ps) {
  otu <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) otu <- t(otu)
  as.data.frame(otu)
}

# Percentage relative abundance (samples as rows). The denominator is the sum over
# the taxa present in `ps` (i.e. after filtering / genus agglomeration), not all
# classified reads. Samples with zero total reads give 0 rather than NaN.
relative_abundance <- function(ps) {
  otu <- otu_samples_by_row(ps)
  rel <- 100 * otu / rowSums(otu)
  rel[is.na(rel)] <- 0
  rel
}

# Taxon IDs whose Genus (and, if given, Species epithet) match. Matching the epithet
# within a genus avoids ambiguity (e.g. "vaginalis" occurs in several genera).
find_taxa <- function(ps, genus, species = NULL) {
  tax  <- as.data.frame(tax_table(ps))
  keep <- tax$Genus %in% genus
  if (!is.null(species)) keep <- keep & tax$Species %in% species
  ids <- rownames(tax)[keep]
  if (length(ids) == 0) {
    stop("No taxon found for genus '", paste(genus, collapse = "/"), "'",
         if (!is.null(species)) paste0(", species '", paste(species, collapse = "/"), "'"),
         call. = FALSE)
  }
  ids
}

# Display name of a taxon: "Genus" or "Genus species".
taxon_name <- function(ps, taxon) {
  tax <- as.data.frame(tax_table(ps))[taxon, , drop = FALSE]
  if ("Species" %in% names(tax) && !is.na(tax$Species) && taxa_level(ps) == "species") {
    paste(tax$Genus, tax$Species)
  } else {
    tax$Genus
  }
}

# "genus" if every taxon is a distinct genus (e.g. after tax_glom), else "species".
taxa_level <- function(ps) {
  tax <- as.data.frame(tax_table(ps))
  if (anyDuplicated(tax$Genus[!is.na(tax$Genus)]) == 0) "genus" else "species"
}

# sample_data of `ps` plus the % relative abundance of one taxon (column `Abundance`).
taxon_data <- function(ps, taxon) {
  d <- data.frame(sample_data(ps), check.names = FALSE)
  d$Abundance <- relative_abundance(ps)[rownames(d), taxon]
  d
}

# ---- MaAsLin2 ------------------------------------------------------------------------
# Fits, for every taxon in `ps_obj`:
#   log2(TSS-normalised abundance) ~ fixed_effect + (1|BioProject) + (1|SequencerBin) + (1|Geography)
# i.e. the variable of interest as a fixed effect and the technical covariates as
# random intercepts; all other settings are MaAsLin2 defaults (Mallick et al. 2021).
# Defaults worth knowing when reading the coefficients:
#   * transform = "LOG": log2, with zeros replaced by half the smallest non-zero value
#   * standardize = TRUE: continuous fixed effects (Age) are z-scored, so the
#     coefficient is per 1 SD of the variable, not per unit
#   * min_prevalence = 0.1: taxa present in < 10% of the analysed samples are not tested
#   * correction = "BH": q-values are Benjamini-Hochberg adjusted
#
# Each analysis writes to its own folder, results/maaslin2/<name>/.
#
# Returns a list:
#   results    MaAsLin2 results with Genus (+ Species) added, sorted by q-value
#   abundance  TSS-normalised abundances used by MaAsLin2 (samples x taxa, 0-1)
#   meta       sample_data rows matching `abundance`
#   ps         the phyloseq that was analysed (for taxon names)
run_maaslin_analysis <- function(ps_obj, fixed_effect, name, reference = NULL,
                                 random_effects = RANDOM_EFFECTS,
                                 plots = FALSE) {
  if (!requireNamespace("Maaslin2", quietly = TRUE)) stop("Package 'Maaslin2' is required.")
  check_sample_data(ps_obj, c(fixed_effect, random_effects))

  meta <- data.frame(sample_data(ps_obj), check.names = FALSE)
  meta <- meta[!is.na(meta[[fixed_effect]]), , drop = FALSE]  # complete cases for the fixed effect
  otu  <- otu_samples_by_row(ps_obj)[rownames(meta), , drop = FALSE]

  out_dir <- file.path(MAASLIN_DIR, name)
  fit <- Maaslin2::Maaslin2(
    input_data      = otu,
    input_metadata  = meta,
    output          = out_dir,
    fixed_effects   = fixed_effect,
    random_effects  = random_effects,
    reference       = reference,  # e.g. "Pregnant,N": positive coefficient = higher when pregnant
    normalization   = "TSS",
    transform       = "LOG",
    analysis_method = "LM",       # becomes a linear mixed model because random effects are given
    standardize     = TRUE,       # MaAsLin2 default, stated explicitly
    plot_heatmap    = plots,      # MaAsLin2's own diagnostic plots (not used in the thesis);
    plot_scatter    = plots       #   switching them off does not change the results
  )

  # MaAsLin2 passes feature names through make.names() (e.g. numeric taxon IDs gain
  # an "X" prefix); map them back to the original taxon IDs.
  ids <- taxa_names(ps_obj)
  restore_ids <- function(x) {
    i <- match(x, ids)
    i[is.na(i)] <- match(x[is.na(i)], make.names(ids))
    if (anyNA(i)) stop("Could not match MaAsLin2 feature names to taxon IDs.")
    ids[i]
  }

  res <- fit$results
  res <- res[!is.na(res$qval), ]
  res$feature <- restore_ids(res$feature)
  tax <- as.data.frame(tax_table(ps_obj))
  res$Genus <- tax[res$feature, "Genus"]
  if (taxa_level(ps_obj) == "species") res$Species <- tax[res$feature, "Species"]
  res <- res[order(res$qval), ]

  abund <- read.delim(file.path(out_dir, "features", "filtered_data_norm.tsv"),
                      row.names = 1, check.names = FALSE)
  colnames(abund) <- restore_ids(colnames(abund))
  stopifnot("MaAsLin2 sample IDs not found in metadata" = all(rownames(abund) %in% rownames(meta)))

  list(results = res, abundance = abund, meta = meta[rownames(abund), , drop = FALSE], ps = ps_obj)
}

# Coefficient and q-value for selected taxa (the tables beneath Figs. 10 and 11a).
maaslin_stats <- function(fit, taxa) {
  out <- fit$results[match(taxa, fit$results$feature), ]
  if (anyNA(out$feature)) {
    stop("Taxon not in MaAsLin2 results (possibly removed by min_prevalence): ",
         paste(taxa[is.na(out$feature)], collapse = ", "))
  }
  data.frame(taxon = vapply(taxa, function(t) taxon_name(fit$ps, t), ""),
             feature = out$feature, coefficient = out$coef, q_value = out$qval,
             row.names = NULL)
}

# ---- Generalised additive models (mgcv) ----------------------------------------------
# response ~ s(smooth_var) + s(BioProject, bs = "re") + s(SequencerBin, bs = "re") + s(Geography, bs = "re")
# fitted by REML (Wood 2011, 2017). The random-effect smooths are equivalent to
# random intercepts. Rows with a missing smooth_var are dropped.
# A random effect with only one level in `data` cannot be estimated and is left out
# with a message (this does not occur in the thesis data).
fit_gam <- function(data, response, smooth_var = "Age", random_effects = RANDOM_EFFECTS) {
  data <- data[!is.na(data[[smooth_var]]), , drop = FALSE]
  for (v in random_effects) if (!is.factor(data[[v]])) data[[v]] <- factor(data[[v]])  # bs = "re" needs factors
  single <- random_effects[vapply(random_effects, function(v) length(unique(data[[v]])) < 2, logical(1))]
  if (length(single) > 0) {
    message("fit_gam(): ", paste(single, collapse = ", "), " has one level here; term omitted")
    random_effects <- setdiff(random_effects, single)
  }
  terms <- c(sprintf("s(%s)", smooth_var), sprintf('s(%s, bs = "re")', random_effects))
  mgcv::gam(reformulate(terms, response = response), data = data, method = "REML")
}

# edf and p-value for each smooth term, as shown in the tables under Figs. 9, 11, 12.
gam_smooth_table <- function(model, label = NULL) {
  s <- summary(model)$s.table
  data.frame(model = if (is.null(label)) NA_character_ else label,
             term = rownames(s), edf = s[, "edf"], p_value = s[, "p-value"],
             n = nobs(model), row.names = NULL)
}

# ---- Plots ----------------------------------------------------------------------------

# Shared by the two taxon plots: one taxon's MaAsLin2 abundances + its statistics.
.maaslin_taxon <- function(fit, taxon) {
  stats <- maaslin_stats(fit, taxon)
  message(stats$taxon, " | coefficient = ", signif(stats$coefficient, 3),
          " | corrected p = ", signif(stats$q_value, 3))
  d <- fit$meta
  d$Abundance <- fit$abundance[[taxon]]
  d$CST <- factor(d$CST, levels = cst_levels)
  list(data = d, title = stats$taxon)
}

# Box + jitter plot of one taxon by a categorical variable, points coloured by CST.
# x-axis labels include group sizes, e.g. "N (n=818)". (Fig. 10)
# geom_jitter() also jitters vertically by default; with clip_y = TRUE, points
# jittered below 0% are dropped from the plot (ggplot2 reports "Removed rows").
plot_taxon_by_group <- function(fit, taxon, group = "Pregnant", xlab = "Pregnancy Status",
                                clip_y = FALSE) {
  tx <- .maaslin_taxon(fit, taxon)
  d  <- tx$data
  n  <- table(d[[group]])
  d$x_label <- factor(paste0(d[[group]], " (n=", n[as.character(d[[group]])], ")"))

  p <- ggplot(d, aes(x = x_label, y = 100 * Abundance)) +
    geom_boxplot(fill = "lightgray", outlier.alpha = 0, na.rm = TRUE, alpha = 0.5,
                 show.legend = FALSE) +
    geom_jitter(aes(color = CST, fill = CST), alpha = 0.75, size = 3, shape = 21,
                stroke = 0.15, width = 0.2) +
    labs(title = tx$title, x = xlab, y = "Relative Abundance (%)") +
    common_theme("bottom") +
    scale_color_manual(values = cst_palette) +
    scale_fill_manual(values = cst_palette)
  if (clip_y) p <- p + ylim(c(0, 100))
  p
}

# Scatter of one taxon against age, points coloured by CST, with ggplot2's default
# smoother (display only: the reported statistics come from fit_gam() / MaAsLin2).
# (Figs. 11a-b, 12b-c, Appendix Fig. 1)
plot_taxon_by_age <- function(fit, taxon) {
  tx <- .maaslin_taxon(fit, taxon)
  ggplot(tx$data, aes(x = Age, y = 100 * Abundance)) +
    geom_point(alpha = 0.7, size = 3, aes(color = CST)) +
    geom_smooth(color = "black") +
    labs(title = tx$title, x = "Age", y = "Relative Abundance (%)") +
    common_theme("right") +
    scale_color_manual(values = cst_palette)
}

# ---- Output -----------------------------------------------------------------------------

save_plot <- function(plot, name, width = 16, height = 10) {
  path <- file.path(FIG_DIR, paste0(name, ".pdf"))
  ggsave(path, plot, width = width, height = height, limitsize = FALSE)
  message("Saved ", path)
  invisible(path)
}

save_table <- function(df, name) {
  path <- file.path(TABLE_DIR, paste0(name, ".csv"))
  write.csv(df, path, row.names = FALSE)
  message("Saved ", path)
  invisible(path)
}
