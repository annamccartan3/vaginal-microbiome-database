# =============================================================================
# 01_build_phyloseq.R
# Convert each project's Bracken reports into a phyloseq object, merge them into
# one database, attach sample metadata (including the pre-assigned community
# state types), remove host/contaminant taxa and male samples, then filter rare
# taxa.
#
# Thesis: Methods, "Data Merging" and "Abundance and Prevalence Filtering"
#   ps_merged.rds            2,125 classified samples, 12,396 taxa
#   ps_merged_filtered.rds   2,122 samples, 244 taxa
#
# Input   work/<BioProject>/kraken/bracken/*_bracken.kreport
#                                        Bracken reports from preprocessing/06_classify.sh
#                                        (BRACKEN_REPORT_DIR, 00_setup.R)
#         samples.tsv                    one row per run accession (METADATA_PATH;
#                                        columns listed in METADATA_COLUMNS, 00_setup.R)
# Output  data/bracken_phyloseqs/<BioProject>.rds   one phyloseq per project; rebuilt
#                                        only when its reports change. Any other .rds
#                                        file placed here is merged too.
#         ps_merged.rds, ps_merged_filtered.rds
#
# CSTs are not computed here: they are read from the CST column of the metadata.
# They were assigned with VALENCIA (France et al. 2020) on the filtered table; see
# README.md, "Community state types", to assign them for new data.
# =============================================================================
source("R/00_setup.R")

# ---- Bracken reports -> one phyloseq per project -------------------------------------
# kraken-biom + phyloseq::import_biom(); see bracken_to_phyloseq() in functions.R.
import_bracken_projects()

# ---- Merge per-project phyloseqs ---------------------------------------------------
ps_files <- sort(list.files(BRACKEN_PS_DIR, pattern = "\\.rds$", full.names = TRUE))
if (length(ps_files) == 0) stop("No .rds files found in ", BRACKEN_PS_DIR)
message("Merging: ", paste(basename(ps_files), collapse = ", "))
ps <- do.call(merge_phyloseq, lapply(ps_files, readRDS))
sample_names(ps) <- gsub(SAMPLE_NAME_SUFFIX, "", sample_names(ps), fixed = TRUE)

# ---- Sample metadata ------------------------------------------------------------------
sample_metadata <- read_sample_metadata(METADATA_PATH)
sample_metadata$BioProject   <- as.factor(sample_metadata$BioProject)
sample_metadata$AgeBin       <- bin_age(sample_metadata$Age)
sample_metadata$BMIBin       <- bin_bmi(sample_metadata$BMI)
sample_metadata$SequencerBin <- bin_sequencer(sample_metadata$SequencingInstrument)
sample_metadata$CST          <- pool_cst(sample_metadata$CST)  # IV-A/IV-B/IV-C -> IV

# Attaching sample_data keeps only samples present in both the counts and the metadata.
sample_data(ps) <- sample_data(sample_metadata)
check_sample_data(ps)

# ---- Remove contaminant taxa and male samples ----------------------------------------------
ps <- prune_taxa(setdiff(taxa_names(ps), CONTAMINANT_TAXA), ps)    # human and SARS-CoV-2 entries
ps <- prune_samples(sample_names(ps)[sample_data(ps)$Sex == "F"], ps)  # drops male penile-urethral samples

dropped <- setdiff(sample_metadata$Accession, sample_names(ps))
message(length(dropped), " metadata accessions are not in ps_merged ",
        "(QC failures, unclassified samples and male samples)")
message("ps_merged: ", nsamples(ps), " samples, ", ntaxa(ps), " taxa")
saveRDS(ps, PS_ALL_PATH)

# ---- Abundance and prevalence filtering ---------------------------------------------------
# 1. Abundance: keep taxa whose total count is > FILTER_ABUNDANCE (0.01%) of all
#    reads in the table.
# 2. Prevalence: of those, keep taxa with a count > 1 (i.e. >= 2 reads) in more than
#    FILTER_PREVALENCE (5%) of samples.
# 3. Drop samples left with no reads.
total_reads <- sum(taxa_sums(ps))
ps_filtered <- filter_taxa(ps, function(x) sum(x) > FILTER_ABUNDANCE * total_reads, prune = TRUE)
message("Abundance filter removed ", ntaxa(ps) - ntaxa(ps_filtered), " taxa")
n_before <- ntaxa(ps_filtered)
ps_filtered <- filter_taxa(ps_filtered, function(x) sum(x > 1) > FILTER_PREVALENCE * length(x), prune = TRUE)
message("Prevalence filter removed a further ", n_before - ntaxa(ps_filtered), " taxa")

empty <- sample_names(ps_filtered)[sample_sums(ps_filtered) == 0]
if (length(empty) > 0) message("Removing ", length(empty), " sample(s) with no reads after filtering: ",
                               paste(empty, collapse = ", "))
ps_filtered <- prune_samples(sample_sums(ps_filtered) > 0, ps_filtered)

message("ps_merged_filtered: ", nsamples(ps_filtered), " samples, ", ntaxa(ps_filtered), " taxa")
saveRDS(ps_filtered, PS_FILTERED_PATH)

# ---- Check CSTs -------------------------------------------------------------------------
# Every sample in the filtered database needs a CST for 02, 05 and 06 (Table 4,
# Fig. 6, and the CST colouring in Figs. 10-12); samples outside it may be NA.
# Missing CSTs are only a warning here, so that the filtered table can still be
# used to assign them (README.md, "Community state types").
no_cst <- sample_names(ps_filtered)[is.na(sample_data(ps_filtered)$CST)]
if (length(no_cst) > 0) {
  warning(length(no_cst), " of ", nsamples(ps_filtered), " samples in the filtered database ",
          "have no CST in ", METADATA_PATH, ". Scripts 02, 05 and 06 need them; ",
          "see README.md, 'Community state types'.", call. = FALSE)
}
