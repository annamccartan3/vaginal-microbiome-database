# =============================================================================
# run_all.R
# Build the database and reproduce all thesis figures and tables.
# Run from the repository root:
#   Rscript run_all.R
#
# Community state types (CSTs) are read from the metadata (CST column of
# samples.tsv); VALENCIA is not run here. See README.md, "Community state types".
#
# Step 01 converts each BioProject's Bracken reports (work/<BioProject>/kraken/
# bracken/) into a phyloseq object, skipping projects whose reports have not
# changed, then merges and filters them. Figures go to results/figures/, tables
# to results/tables/.
# =============================================================================
source("R/00_setup.R")

run_script <- function(s) {
  message("\n===== ", s, " =====")
  source(s, local = new.env())
}

for (s in c(
  "R/01_build_phyloseq.R",     # Bracken reports -> phyloseq; ps_merged(.filtered).rds
  "R/02_cst_summary.R",        # Table 4, Fig. 6
  "R/03_database_summary.R",   # Figs. 4, 5; taxonomic summary
  "R/04_alpha_diversity.R",    # Figs. 7, 8, 9
  "R/05_taxa_pregnancy.R",     # Fig. 10
  "R/06_taxa_age.R"            # Figs. 11, 12; Appendix Fig. 1
)) run_script(s)

writeLines(capture.output(sessionInfo()), file.path(RESULT_DIR, "sessionInfo.txt"))
