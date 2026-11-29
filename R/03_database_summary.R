# =============================================================================
# 03_database_summary.R
# Describe the merged database: samples and read depth per project, beta
# diversity by project, metadata coverage, and the taxonomic summary in the text.
#
# Thesis outputs
#   Figure 4a  sample count and mean read depth per BioProject
#   Figure 4b  PCA of CLR-transformed abundances, coloured by BioProject;
#              PERMANOVA (grouping) and betadisper (dispersion) p-values
#   Figure 5   samples per geographic region, sequencer, age group and BMI category
#   Results text, "Taxonomic distribution of bacterial species"
#
# Input   ps_merged.rds (all 2,125 classified samples), ps_merged_filtered.rds
# =============================================================================
source("R/00_setup.R")
suppressPackageStartupMessages({
  library(zCompositions)  # cmultRepl(): zero replacement
  library(CoDaSeq)        # codaSeq.clr(): centred log-ratio transform
  library(FactoMineR)     # PCA()
  library(vegan)          # adonis2(), betadisper()
})

ps          <- readRDS(PS_ALL_PATH)       # unfiltered: all classified samples, raw counts
ps_filtered <- readRDS(PS_FILTERED_PATH)  # prevalence/abundance filtered
check_sample_data(ps)

meta      <- data.frame(sample_data(ps), check.names = FALSE)
meta_filt <- data.frame(sample_data(ps_filtered), check.names = FALSE)
project_palette <- make_project_palette(meta$BioProject)

# ---- Figure 4a: samples and read depth per project ----------------------------------------
# Read depth = number of Bracken-classified reads per sample (sample_sums of the
# unfiltered phyloseq), averaged per BioProject.
read_depth      <- data.frame(meta, TotalReads = sample_sums(ps)[rownames(meta)])
mean_read_depth <- aggregate(TotalReads ~ BioProject, data = read_depth, FUN = mean)
save_table(mean_read_depth, "fig4a_mean_read_depth")

samps_per_proj <- ggplot(meta, aes(x = BioProject)) +
  geom_bar(fill = okabe_ito[1], color = okabe_ito[1]) +
  labs(x = NULL, y = "Sample Count") +
  common_theme() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
mean_depth <- ggplot(mean_read_depth, aes(x = BioProject, y = TotalReads)) +
  geom_col(fill = okabe_ito[3], color = okabe_ito[3]) +
  labs(x = "BioProject", y = "Mean Read Depth") +
  common_theme()
fig4a <- samps_per_proj / mean_depth
save_plot(fig4a, "fig4a_samples_read_depth", width = 14, height = 14)

# ---- Figure 4b: beta diversity ----------------------------------------------------------
# 1. Replace zeros in the filtered count table (count zero multiplicative, CZM).
# 2. CLR-transform; Euclidean distance on CLR values is the Aitchison distance.
# 3. PCA on the CLR values (unscaled).
# 4. Grouping: PERMANOVA (adonis2, 999 permutations) of CLR values ~ BioProject.
#    Dispersion: betadisper on Euclidean distances between samples in the space
#    of the first three principal components, tested with anova().
otu_filt   <- otu_samples_by_row(ps_filtered)
otu_impute <- cmultRepl(X = otu_filt, method = "CZM", output = "p-counts", z.warning = 1.0)
otu_clr    <- codaSeq.clr(x = otu_impute, samples.by.row = TRUE)

pca      <- PCA(X = otu_clr, scale.unit = FALSE, ncp = 10, graph = FALSE)
pca_meta <- cbind(meta_filt[rownames(otu_clr), ], as.data.frame(pca$ind$coord)[rownames(otu_clr), 1:3])
var_expl <- round(pca$eig[1:2, "percentage of variance"], 1)

fig4b <- ggplot(pca_meta, aes(x = Dim.1, y = Dim.2, color = BioProject, fill = BioProject)) +
  geom_point(size = 2) +
  stat_ellipse(alpha = 0.1, linewidth = 1, geom = "polygon") +
  labs(x = paste0("PC1 (", var_expl[1], "%)"), y = paste0("PC2 (", var_expl[2], "%)")) +
  common_theme() +
  scale_fill_manual(values = project_palette) +
  scale_color_manual(values = project_palette)
save_plot(fig4b, "fig4b_pca_bioproject", width = 14, height = 10)

set.seed(SEED)  # permutation p-values; 0.001 is the smallest attainable with 999 permutations
permanova <- adonis2(otu_clr ~ BioProject, data = pca_meta, method = "euclidean")
print(permanova)

pca_dist   <- vegdist(pca_meta[, c("Dim.1", "Dim.2", "Dim.3")], method = "euclidean")
dispersion <- anova(betadisper(pca_dist, pca_meta$BioProject))
print(dispersion)

save_table(data.frame(test = c("PERMANOVA (grouping)", "betadisper (dispersion)"),
                      statistic = c(permanova$F[1], dispersion$`F value`[1]),
                      p_value = c(permanova$`Pr(>F)`[1], dispersion$`Pr(>F)`[1])),
           "fig4b_beta_diversity_tests")

# ---- Figure 5: metadata coverage --------------------------------------------------------
stacked_by_project <- function(data, var, xlab) {
  ggplot(data, aes(x = .data[[var]], fill = BioProject)) +
    geom_bar() +
    labs(x = xlab, y = "Number of Samples") +
    common_theme() +
    scale_fill_manual(values = project_palette)
}

fig5 <- (stacked_by_project(meta, "Geography",    "Geographic Region") +
         stacked_by_project(meta, "SequencerBin", "Sequencing Instrument")) /
        (stacked_by_project(meta, "AgeBin",       "Age Group") +
         stacked_by_project(meta, "BMIBin",       "BMI Category")) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_plot(fig5, "fig5_metadata_coverage", width = 20, height = 18)

# ---- Taxonomic summary (Results text) -------------------------------------------------------
# Computed on the filtered table:
#   * number of distinct phyla ... genera
#   * share of taxa (rows of the taxonomy table) in each phylum and genus
#   * prevalence = % of samples in which a taxon has a non-zero count
tax   <- as.data.frame(tax_table(ps_filtered))
ranks <- intersect(c("Phylum", "Class", "Order", "Family", "Genus"), colnames(tax))
print(sapply(ranks, function(r) length(unique(na.omit(tax[[r]])))))

share_of_taxa <- function(rank) {
  out <- as.data.frame(sort(100 * prop.table(table(tax[[rank]])), decreasing = TRUE),
                       responseName = "percent_of_taxa")
  names(out)[1] <- rank
  out
}
save_table(share_of_taxa("Phylum"), "taxonomy_phylum_share")
save_table(share_of_taxa("Genus"),  "taxonomy_genus_share")

prevalence <- data.frame(taxon = paste(tax$Genus, tax$Species),
                         prevalence_percent = 100 * colMeans(otu_filt[, rownames(tax)] > 0))
prevalence <- prevalence[order(-prevalence$prevalence_percent), ]
save_table(prevalence, "taxonomy_species_prevalence")
