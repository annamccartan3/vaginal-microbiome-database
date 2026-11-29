# =============================================================================
# 02_cst_summary.R
# Summarise the community state types (CSTs) and plot taxonomic composition by CST.
#
# CSTs were assigned beforehand with VALENCIA (France et al. 2020) and are read
# from the CST column of the metadata in 01_build_phyloseq.R (sub-types IV-A,
# IV-B and IV-C pooled as CST IV). See README.md, "Community state types".
#
# Thesis outputs
#   Table 4   number and percentage of samples per CST
#   Figure 6  composition of each CST (top) and of each sample, grouped by CST (bottom)
#
# Input   ps_merged_filtered.rds
# Output  results/tables/table4_cst_counts.csv, results/figures/fig6_cst_composition.pdf
# =============================================================================
source("R/00_setup.R")

N_TOP_TAXA <- 10  # taxa shown individually in Fig. 6; all others are pooled as "Other"

ps <- readRDS(PS_FILTERED_PATH)
check_sample_data(ps)
check_cst(ps)
meta <- data.frame(sample_data(ps), check.names = FALSE)

# ---- Table 4: CST counts ---------------------------------------------------------------
table4 <- as.data.frame(table(CST = factor(meta$CST, levels = cst_levels)), responseName = "n_samples")
table4$percent <- round(100 * table4$n_samples / sum(table4$n_samples), 2)
print(table4)
save_table(table4, "table4_cst_counts")

# ---- Figure 6: composition ---------------------------------------------------------------
# Top taxa = highest summed relative abundance across samples.
ps_rel     <- transform_sample_counts(ps, function(x) x / sum(x))
top_taxa   <- names(sort(taxa_sums(ps_rel), decreasing = TRUE))[seq_len(N_TOP_TAXA)]
other_taxa <- setdiff(taxa_names(ps), top_taxa)

# Pool all non-top taxa into one "Other" taxon and convert to a long data frame.
melt_top_taxa <- function(ps_relative) {
  df <- psmelt(merge_taxa(ps_relative, other_taxa, archetype = 1))
  df$Classification <- ifelse(df$OTU %in% top_taxa, paste(df$Genus, df$Species), "Other")
  df
}

per_sample <- melt_top_taxa(ps_rel)

# Legend order: "Other" first, then top taxa in order of appearance (psmelt sorts
# by abundance). Colours: Okabe-Ito first, then Polychrome-generated colours; the
# 8th colour (grey) is dropped because grey is reserved for "Other".
# NOTE: createPalette() is random; the seed makes it reproducible, but the
# generated (non-Okabe-Ito) colours may differ from those in the thesis figure.
taxa_order     <- setdiff(unique(per_sample$Classification), "Other")
classification_levels <- c("Other", taxa_order)
set.seed(SEED)
taxa_colours   <- createPalette(16, seedcolors = okabe_ito, range = c(20, 80))[-8]
taxa_palette   <- c(Other = "#D3D3D3", setNames(unname(taxa_colours[seq_along(taxa_order)]), taxa_order))
per_sample$Classification <- factor(per_sample$Classification, levels = classification_levels)

# Samples ordered within each CST by the summed abundance of the top taxa.
sample_order <- per_sample %>%
  filter(Classification != "Other") %>%
  group_by(CST, Sample) %>%
  summarise(TopTaxaAbundance = sum(Abundance), .groups = "drop") %>%
  arrange(CST, desc(TopTaxaAbundance))
per_sample$Sample <- factor(per_sample$Sample, levels = sample_order$Sample)

# Fig. 6 (bottom): one bar per sample, one panel per CST (panel width ~ number of samples).
fig6_samples <- ggplot(per_sample, aes(x = Sample, y = 100 * Abundance, fill = Classification)) +
  geom_bar(stat = "identity") +
  facet_grid(cols = vars(CST), scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Relative Abundance (%)") +
  common_theme("bottom") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  scale_fill_manual(values = taxa_palette)

# Fig. 6 (top): pooled composition of each CST. Counts are summed within a CST and
# then converted to relative abundance.
# (merge_samples() also averages the text columns of sample_data, which only
#  produces harmless "NAs introduced by coercion" warnings, so they are suppressed.)
ps_by_cst   <- transform_sample_counts(suppressWarnings(merge_samples(ps, "CST")),
                                       function(x) x / sum(x))
per_cst     <- melt_top_taxa(ps_by_cst)
per_cst$Classification <- factor(per_cst$Classification, levels = classification_levels)
per_cst$Sample <- factor(per_cst$Sample, levels = cst_levels)

fig6_cst <- ggplot(per_cst, aes(x = Sample, y = 100 * Abundance, fill = Classification)) +
  geom_bar(stat = "identity") +
  labs(x = "Community State Type (CST)", y = "Relative Abundance (%)") +
  common_theme("bottom") +
  scale_fill_manual(values = taxa_palette)

fig6 <- fig6_cst / fig6_samples + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_plot(fig6, "fig6_cst_composition", width = 20, height = 18)
