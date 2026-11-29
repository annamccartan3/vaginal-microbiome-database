# =============================================================================
# 06_taxa_age.R
# Taxon abundance against age, overall and stratified by pregnancy status.
#
# Thesis outputs
#   Figure 11a       Lactobacillus (genus), L. crispatus, L. iners vs age
#   Figure 11b       Bifidobacterium (genus), B. leopoldii, B. swidsinskii, B. vaginale vs age
#   Figure 11c       Lactobacillus and Bifidobacterium (genus) vs age, side by side
#   Figure 12a       age group by pregnancy status
#   Figure 12b-c     Lactobacillus and L. crispatus vs age, split by pregnancy status
#   Appendix Fig. 1  Lactobacillus vs age, split by BioProject and by sequencer
#   Tables beneath Figs. 11 and 12
#
# Two models are used, as in the thesis:
#   * MaAsLin2 (Age as a linear fixed effect) gives the coefficient and corrected
#     p-value reported for L. iners (Fig. 11a), and the normalised abundances that
#     are plotted (coloured by CST) in Figs. 11a-b, 12b-c and Appendix Fig. 1.
#   * GAMs (fit_gam(): % relative abundance ~ s(Age) + random-effect smooths) give
#     the edf / p-value tables for the non-linear age trends. In Fig. 12 the GAM is
#     fitted separately within pregnant and non-pregnant samples.
# The curves drawn in the plots are ggplot2's default smoother (display only).
#
# Only samples with a reported age are used.
#
# Input   ps_merged_filtered.rds
# =============================================================================
source("R/00_setup.R")
suppressPackageStartupMessages(library(mgcv))

ps_species <- check_cst(readRDS(PS_FILTERED_PATH))  # CSTs colour the points in Figs. 11-12
ps_genus   <- tax_glom(ps_species, "Genus")

fit_genus   <- run_maaslin_analysis(ps_genus,   "Age", "age_genus")
fit_species <- run_maaslin_analysis(ps_species, "Age", "age_species")
save_table(fit_genus$results,   "maaslin2_age_genus")
save_table(fit_species$results, "maaslin2_age_species")

# Taxon IDs used below
lacto     <- find_taxa(ps_genus,   "Lactobacillus")[1]
bifido    <- find_taxa(ps_genus,   "Bifidobacterium")[1]
crispatus <- find_taxa(ps_species, "Lactobacillus", "crispatus")[1]
iners     <- find_taxa(ps_species, "Lactobacillus", "iners")[1]
bifido_species <- sapply(c("leopoldii", "swidsinskii", "vaginale"),
                         function(s) find_taxa(ps_species, "Bifidobacterium", s)[1])

# GAM of one taxon's % relative abundance against age, optionally within a subset
# of samples (e.g. Pregnant == "Y"). Returns the summary table.
taxon_age_gam <- function(ps, taxon, subset = NULL) {
  d <- taxon_data(ps, taxon)
  d <- d[!is.na(d$Age), ]
  label <- taxon_name(ps, taxon)
  if (!is.null(subset)) {
    d <- d[d[[subset[1]]] == subset[2], ]
    label <- paste0(label, " [", subset[1], " = ", subset[2], "]")
  }
  gam_smooth_table(fit_gam(d, response = "Abundance", smooth_var = "Age"), label)
}

# ---- Figure 11a: Lactobacillus ---------------------------------------------------------
fig11a <- plot_taxon_by_age(fit_genus, lacto) +
  plot_taxon_by_age(fit_species, crispatus) +
  plot_taxon_by_age(fit_species, iners) +
  plot_layout(ncol = 2, guides = "collect")
save_plot(fig11a, "fig11a_lactobacillus_age", width = 18, height = 16)

save_table(rbind(taxon_age_gam(ps_genus, lacto), taxon_age_gam(ps_species, crispatus)),
           "fig11a_age_gam")
save_table(maaslin_stats(fit_species, iners), "fig11a_iners_maaslin2")  # linear trend

# ---- Figure 11b: Bifidobacterium ------------------------------------------------------
fig11b <- wrap_plots(c(list(plot_taxon_by_age(fit_genus, bifido)),
                       lapply(bifido_species, function(t) plot_taxon_by_age(fit_species, t))),
                     ncol = 1) +
  plot_layout(guides = "collect")
save_plot(fig11b, "fig11b_bifidobacterium_age", width = 12, height = 28)

save_table(rbind(taxon_age_gam(ps_genus, bifido),
                 do.call(rbind, lapply(bifido_species, function(t) taxon_age_gam(ps_species, t)))),
           "fig11b_age_gam")

# ---- Figure 11c: Lactobacillus vs Bifidobacterium ---------------------------------------
# % relative abundance (as used in the GAMs), black points, orange smoother.
genus_vs_age <- function(taxon) {
  d <- taxon_data(ps_genus, taxon)
  ggplot(d[!is.na(d$Age), ], aes(x = Age, y = Abundance)) +
    geom_point(size = 2) +
    geom_smooth(color = smooth_colour) +
    labs(title = taxon_name(ps_genus, taxon), x = "Age", y = "Relative Abundance (%)") +
    common_theme()
}
fig11c <- genus_vs_age(lacto) + genus_vs_age(bifido)
save_plot(fig11c, "fig11c_lacto_vs_bifido_age", width = 16, height = 10)

# ---- Figure 12a: age group by pregnancy status --------------------------------------------
meta <- data.frame(sample_data(ps_species), check.names = FALSE)
fig12a <- ggplot(meta[!is.na(meta$AgeBin), ], aes(x = AgeBin, fill = Pregnant)) +
  geom_bar() +
  labs(x = "Age Group", y = "Number of Samples") +
  common_theme() +
  scale_fill_manual(values = preg_palette)
save_plot(fig12a, "fig12a_agegroup_pregnancy", width = 12, height = 10)

# ---- Figure 12b-c: age x pregnancy ---------------------------------------------------------
fig12b <- plot_taxon_by_age(fit_genus, lacto) +
  facet_wrap(~ Pregnant, scales = "free_y")
fig12c <- plot_taxon_by_age(fit_species, crispatus) +
  facet_wrap(~ Pregnant, scales = "free_y")
save_plot(fig12b, "fig12b_lactobacillus_age_by_pregnancy", width = 18, height = 10)
save_plot(fig12c, "fig12c_crispatus_age_by_pregnancy",     width = 18, height = 10)

fig12_gam <- do.call(rbind, lapply(c("N", "Y"), function(status) rbind(
  taxon_age_gam(ps_genus,   lacto,     subset = c("Pregnant", status)),
  taxon_age_gam(ps_species, crispatus, subset = c("Pregnant", status))
)))
save_table(fig12_gam, "fig12bc_age_gam_by_pregnancy")

# ---- Appendix Figure 1: Lactobacillus by project and sequencer -------------------------
appendix1_project   <- plot_taxon_by_age(fit_genus, lacto) + facet_wrap(~ BioProject,   scales = "free_y")
appendix1_sequencer <- plot_taxon_by_age(fit_genus, lacto) + facet_wrap(~ SequencerBin, scales = "free_y")
save_plot(appendix1_project / appendix1_sequencer + plot_layout(guides = "collect"),
          "appendix_fig1_lactobacillus_age_facets", width = 18, height = 24)
