# =============================================================================
# 05_taxa_pregnancy.R
# Differential abundance by pregnancy status with MaAsLin2, at genus and species level.
#
# Thesis outputs
#   Figure 10a  taxa increased in pregnancy: Lactobacillus (genus), L. jensenii,
#               Limosilactobacillus vaginalis
#   Figure 10b  taxa decreased in pregnancy: Streptococcus, Sneathia (genera),
#               Prevotella amnii, Bifidobacterium sp947292085
#   Tables beneath Fig. 10 (coefficient, corrected p-value)
#
# Model: see run_maaslin_analysis(). Pregnant is the fixed effect with "N" as the
# reference level, so a positive coefficient means higher abundance in pregnancy.
#
# Input   ps_merged_filtered.rds
# Output  full MaAsLin2 result tables + Fig. 10 panels and statistics
# =============================================================================
source("R/00_setup.R")

ps_species <- check_cst(readRDS(PS_FILTERED_PATH))  # CSTs colour the points in Fig. 10
ps_genus   <- tax_glom(ps_species, "Genus")  # sums species counts per genus (taxa with no genus are dropped)

fit_genus   <- run_maaslin_analysis(ps_genus,   "Pregnant", "pregnancy_genus",   reference = "Pregnant,N")
fit_species <- run_maaslin_analysis(ps_species, "Pregnant", "pregnancy_species", reference = "Pregnant,N")

save_table(fit_genus$results,   "maaslin2_pregnancy_genus")
save_table(fit_species$results, "maaslin2_pregnancy_species")

# ---- Taxa shown in Figure 10 ---------------------------------------------------------
# Each entry: which fit to use, and the genus (+ species epithet) to look up.
fig10_taxa <- list(
  a = list(
    list(fit = fit_genus,   genus = "Lactobacillus"),
    list(fit = fit_species, genus = "Lactobacillus",       species = "jensenii"),
    list(fit = fit_species, genus = "Limosilactobacillus", species = "vaginalis")
  ),
  b = list(
    list(fit = fit_genus,   genus = "Streptococcus"),
    list(fit = fit_genus,   genus = "Sneathia"),
    list(fit = fit_species, genus = "Prevotella",      species = "amnii"),
    list(fit = fit_species, genus = "Bifidobacterium", species = "sp947292085")
  )
)

for (panel in names(fig10_taxa)) {
  entries <- fig10_taxa[[panel]]
  plots <- lapply(entries, function(e) {
    taxon <- find_taxa(e$fit$ps, e$genus, e$species)[1]
    plot_taxon_by_group(e$fit, taxon, clip_y = !is.null(e$species))  # species panels: y fixed to 0-100%
  })
  stats <- do.call(rbind, lapply(entries, function(e) {
    maaslin_stats(e$fit, find_taxa(e$fit$ps, e$genus, e$species)[1])
  }))
  print(stats)
  save_table(stats, paste0("fig10", panel, "_pregnancy_stats"))

  fig <- wrap_plots(plots, ncol = 2) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  save_plot(fig, paste0("fig10", panel, "_taxa_pregnancy"), width = 18, height = 16)
}
