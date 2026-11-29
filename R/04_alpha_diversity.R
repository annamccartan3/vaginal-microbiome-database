# =============================================================================
# 04_alpha_diversity.R
# Alpha diversity (simple taxa richness and Shannon) against pregnancy status,
# BMI and age.
#
# Thesis outputs
#   Figure 7  richness and Shannon by pregnancy status; Wilcoxon rank-sum test
#   Figure 8  richness and Shannon vs BMI; Spearman correlation, linear trend line
#   Figure 9  richness and Shannon vs age; GAM summary tables (edf, p-value)
#
# Alpha diversity is computed on the UNFILTERED phyloseq (before prevalence and
# abundance filtering) so that rare taxa are counted.
#
# Input   ps_merged.rds
# =============================================================================
source("R/00_setup.R")
suppressPackageStartupMessages(library(mgcv))

ps <- readRDS(PS_ALL_PATH)
check_sample_data(ps)
meta <- data.frame(sample_data(ps), check.names = FALSE)

# "Observed" = number of taxa with a non-zero count (simple taxa richness).
alphas <- estimate_richness(ps, measures = c("Shannon", "Observed"))
rownames(alphas) <- sample_names(ps)  # estimate_richness() can alter names via make.names()
alphas <- cbind(alphas, meta[rownames(alphas), ])

alpha_labels <- c(Observed = "Simple Taxa Richness", Shannon = "Shannon")

# ---- Figure 7: pregnancy status ------------------------------------------------------------
# Two-sided Wilcoxon rank-sum test with continuity correction (R defaults).
alpha_by_pregnancy <- function(measure) {
  test  <- wilcox.test(reformulate("Pregnant", measure), data = alphas)
  stats <- alphas %>%
    group_by(Pregnant) %>%
    summarise(n = n(), mean = mean(.data[[measure]]), sd = sd(.data[[measure]]),
              median = median(.data[[measure]]), .groups = "drop") %>%
    mutate(measure = measure, wilcoxon_W = unname(test$statistic), p_value = test$p.value)

  plot <- ggplot(alphas, aes(x = Pregnant, y = .data[[measure]], fill = Pregnant, color = Pregnant)) +
    geom_boxplot(outlier.alpha = 0, na.rm = TRUE, alpha = 0.5, show.legend = FALSE) +
    geom_point(alpha = 0.75, size = 2, shape = 21, position = position_jitterdodge()) +
    labs(x = "Pregnancy Status", y = alpha_labels[[measure]]) +
    common_theme() +
    scale_color_okabe_ito() + scale_fill_okabe_ito()
  list(plot = plot, stats = stats)
}

preg <- lapply(c("Observed", "Shannon"), alpha_by_pregnancy)
fig7 <- preg[[1]]$plot + preg[[2]]$plot + plot_layout(guides = "collect")
save_plot(fig7, "fig7_alpha_pregnancy", width = 16, height = 10)
save_table(bind_rows(lapply(preg, `[[`, "stats")), "fig7_alpha_pregnancy_wilcoxon")

# ---- Figure 8: BMI ---------------------------------------------------------------------------
# Spearman rank correlation on samples with a reported BMI; the line is a linear
# fit (geom_smooth(method = "lm")) for display.
alphas_bmi <- alphas[!is.na(alphas$BMI), ]

alpha_vs_bmi <- function(measure) {
  test <- cor.test(alphas_bmi$BMI, alphas_bmi[[measure]], method = "spearman")
  plot <- ggplot(alphas_bmi, aes(x = BMI, y = .data[[measure]])) +
    geom_point(size = 2) +
    geom_smooth(method = "lm", color = smooth_colour) +
    labs(x = "BMI", y = alpha_labels[[measure]]) +
    common_theme()
  list(plot = plot,
       stats = data.frame(measure = measure, n = nrow(alphas_bmi),
                          rho = unname(test$estimate), p_value = test$p.value))
}

bmi  <- lapply(c("Observed", "Shannon"), alpha_vs_bmi)
fig8 <- bmi[[1]]$plot + bmi[[2]]$plot
save_plot(fig8, "fig8_alpha_bmi", width = 16, height = 10)
save_table(bind_rows(lapply(bmi, `[[`, "stats")), "fig8_alpha_bmi_spearman")

# ---- Figure 9: age ----------------------------------------------------------------------------
# Plots: scatter with ggplot2's default smoother (display only).
# Statistics: GAM, measure ~ s(Age) + random-effect smooths for BioProject,
# SequencerBin and Geography (see fit_gam()).
alphas_age <- alphas[!is.na(alphas$Age), ]

alpha_vs_age <- function(measure) {
  model <- fit_gam(alphas_age, response = measure, smooth_var = "Age")
  plot  <- ggplot(alphas_age, aes(x = Age, y = .data[[measure]])) +
    geom_point(size = 2) +
    geom_smooth(color = smooth_colour) +
    labs(x = "Age", y = alpha_labels[[measure]]) +
    common_theme()
  list(plot = plot, model = model, stats = gam_smooth_table(model, measure))
}

age  <- lapply(c("Observed", "Shannon"), alpha_vs_age)
fig9 <- age[[1]]$plot + age[[2]]$plot
save_plot(fig9, "fig9_alpha_age", width = 16, height = 10)
save_table(bind_rows(lapply(age, `[[`, "stats")), "fig9_alpha_age_gam")
