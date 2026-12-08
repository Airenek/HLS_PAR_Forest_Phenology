source("scripts/benchmark/figures/common.R")
qa <- "qa2"
  pdat <- filter(all_predictions, qa_rule == qa)
  p_obs <- ggplot(pdat, aes(observed_PAR_DOY, predicted_PAR_DOY, color = species)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey35") +
    geom_point(alpha = 0.75, size = 2) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed", linewidth = 0.6) +
    facet_wrap(~ phase, scales = "free") +
    scale_color_manual(values = species_colors, labels = SPECIES_LABELS) +
    labs(
      title = paste("Nested outer-site predictions -", toupper(qa)),
      x = "Observed PAR phenodate (DOY)", y = "Nested predicted PAR phenodate (DOY)", color = "Species"
    ) + theme_diag()
  save_plot(p_obs, paste0("observed_vs_predicted_", qa, ".png"), 8, 4.5)

