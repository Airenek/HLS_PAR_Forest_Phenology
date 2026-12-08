source("scripts/benchmark/figures/common.R")
p_four_scatter <- ggplot(four_way_long, aes(observed_PAR_DOY, predicted_DOY, color = species)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey35") +
  geom_point(alpha = 0.75, size = 1.7) +
  facet_grid(phase ~ method, scales = "free") +
  scale_color_manual(values = species_colors, labels = SPECIES_LABELS) +
  labs(
    title = "Four-way held-out prediction comparison",
    x = "Observed PAR phenodate (DOY)", y = "Predicted phenodate (DOY)", color = "Species"
  ) + theme_diag()
save_plot(p_four_scatter, "four_way_observed_vs_predicted_qa2.png", 13, 6.3)

