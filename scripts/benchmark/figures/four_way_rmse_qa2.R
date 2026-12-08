source("scripts/benchmark/figures/common.R")
p_four_rmse <- ggplot(four_way_metrics, aes(method, RMSE, fill = method)) +
  geom_col(show.legend = FALSE) + geom_text(aes(label = sprintf("%.2f", RMSE)), vjust = -0.4, size = 3.4) +
  facet_wrap(~ phase, scales = "free_y") +
  labs(title = "Four-way held-out comparison", x = NULL, y = "RMSE (DOY)") +
  theme_diag() + theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_plot(p_four_rmse, "four_way_rmse_qa2.png", 9, 4.7)

