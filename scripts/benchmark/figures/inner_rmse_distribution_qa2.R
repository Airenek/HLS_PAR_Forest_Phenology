source("scripts/benchmark/figures/common.R")
qa <- "qa2"
  p_inner <- all_inner_performance %>% filter(qa_rule == qa, candidate_available) %>%
    ggplot(aes(model, RMSE, fill = model)) +
    geom_boxplot(outlier.shape = NA, show.legend = FALSE) +
    geom_jitter(position = position_jitter(width = 0.12, seed = 42), alpha = 0.35, size = 0.8, show.legend = FALSE) +
    facet_wrap(~ phase, scales = "free_y") + scale_fill_viridis_d(option = "C", end = 0.9) +
    labs(title = paste("Inner-LOSO RMSE -", toupper(qa)), x = "Candidate model", y = "RMSE (DOY)") +
    theme_diag()
  save_plot(p_inner, paste0("inner_rmse_distribution_", qa, ".png"), 8, 4.5)