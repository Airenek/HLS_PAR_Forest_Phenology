source("scripts/benchmark/figures/common.R")
qa <- "qa2"
  p_freq <- selection_frequency %>% filter(qa_rule == qa) %>%
    ggplot(aes(selected_model, n_outer_folds, fill = selected_model)) +
    geom_col(show.legend = FALSE) + facet_wrap(~ phase, scales = "free_y") +
    scale_fill_viridis_d(option = "C", end = 0.9) +
    labs(title = paste("Selected model frequency -", toupper(qa)), x = "Candidate model", y = "Outer folds") +
    theme_diag()
  save_plot(p_freq, paste0("selected_model_frequency_", qa, ".png"), 8, 4.3)

