# ==============================================================================
# Shared Utilities, Typography & Palettes for Main Manuscript Figures (1-7)
# Shared utilities for Main Manuscript Figures (1-7)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(patchwork)
  library(showtext)
  library(sysfonts)
  library(ragg)
})

resolve_workflow_root <- function() {
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) return(wd)
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    script_path <- normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = TRUE)
    # scripts/manuscript_figures/main/<script>.R -> up 3 levels
    cand <- dirname(dirname(dirname(dirname(script_path))))
    if (file.exists(file.path(cand, "data", "analysis", "qa2_records.csv"))) {
      return(cand)
    }
  }
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) {
    return(wd)
  }
  stop("Cannot resolve workflow root. Run from repository/working root or pass script path to Rscript.")
}

register_bitter_font <- function() {
  reg <- tryCatch(systemfonts::match_fonts("Bitter")$path, error = function(e) "")
  bld <- tryCatch(systemfonts::match_fonts("Bitter", weight = "bold")$path, error = function(e) reg)
  itl <- tryCatch(systemfonts::match_fonts("Bitter", italic = TRUE)$path, error = function(e) reg)
  if (nzchar(reg) && file.exists(reg)) {
    sysfonts::font_add("Bitter", regular = reg, bold = bld, italic = itl)
    showtext::showtext_auto()
    showtext::showtext_opts(dpi = 300)
    return("Bitter")
  }
  warning("Local Bitter font not found; falling back to 'sans'.")
  "sans"
}

PLOT_FONT <- register_bitter_font()

SPECIES_COLS <- c(
  "Beech" = "#007C91",
  "Oak"   = "#D89000",
  "BE"    = "#007C91",
  "OK"    = "#D89000"
)

TRAJ_COLS <- c(
  "Below-canopy PAR" = "#1565C0",
  "HLS EVI"          = "#2E7D32"
)

SCALE_COLS <- c(
  "Pooled"          = "#475569",
  "Between-site"    = "#2B6CB0",
  "Within-site"     = "#C0392B",
  "Year-controlled" = "#B58900"
)

METHOD_COLS <- c(
  "Base EVI"    = "#6E7A8A",
  "GTO"         = "#2B6CB0",
  "Nested LOSO" = "#6D28D9",
  "Fixed M\u2080" = "#C0392B",
  "Fixed M\u2081" = "#C0392B",
  "Fixed M\u2082" = "#C0392B",
  "Fixed M\u2083" = "#C0392B",
  "Fixed M\u2084" = "#C0392B",
  "Fixed M\u2085" = "#C0392B",
  "Fixed M\u2086" = "#C0392B",
  "Fixed M\u2087" = "#C0392B",
  "Fixed M\u2088" = "#C0392B"
)

theme_main <- function(base_size = 11) {
  theme_classic(base_size = base_size, base_family = PLOT_FONT) +
    theme(
      panel.grid.major = element_line(color = "grey86", linetype = "dashed", linewidth = 0.25),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = base_size - 0.5),
      legend.text = element_text(size = base_size - 1),
      plot.title = element_text(size = base_size + 0.5, face = "plain", hjust = 0, margin = margin(b = 4)),
      plot.subtitle = element_text(size = base_size - 1.5, color = "grey35", margin = margin(b = 5)),
      plot.tag = element_text(face = "bold", size = base_size + 2),
      axis.title = element_text(size = base_size - 0.5, color = "grey15"),
      axis.text = element_text(size = base_size - 1.5, color = "grey20"),
      strip.background = element_rect(fill = "white", color = "grey80", linewidth = 0.3),
      strip.text = element_text(face = "bold", size = base_size - 1, color = "grey20"),
      plot.margin = margin(8, 10, 8, 8)
    )
}

save_main_figure <- function(plot_obj, stem, width_in, height_in, root_dir, dpi = 300) {
  out_dir <- file.path(root_dir, "figures", "for_manuscript", "main")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  png_path <- file.path(out_dir, paste0(stem, ".png"))

  showtext::showtext_opts(dpi = dpi)
  ggsave(
    filename = png_path,
    plot = plot_obj,
    width = width_in,
    height = height_in,
    dpi = dpi,
    device = ragg::agg_png,
    bg = "white"
  )
  message(sprintf("Saved %s.png (%.1f x %.1f in)", stem, width_in, height_in))
  invisible(png_path)
}

build_season_figure <- function(phase_code, root_dir) {
  stopifnot(phase_code %in% c("SOS", "EOS"))
  is_sos <- (phase_code == "SOS")

  run_sum <- fread(file.path(root_dir, "data", "calibration", "final_model_transfer", "final_model_run_summary.csv")) %>%
    as_tibble() %>%
    filter(phase == phase_code)
  stopifnot(nrow(run_sum) == 1L)
  model_key <- as.character(run_sum$final_model[1])
  model_idx <- suppressWarnings(as.integer(sub("^M", "", model_key)))
  fixed_label <- if (is.finite(model_idx) && model_idx >= 0L && model_idx <= 9L) {
    paste0("Fixed M", intToUtf8(0x2080L + model_idx))
  } else {
    paste0("Fixed ", model_key)
  }
  fixed_panel_title <- paste0("C) ", fixed_label, " model")

  season_name <- if (is_sos) "Spring" else "Autumn"
  fig_title <- if (is_sos) "Start of Season" else "End of Season"
  boot_seed <- if (is_sos) 20260819L else 20261819L
  x_lim_traj <- if (is_sos) c(90, 150) else c(220, 350)
  x_brk_traj <- if (is_sos) seq(90, 150, by = 10) else seq(220, 340, by = 20)

  preds <- fread(file.path(root_dir, "data", "calibration", "final_model_transfer", "final_model_outer_predictions.csv")) %>%
    as_tibble() %>%
    filter(qa_rule == "qa2", phase == phase_code) %>%
    mutate(species = factor(species, levels = c("BE", "OK"), labels = c("Beech", "Oak")))

  frozen_metrics <- fread(file.path(root_dir, "data", "calibration", "final_model_transfer", "final_model_metrics.csv")) %>%
    as_tibble() %>%
    filter(phase == phase_code)

  stopifnot(nrow(preds) > 0, !anyDuplicated(preds[c("Site", "Year", "species")]))

  # Site-block cluster bootstrap for Panel F (B = 2,000 matching nested LOSO benchmark)
  method_cols <- c("pred_raw_EVI50", "pred_global_offset", "pred_nested_selected", "pred_final_fixed")
  method_disp <- c("Base EVI", "GTO", "Nested LOSO", fixed_label)
  method_keys <- c("RAW_EVI50", "GLOBAL_OFFSET", "NESTED_SELECTED", "FINAL_FIXED")

  set.seed(boot_seed)
  B <- 2000L
  sites <- sort(unique(preds$Site))
  n_sites <- length(sites)
  boot_rows <- vector("list", B)
  for (b in seq_len(B)) {
    samp <- tibble(Site = sample(sites, n_sites, replace = TRUE))
    sd_b <- inner_join(samp, preds, by = "Site", relationship = "many-to-many")
    boot_rows[[b]] <- map2_dfr(method_cols, method_disp, function(col, nm) {
      pr <- sd_b[[col]]; ob <- sd_b$observed_PAR_DOY
      tibble(Method = nm, RMSE = sqrt(mean((pr - ob)^2)), R2 = cor(pr, ob)^2)
    })
  }
  boot_all <- bind_rows(boot_rows)

  point_est <- map2_dfr(seq_along(method_cols), method_disp, function(i, nm) {
    pr <- preds[[method_cols[i]]]; ob <- preds$observed_PAR_DOY
    rmse_v <- sqrt(mean((pr - ob)^2))
    r2_v <- cor(pr, ob)^2
    bias_v <- mean(pr - ob)
    fm <- filter(frozen_metrics, method == method_keys[i])
    stopifnot(nrow(fm) == 1L, abs(rmse_v - fm$RMSE) < 1e-8, abs(r2_v - fm$R2) < 1e-8, abs(bias_v - fm$Bias) < 1e-8)
    tibble(Method = nm, N = length(ob), RMSE = rmse_v, R2 = r2_v, Bias = bias_v)
  })

  bench_df <- boot_all %>%
    group_by(Method) %>%
    summarise(
      RMSE_lo = quantile(RMSE, 0.025, na.rm = TRUE),
      RMSE_hi = quantile(RMSE, 0.975, na.rm = TRUE),
      R2_lo = quantile(R2, 0.025, na.rm = TRUE),
      R2_hi = quantile(R2, 0.975, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    inner_join(point_est, by = "Method") %>%
    pivot_longer(cols = c(RMSE, R2), names_to = "metric", values_to = "estimate") %>%
    mutate(
      ci_lo = if_else(metric == "RMSE", RMSE_lo, R2_lo),
      ci_hi = if_else(metric == "RMSE", RMSE_hi, R2_hi),
      Method_f = factor(Method, levels = rev(method_disp)),
      metric_f = factor(metric, levels = c("RMSE", "R2"), labels = c("RMSE (days)", "R\u00b2")),
      val_lbl = if_else(metric == "RMSE", sprintf("%.1f d", estimate), sprintf("%.2f", estimate))
    )

  # Scatter data (Panels A-C)
  raw_panel_title <- "A) Unadjusted HLS EVI\u2085\u2080"
  gto_panel_title <- "B) Global temporal offset"
  scatter_long <- preds %>%
    transmute(
      species, observed_PAR = observed_PAR_DOY,
      raw = pred_raw_EVI50,
      gto = pred_global_offset,
      fixed = pred_final_fixed
    ) %>%
    pivot_longer(cols = c(raw, gto, fixed), names_to = "key", values_to = "pred_DOY") %>%
    mutate(panel = case_when(
      key == "raw"   ~ raw_panel_title,
      key == "gto"   ~ gto_panel_title,
      key == "fixed" ~ fixed_panel_title
    ))

  lim <- range(c(scatter_long$observed_PAR, scatter_long$pred_DOY), na.rm = TRUE)
  lim <- c(floor(lim[1] - diff(lim) * 0.06), ceiling(lim[2] + diff(lim) * 0.06))

  make_scatter <- function(p_title, show_y = TRUE) {
    d <- filter(scatter_long, panel == p_title)
    err <- d$pred_DOY - d$observed_PAR
    bias_v <- mean(err)
    bias_str <- if (abs(round(bias_v, 1)) < 1e-9) "0.0" else sprintf("%+.1f", bias_v)
    lbl <- sprintf("n = %d\nR\u00b2 = %.2f\nRMSE = %.1f d\nBias = %s d",
                   nrow(d), cor(d$observed_PAR, d$pred_DOY)^2, sqrt(mean(err^2)), bias_str)
    p <- ggplot(d, aes(observed_PAR, pred_DOY, color = species)) +
      geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "grey40", linewidth = 0.80) +
      geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = FALSE,
                  color = "grey25", linetype = "dashed", linewidth = 0.70, fullrange = TRUE) +
      geom_point(size = 2.4, alpha = 0.82) +
      annotate("text", x = lim[1] + 0.04 * diff(lim), y = lim[2] - 0.04 * diff(lim),
               label = lbl, hjust = 0, vjust = 1, family = PLOT_FONT, size = 3.6, color = "grey20", lineheight = 1.15) +
      scale_color_manual(values = SPECIES_COLS, breaks = c("Beech", "Oak"), name = "Species") +
      scale_x_continuous(breaks = pretty(lim, n = 5)) +
      scale_y_continuous(breaks = pretty(lim, n = 5)) +
      coord_cartesian(xlim = lim, ylim = lim, expand = FALSE) +
      guides(color = guide_legend(nrow = 1, override.aes = list(size = 3.2, alpha = 1))) +
      labs(title = p_title, x = "PAR-derived phenodate (DOY)",
           y = if (show_y) "EVI-derived phenodate (DOY)" else NULL) +
      theme_main(12.2) +
      theme(aspect.ratio = 1)
    if (!show_y) p <- p + theme(axis.title.y = element_blank())
    p
  }

  # Trajectory panels (D, E) from frozen figure_trajectory_curves.csv
  curves <- fread(file.path(root_dir, "data", "analysis", "figure_trajectory_curves.csv")) %>%
    as_tibble() %>%
    filter(phase == season_name)
  cross <- fread(file.path(root_dir, "data", "analysis", "figure_trajectory_crossings.csv")) %>%
    as_tibble() %>%
    filter(phase == season_name)

  yr_rng <- range(c(curves$lo, curves$hi, 0, 1), na.rm = TRUE)
  y_lim_traj <- c(min(-0.10, yr_rng[1] - 0.04), max(1.04, yr_rng[2] + 0.04))

  make_traj <- function(sp_name, p_title, show_y = TRUE) {
    dc <- filter(curves, species == sp_name) %>%
      mutate(signal = factor(if_else(signal == "PAR", "Below-canopy PAR", "HLS EVI"),
                             levels = c("Below-canopy PAR", "HLS EVI")))
    cr <- filter(cross, species == sp_name) %>%
      mutate(signal = factor(if_else(signal == "PAR", "Below-canopy PAR", "HLS EVI"),
                             levels = c("Below-canopy PAR", "HLS EVI")))
    p <- ggplot(dc, aes(DOY, mean, color = signal, fill = signal)) +
      geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, color = NA) +
      geom_line(linewidth = 0.95)
    if (nrow(cr) == 2) {
      p <- p +
        annotate("segment", x = min(cr$DOY), xend = max(cr$DOY), y = 0.5, yend = 0.5,
                 linetype = "dashed", color = "grey35", linewidth = 0.65) +
        geom_point(data = cr, aes(DOY, 0.5, color = signal), inherit.aes = FALSE, size = 2.8)
    }
    p <- p +
      scale_color_manual(values = TRAJ_COLS, name = "Trajectory") +
      scale_fill_manual(values = TRAJ_COLS, name = "Trajectory") +
      scale_x_continuous(breaks = x_brk_traj) +
      scale_y_continuous(breaks = seq(0, 1, by = 0.2)) +
      coord_cartesian(xlim = x_lim_traj, ylim = y_lim_traj, expand = FALSE) +
      guides(color = guide_legend(nrow = 1, override.aes = list(linewidth = 1.1)), fill = guide_legend(nrow = 1)) +
      labs(title = p_title, x = "Day of year (DOY)",
           y = if (show_y) "Normalized transition" else NULL) +
      theme_main(12.2) +
      theme(aspect.ratio = 1)
    if (!show_y) p <- p + theme(axis.title.y = element_blank())
    p
  }

  # Panel F: Outer-site performance (4 methods)
  r2_blank <- tibble(
    metric_f = factor("R\u00b2", levels = c("RMSE (days)", "R\u00b2")),
    estimate = c(0, 1.0)
  )

  p_F <- ggplot(bench_df, aes(estimate, Method_f)) +
    geom_blank(data = r2_blank, aes(x = estimate), inherit.aes = FALSE) +
    geom_segment(aes(x = 0, xend = estimate, y = Method_f, yend = Method_f), color = "grey82", linewidth = 0.6) +
    geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), orientation = "y", width = 0.20, linewidth = 0.80, color = "grey35") +
    geom_point(aes(fill = Method), shape = 21, size = 3.7, stroke = 0.7, color = "white") +
    geom_text(aes(x = estimate, y = as.numeric(Method_f) + 0.28, label = val_lbl),
              hjust = 0.5, vjust = 0, family = PLOT_FONT, fontface = "bold", size = 3.2, color = "grey15") +
    facet_grid(. ~ metric_f, scales = "free_x") +
    scale_fill_manual(values = METHOD_COLS, guide = "none") +
    scale_y_discrete(limits = rev(method_disp), expand = expansion(add = c(0.45, 0.65))) +
    scale_x_continuous(
      expand = expansion(mult = c(0.04, 0.14)),
      breaks = function(limits) {
        if (limits[2] <= 1.5) c(0, 0.5, 1.0)
        else if (limits[2] <= 10) seq(0, 8, by = 2)
        else seq(0, 20, by = 5)
      },
      labels = function(b) if (max(b, na.rm = TRUE) <= 1.01) sprintf("%.1f", b) else sprintf("%.0f", b)
    ) +
    labs(title = "F) Outer-site performance", x = "Outer-site estimate (95% CI)", y = NULL) +
    theme_main(12.2) +
    theme(
      aspect.ratio = 2.0,
      panel.grid.major.y = element_blank(),
      panel.spacing = unit(3, "mm"),
      axis.text.y = element_text(face = "bold", color = "grey20", size = 10.5),
      strip.text = element_text(face = "bold", size = 11.2, color = "grey20"),
      legend.position = "none"
    )

  p_A <- make_scatter("A) Unadjusted HLS EVI\u2085\u2080", TRUE)
  p_B <- make_scatter("B) Global temporal offset", FALSE)
  p_C <- make_scatter(fixed_panel_title, FALSE)
  p_D <- make_traj("Beech", "D) Beech trajectories", TRUE)
  p_E <- make_traj("Oak", "E) Oak trajectories", FALSE)

  wrap_plots(A = p_A, B = p_B, C = p_C, D = p_D, E = p_E, F = p_F,
             design = "ABC\nDEF", heights = c(1, 1), widths = c(1, 1, 1), guides = "collect") +
    plot_annotation(
      title = fig_title,
      theme = theme(plot.title = element_text(family = PLOT_FONT, face = "bold", size = 15.5, hjust = 0, margin = margin(b = 4)))
    ) &
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.title = element_text(face = "bold", size = 12),
      legend.text = element_text(size = 11.5)
    )
}
