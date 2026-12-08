# ==============================================================================
# Figure 2: Common Annual 50% EVI (V3) and Season-Specific PAR50 Extraction
#   Panel A: Annual HLS EVI reconstruction and common 50% extraction (V3)
#   Panel B: Below-canopy PAR reconstruction and season-specific 50% extraction
# Exemplar: Site 69 (069_OK_Tvrdonice), Year 2024
# ==============================================================================

.find_main_dir <- function() {
  if (file.exists("scripts/manuscript_figures/main/common_main.R")) return("scripts/manuscript_figures/main")
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    d <- dirname(normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "common_main.R"))) return(d)
  }
  stop("Cannot locate common_main.R")
}
source(file.path(.find_main_dir(), "common_main.R"))

suppressPackageStartupMessages({
  library(shadowtext)
  library(ggpattern)
  library(lubridate)
})

ROOT_DIR <- resolve_workflow_root()
TARGET_SITE <- "69"
TARGET_YEAR <- 2024L

EVI_PROC_DIR <- file.path(ROOT_DIR, "data", "EVI", "calibration", "processed")
EVI_PHENO_DIR <- file.path(ROOT_DIR, "data", "EVI", "calibration", "phenology")
EVI_REF_DIR <- file.path(ROOT_DIR, "data", "EVI", "calibration", "reference")
PAR_PHENO_DIR <- file.path(ROOT_DIR, "data", "PAR", "calibration", "phenology")
if (!file.exists(file.path(PAR_PHENO_DIR, "smoothed_data_all.csv"))) {
  stop("Figure 2 requires daily normalized PAR time series (data/PAR/calibration/phenology/smoothed_data_all.csv), which are only available in the full raw-PAR workflow.")
}

double_logistic <- function(t, A1, A2, k1, k2, t1, t2, offset) {
  offset + A1 / (1 + exp(-k1 * (t - t1))) + A2 / (1 + exp(-k2 * (t - t2)))
}

days_in_year <- if (leap_year(TARGET_YEAR)) 366L else 365L
plot_x_min <- -65
plot_x_max <- 455
buffer_lines <- c(0, days_in_year + 1)

# --- Load frozen EVI data -----------------------------------------------------
single_ref <- fread(file.path(EVI_REF_DIR, "longterm_reference.csv")) %>%
  as_tibble() %>%
  filter(
    as.character(suppressWarnings(as.numeric(substr(plot_name, 1, 3)))) == TARGET_SITE |
      grepl(paste0("^0*", TARGET_SITE, "_"), plot_name)
  )
stopifnot(nrow(single_ref) > 0)

smooth_envelope <- bind_rows(
  single_ref %>% mutate(DOY_cont = DOY - days_in_year),
  single_ref %>% mutate(DOY_cont = DOY),
  single_ref %>% mutate(DOY_cont = DOY + days_in_year)
) %>% filter(between(DOY_cont, plot_x_min, plot_x_max))

evi_pts_df <- fread(file.path(EVI_PROC_DIR, "EVI_unsmoothed_filtered_all_years.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site)) %>%
  filter(Site == TARGET_SITE, Year == TARGET_YEAR) %>%
  mutate(PointGroup = if_else(between(DOY_cont, 1, days_in_year), "Core year", "Buffer"))

evi_fit_df <- fread(file.path(EVI_PHENO_DIR, "evi_whittaker_fits.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site)) %>%
  filter(Site == TARGET_SITE, Year == TARGET_YEAR)

evi_qa_df <- fread(file.path(EVI_PHENO_DIR, "evi_qa_all.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site)) %>%
  filter(Site == TARGET_SITE, Year == TARGET_YEAR)

evi_ann_df <- fread(file.path(EVI_PHENO_DIR, "evi_annual_seasonal_thresholds.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site)) %>%
  filter(Site == TARGET_SITE, Year == TARGET_YEAR)

stopifnot(nrow(evi_pts_df) > 0, nrow(evi_fit_df) > 0, nrow(evi_qa_df) == 1L, nrow(evi_ann_df) == 1L)

# ==============================================================================
# PANEL A: Annual HLS EVI reconstruction and common 50% extraction (V3)
# ==============================================================================
sos_a <- evi_qa_df$EVI_SOS_base[1]
eos_a <- evi_qa_df$EVI_EOS_base[1]
b_sp_evi <- evi_ann_df$b_spring[1]
p_sp_evi <- evi_ann_df$p_spring[1]
th_sos_evi <- evi_ann_df$thresh_sos_base[1]
th_eos_evi <- evi_ann_df$thresh_eos_base[1]

buffer_rects_a <- tibble(xmin = c(plot_x_min, days_in_year + 1), xmax = c(0, plot_x_max), ymin = -Inf, ymax = Inf)

evi_refs <- tibble(
  x1 = c(-30, 145),
  x2 = c(75, 195),
  y  = c(b_sp_evi, p_sp_evi)
)
evi_refs_ext <- tibble(
  x1 = c(75, 75, 195),
  x2 = c(eos_a, 145, eos_a),
  y  = c(b_sp_evi, p_sp_evi, p_sp_evi)
)
evi_amp_bars <- tibble(
  x = c(sos_a, eos_a),
  y1 = c(b_sp_evi, b_sp_evi),
  y2 = c(p_sp_evi, p_sp_evi),
  col = c("seagreen4", "firebrick3")
)

p_a <- ggplot() +
  ggpattern::geom_rect_pattern(
    data = buffer_rects_a,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    pattern = "stripe", pattern_angle = 55,
    fill = "#E1F5FC", pattern_fill = "#B3E5FC",
    pattern_density = 0.4, alpha = 0.45, pattern_colour = NA, inherit.aes = FALSE
  ) +
  geom_ribbon(data = smooth_envelope, aes(DOY_cont, ymin = lower_buffer, ymax = upper_buffer),
              fill = "grey60", alpha = 0.18, inherit.aes = FALSE) +
  geom_vline(xintercept = buffer_lines, linetype = "dashed", color = "lightskyblue2", linewidth = 0.7) +
  # Subtle shared 50% threshold line connecting SOS and EOS crossings
  annotate("segment", x = sos_a, xend = eos_a, y = th_sos_evi, yend = th_eos_evi,
           color = "grey50", linewidth = 0.45, linetype = "dotted") +
  # Thin dashed purple reference extensions across both transitions
  geom_segment(data = evi_refs_ext, aes(x = x1, xend = x2, y = y, yend = y),
               color = "#6D28D9", linewidth = 0.50, linetype = "dashed", alpha = 0.85) +
  geom_line(data = filter(evi_fit_df, between(DOY_cont, plot_x_min, plot_x_max)),
            aes(DOY_cont, fitted), color = "grey15", linewidth = 0.9) +
  geom_point(data = filter(evi_pts_df, flag_final_keep),
             aes(DOY_cont, mean_EVI, color = PointGroup), alpha = 0.78, size = 1.5) +
  geom_point(data = filter(evi_pts_df, !flag_in_envelope),
             aes(DOY_cont, mean_EVI), color = "firebrick2", shape = 17, size = 1.7, alpha = 0.85) +
  geom_point(data = filter(evi_pts_df, flag_in_envelope, flag_hampel_outlier),
             aes(DOY_cont, mean_EVI), color = "firebrick2", shape = 4, stroke = 0.75, size = 1.8, alpha = 0.85) +
  geom_point(data = filter(evi_pts_df, flag_in_envelope, !flag_hampel_outlier, flag_spike_outlier),
             aes(DOY_cont, mean_EVI), color = "firebrick2", shape = 18, size = 2.1, alpha = 0.85) +
  # Solid purple reference levels (B_spring, P_spring) drawn ON TOP of the black model-fit line
  geom_segment(data = evi_refs, aes(x = x1, xend = x2, y = y, yend = y),
               color = "#6D28D9", linewidth = 1.05, linetype = "solid") +
  # Vertical amplitude arrows placed precisely on SOS and EOS DOYs
  geom_segment(data = evi_amp_bars, aes(x = x, xend = x, y = y1, yend = y2),
               color = evi_amp_bars$col, linewidth = 0.65, alpha = 0.9,
               arrow = arrow(ends = "both", length = unit(0.08, "in"))) +
  annotate("point", x = c(sos_a, eos_a), y = c(th_sos_evi, th_eos_evi),
           shape = 21, fill = c("seagreen4", "firebrick3"), color = "white", stroke = 0.9, size = 3.5) +
  shadowtext::geom_shadowtext(
    data = tibble(
      x = c(sos_a - 8, eos_a + 8),
      y = c(th_sos_evi + 0.03, th_eos_evi + 0.04),
      lbl = c(sprintf("SOS (%.1f)", sos_a), sprintf("EOS (%.1f)", eos_a)),
      hj = c(1, 0)
    ),
    aes(x = x, y = y, label = lbl, hjust = hj),
    color = c("seagreen4", "firebrick3"),
    parse = FALSE,
    family = PLOT_FONT, bg.color = "white", bg.r = 0.15, size = 3.0
  ) +
  shadowtext::geom_shadowtext(
    data = tibble(
      x = c(22, 170),
      y = c(b_sp_evi - 0.055, p_sp_evi + 0.055),
      lbl = c("B[spring]", "P[vegetation]")
    ),
    aes(x = x, y = y, label = lbl),
    color = "#6D28D9", parse = TRUE,
    family = PLOT_FONT, bg.color = "white", bg.r = 0.15, size = 3.7
  ) +
  scale_color_manual(values = c("Buffer" = "steelblue2", "Core year" = "grey30"), guide = "none") +
  scale_x_continuous(breaks = seq(0, 420, by = 60)) +
  coord_cartesian(xlim = c(plot_x_min, plot_x_max), ylim = c(0, 0.95), expand = FALSE) +
  labs(title = "A) Annual HLS EVI trajectory reconstruction and phenodates extraction", x = "Day of year", y = "HLS EVI") +
  theme_main(11) +
  theme(panel.grid.major = element_blank(), legend.position = "none")

# ==============================================================================
# PANEL B: Below-canopy PAR reconstruction and season-specific 50% extraction
# ==============================================================================
par_smooth_df <- fread(file.path(PAR_PHENO_DIR, "smoothed_data_all.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Number)) %>%
  filter(Site == TARGET_SITE, year(as.Date(Date)) == TARGET_YEAR) %>%
  arrange(DOY)

par_params_df <- fread(file.path(PAR_PHENO_DIR, "parameters_all.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site)) %>%
  filter(Site == TARGET_SITE, Year == TARGET_YEAR)

par_pheno_df <- fread(file.path(PAR_PHENO_DIR, "phenology_all.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site)) %>%
  filter(Site == TARGET_SITE, Year == TARGET_YEAR)

stopifnot(nrow(par_smooth_df) > 0, nrow(par_params_df) == 1L, nrow(par_pheno_df) == 1L)

p_row <- par_params_df[1, ]
doy_seq_par <- seq(1, days_in_year, by = 0.5)
par_fitted_df <- tibble(
  DOY = doy_seq_par,
  Fitted = double_logistic(doy_seq_par, p_row$A1, p_row$A2, p_row$k1, p_row$k2, p_row$t1, p_row$t2, p_row$offset)
)
t_peak_par <- doy_seq_par[which.max(par_fitted_df$Fitted)]

sos_b <- par_pheno_df$PAR_SOS[1]
eos_b <- par_pheno_df$PAR_EOS[1]
b_sp_par <- par_pheno_df$b_spring[1]
p_sum_par <- par_pheno_df$p_summer[1]
b_au_par <- par_pheno_df$b_autumn[1]
th_sos_par <- par_pheno_df$thresh_sos[1]
th_eos_par <- par_pheno_df$thresh_eos[1]

par_refs <- tibble(
  x1 = c(1, 140, 335),
  x2 = c(80, 275, days_in_year),
  y  = c(b_sp_par, p_sum_par, b_au_par)
)
par_refs_ext <- tibble(
  x1 = c(80, 80, 275, 275),
  x2 = c(140, 140, 335, 335),
  y  = c(b_sp_par, p_sum_par, p_sum_par, b_au_par)
)
par_amp_bars <- tibble(
  x = c(sos_b, eos_b),
  y1 = c(b_sp_par, b_au_par),
  y2 = c(p_sum_par, p_sum_par),
  col = c("seagreen4", "firebrick3")
)

p_b <- ggplot() +
  geom_point(data = filter(par_smooth_df, flag_csi_valid),
             aes(DOY, normPAR), color = "grey55", alpha = 0.5, size = 1.1) +
  geom_point(data = filter(par_smooth_df, !flag_csi_valid),
             aes(DOY, normPAR), color = "coral2", alpha = 0.35, size = 0.85) +
  geom_line(data = drop_na(par_smooth_df, rolling_final),
            aes(DOY, rolling_final), color = TRAJ_COLS["Below-canopy PAR"], linewidth = 0.55, linetype = "dashed") +
  # Thin dashed purple baseline extensions across transitions
  geom_segment(data = par_refs_ext, aes(x = x1, xend = x2, y = y, yend = y),
               color = "#6D28D9", linewidth = 0.50, linetype = "dashed", alpha = 0.85) +
  geom_line(data = par_fitted_df, aes(DOY, Fitted), color = "grey15", linewidth = 0.9) +
  # Solid purple baselines drawn ON TOP of the black model-fit line, bounded away from summer
  geom_segment(data = par_refs, aes(x = x1, xend = x2, y = y, yend = y),
               color = "#6D28D9", linewidth = 1.05) +
  # Vertical amplitude arrows placed precisely on SOS and EOS DOYs
  geom_segment(data = par_amp_bars, aes(x = x, xend = x, y = y1, yend = y2),
               color = par_amp_bars$col, linewidth = 0.65, alpha = 0.9,
               arrow = arrow(ends = "both", length = unit(0.08, "in"))) +
  annotate("point", x = c(sos_b, eos_b), y = c(th_sos_par, th_eos_par),
           shape = 21, fill = c("seagreen4", "firebrick3"), color = "white", stroke = 0.9, size = 3.5) +
  shadowtext::geom_shadowtext(
    data = tibble(
      x = c(sos_b - 8, eos_b - 8),
      y = c(th_sos_par + 0.025, th_eos_par + 0.020),
      lbl = c(sprintf("SOS (%.1f)", sos_b), sprintf("EOS (%.1f)", eos_b)),
      hj = c(1, 1)
    ),
    aes(x = x, y = y, label = lbl, hjust = hj),
    color = c("seagreen4", "firebrick3"),
    parse = FALSE,
    family = PLOT_FONT, bg.color = "white", bg.r = 0.15, size = 3.0
  ) +
  shadowtext::geom_shadowtext(
    data = tibble(
      x = c(40, t_peak_par, 350),
      y = c(b_sp_par - 0.032, p_sum_par + 0.025, b_au_par - 0.032),
      lbl = c("B[spring]", "P[vegetation]", "B[autumn]")
    ),
    aes(x = x, y = y, label = lbl),
    color = "#6D28D9", parse = TRUE,
    family = PLOT_FONT, bg.color = "white", bg.r = 0.15, size = 3.7
  ) +
  scale_x_continuous(breaks = seq(0, 420, by = 60)) +
  coord_cartesian(xlim = c(plot_x_min, plot_x_max), ylim = c(0.55, 1.03), expand = FALSE) +
  labs(title = "B) Annual below-canopy PAR trajectory reconstruction and phenodates extraction",
       x = "Day of year", y = "Inverted below-canopy PAR signal") +
  theme_main(11) +
  theme(panel.grid.major = element_blank(), legend.position = "none")

# ==============================================================================
# UNIFIED BOTTOM LEGEND (6 items across 2 compact rows)
# ==============================================================================
legend_df <- tibble(
  label = c(
    "EVI envelope outlier", "EVI Hampel outlier", "EVI local spike outlier",
    "PAR 5-day rolling median", "Model fit", "Reference level"
  ),
  x = c(0.03, 0.34, 0.65, 0.03, 0.34, 0.65),
  y = c(0.72, 0.72, 0.72, 0.25, 0.25, 0.25),
  type = c("point", "point", "point", "line", "line", "line"),
  shape = c(17, 4, 18, NA, NA, NA),
  color = c("firebrick2", "firebrick2", "firebrick2", TRAJ_COLS["Below-canopy PAR"], "grey15", "#6D28D9"),
  linetype = c("solid", "solid", "solid", "dashed", "solid", "solid")
)

shared_legend <- ggplot() +
  geom_point(data = filter(legend_df, type == "point"),
             aes(x = x, y = y),
             shape = c(17, 4, 18), color = "firebrick2",
             size = c(2.0, 2.0, 2.3), stroke = c(0, 0.8, 0)) +
  geom_segment(data = filter(legend_df, type == "line"),
               aes(x = x - 0.015, xend = x + 0.015, y = y, yend = y),
               color = c(TRAJ_COLS["Below-canopy PAR"], "grey15", "#6D28D9"),
               linetype = c("dashed", "solid", "solid"), linewidth = 0.85) +
  geom_text(data = legend_df, aes(x = x + 0.025, y = y, label = label),
            family = PLOT_FONT, size = 3.2, hjust = 0, vjust = 0.5, color = "grey15") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  theme_void()

composite_fig2 <- (p_a / p_b / shared_legend) +
  plot_layout(heights = c(1, 1, 0.16))

save_main_figure(composite_fig2, "figure_2", width_in = 8.5, height_in = 8.4, root_dir = ROOT_DIR)
