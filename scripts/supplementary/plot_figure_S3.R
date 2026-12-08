# ==============================================================================
# Figure S3: Sensitivity of SZA-adjusted PAR reconstruction to autumn slope
#            lower-bound constraints (k2 >= 0.05 vs k2 >= 0.025)
# Sources: frozen diagnostics/figure_7_sensitivity/data/{sza_slope_bound_site_years.csv,
#          par_transformations_phenology.csv} and data/PAR/calibration/normPAR/
# Outputs: supplementary_publication/figures/Figure_S3_sza_slope_bound_sensitivity.{pdf,png}
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(lubridate)
  library(patchwork)
  library(systemfonts)
  library(ragg)
})

resolve_workflow_root <- function() {
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) return(wd)
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    sp <- normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = FALSE)
    cand <- dirname(dirname(dirname(sp)))
    if (file.exists(file.path(cand, "data", "analysis", "qa2_records.csv"))) return(cand)
  }
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) return(wd)
  stop("Cannot resolve workflow root.")
}

ROOT <- resolve_workflow_root()
OUT_DIR <- file.path(ROOT, "supplementary_publication", "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAM <- tryCatch({
  p <- systemfonts::match_fonts("Bitter")$path
  if (nzchar(p) && file.exists(p)) "Bitter" else "sans"
}, error = function(e) "sans")

theme_supp <- function(base_size = 11.0) {
  theme_classic(base_size = base_size, base_family = FONT_FAM) +
    theme(
      panel.grid.major = element_line(color = "grey86", linetype = "dashed", linewidth = 0.25),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = base_size - 1.0),
      legend.text = element_text(size = base_size - 1.2),
      plot.title = element_text(size = base_size + 0.3, face = "plain", hjust = 0, margin = margin(b = 2)),
      plot.subtitle = element_text(size = base_size - 2.0, color = "grey35", margin = margin(b = 5)),
      plot.tag = element_text(face = "bold", size = base_size + 2.0),
      axis.title = element_text(size = base_size - 0.8, color = "grey15"),
      axis.text = element_text(size = base_size - 1.5, color = "grey20"),
      plot.margin = margin(8, 10, 8, 8)
    )
}

# 1. Load frozen SZA diagnostic tables (n = 66 primary Joint-QA2 EOS site-years)
normpar_files <- file.path(ROOT, "data", "PAR", "calibration", "normPAR", paste0("normPAR_", 2023:2025, ".csv"))
if (!all(file.exists(normpar_files))) stop("Figure S3 requires daily normPAR_*.csv series (available in the full raw-PAR workflow).")
sza_sy <- fread(file.path(ROOT, "diagnostics", "figure_7_sensitivity", "data", "sza_slope_bound_site_years.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site))
par_tr <- fread(file.path(ROOT, "diagnostics", "figure_7_sensitivity", "data", "par_transformations_phenology.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site))

s1_path <- file.path(ROOT, "tables", "supporting", "table_S1_site_characteristics.csv")
meta <- if (file.exists(s1_path)) {
  fread(s1_path) %>%
    as_tibble() %>%
    transmute(Site = as.character(Site_ID), Latitude = Latitude_N, Species = Species_group)
} else {
  fread(file.path(ROOT, "data", "raw_inputs", "DendroNetwork_plot_list.csv"), sep = ";") %>%
    as_tibble() %>%
    filter(spp_abb %in% c("BE", "OK")) %>%
    transmute(
      Site = as.character(plot_ID),
      Latitude = as.numeric(latitude),
      Species = ifelse(spp_abb == "BE", "Beech", "Oak")
    )
}

p_eos66 <- filter(sza_sy, in_primary_qa2_eos == TRUE)
stopifnot(nrow(p_eos66) == 66L)

# Panel A: Distribution of fitted k2 under original vs relaxed lower bound
k2_df <- bind_rows(
  p_eos66 %>% transmute(Bound = "Original (k\u2082 \u2265 0.05)", k2 = k2_05),
  p_eos66 %>% transmute(Bound = "Relaxed (k\u2082 \u2265 0.025)", k2 = k2_025)
) %>%
  mutate(Bound = factor(Bound, levels = c("Original (k\u2082 \u2265 0.05)", "Relaxed (k\u2082 \u2265 0.025)")))

p_A <- ggplot(k2_df, aes(k2, fill = Bound, color = Bound)) +
  geom_histogram(position = "identity", bins = 24, alpha = 0.42, linewidth = 0.4) +
  geom_vline(
    xintercept = c(0.025, 0.0445, 0.050, 0.069),
    linetype = c("dotted", "dashed", "dotted", "dashed"),
    color = c("#1565C0", "#1565C0", "#D97706", "#D97706"),
    linewidth = 0.6
  ) +
  annotate("text", x = 0.0505, y = 43.5, label = "44/66 pinned\nat k\u2082 = 0.05",
           hjust = 0, vjust = 1, family = FONT_FAM, size = 2.9, color = "#B45309") +
  scale_fill_manual(
    values = c("Original (k\u2082 \u2265 0.05)" = "#F59E0B", "Relaxed (k\u2082 \u2265 0.025)" = "#2563EB"),
    name = "Bound"
  ) +
  scale_color_manual(
    values = c("Original (k\u2082 \u2265 0.05)" = "#D97706", "Relaxed (k\u2082 \u2265 0.025)" = "#1565C0"),
    name = "Bound"
  ) +
  scale_x_continuous(breaks = seq(0.025, 0.075, by = 0.01)) +
  labs(
    tag = "(A)",
    title = "Fitted autumn decay steepness k\u2082 (n = 66)",
    subtitle = "Dotted: lower bounds (0.025 vs 0.05); dashed: 2% QA margin (0.0445 vs 0.069)",
    x = expression("Fitted autumn steepness parameter " * k[2] * " (d"^{-1} * ")"),
    y = "Site-years"
  ) +
  theme_supp(11.0) +
  theme(legend.position = "bottom")

# Panel B: Extracted autumn phenodates under original vs relaxed bound (or delta vs k2)
p_eos_diag <- p_eos66 %>%
  mutate(
    qa_lbl = factor(if_else(EOS_QA_025 == 2L, "QA2 (relaxed)", "QA1 (relaxed)"),
                    levels = c("QA2 (relaxed)", "QA1 (relaxed)")),
    is_ex = (Site == "33" & Year == 2024L) | (Site == "70" & Year == 2025L),
    ex_lbl = case_when(
      Site == "33" & Year == 2024L ~ "Site 33 (2024)",
      Site == "70" & Year == 2025L ~ "Site 70 (2025)",
      TRUE ~ ""
    )
  )

p_B <- ggplot(p_eos_diag, aes(EOS_05, EOS_025, color = qa_lbl, shape = qa_lbl)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey45", linewidth = 0.7) +
  geom_point(size = 2.3, alpha = 0.85) +
  geom_point(data = filter(p_eos_diag, is_ex), size = 3.8, stroke = 0.9, fill = NA, shape = 21, color = "grey10") +
  annotate("text", x = 281.0, y = 278.5, label = "Site 33 (2024)\n\u0394EOS = \u22120.3 d",
           hjust = 0, vjust = 1, family = FONT_FAM, size = 2.8, color = "#005A6B") +
  annotate("text", x = 278.5, y = 299.6, label = "Site 70 (2025)\n\u0394EOS = +22.4 d",
           hjust = 0, vjust = 0.5, family = FONT_FAM, size = 2.8, color = "#991B1B") +
  scale_color_manual(values = c("QA2 (relaxed)" = "#007C91", "QA1 (relaxed)" = "#C0392B"), name = "Relaxed QA") +
  scale_shape_manual(values = c("QA2 (relaxed)" = 16, "QA1 (relaxed)" = 17), name = "Relaxed QA") +
  coord_cartesian(xlim = c(255, 303), ylim = c(255, 303)) +
  scale_x_continuous(breaks = seq(260, 300, by = 10)) +
  scale_y_continuous(breaks = seq(260, 300, by = 10)) +
  labs(
    tag = "(B)",
    title = "Autumn EOS: original vs. relaxed bounds",
    subtitle = "1:1 diagonal; circled points shown in (C) and (D)",
    x = "Original bound (k\u2082 \u2265 0.05) EOS (DOY)",
    y = "Relaxed bound (k\u2082 \u2265 0.025) EOS (DOY)"
  ) +
  theme_supp(11.0) +
  theme(legend.position = "bottom")

# 2. Reconstruct SZA daily series ONLY for the two selected representative site-years
#    (exact formula from scripts/manuscript_figures/main/figure_7.R L450-495)
effective_cos_sza <- function(lat_deg, doy) {
  lat <- lat_deg * pi / 180
  g <- 2 * pi * (doy - 1) / 365
  decl <- 0.006918 - 0.399912 * cos(g) + 0.070257 * sin(g) -
    0.006758 * cos(2 * g) + 0.000907 * sin(2 * g) -
    0.002697 * cos(3 * g) + 0.001480 * sin(3 * g)
  x <- pmin(pmax(-tan(lat) * tan(decl), -1), 1)
  omega0 <- acos(x)
  out <- rep(NA_real_, length(doy))
  pos <- omega0 > 0
  if (any(pos)) {
    h_grid <- seq(0.005, 0.995, length.out = 200)
    a <- sin(lat) * sin(decl[pos])
    b <- cos(lat) * cos(decl[pos])
    o0 <- omega0[pos]
    c_mat <- outer(a, rep(1, 200)) + outer(b, rep(1, 200)) * cos(outer(o0, h_grid))
    c_mat <- pmax(c_mat, 0)
    out[pos] <- rowSums(c_mat^2) / rowSums(c_mat)
  }
  out
}

double_logistic <- function(t, A1, A2, k1, k2, t1, t2, offset) {
  offset + A1 / (1 + exp(-k1 * (t - t1))) + A2 / (1 + exp(-k2 * (t - t2)))
}

load_case_data <- function(site_id, yr) {
  lat <- meta$Latitude[meta$Site == site_id][1]
  raw <- fread(file.path(ROOT, "data", "PAR", "calibration", "normPAR", sprintf("normPAR_%d.csv", yr))) %>%
    as_tibble() %>%
    mutate(Date = as.Date(Date), DOY = yday(Date), Number = as.character(Number)) %>%
    filter(Number == site_id)
  geom <- tibble(DOY = 1:366, cos_theta_eff = effective_cos_sza(lat, 1:366))
  fc <- tibble(Date = seq.Date(min(raw$Date), max(raw$Date), by = "day")) %>%
    mutate(DOY = yday(Date)) %>%
    left_join(raw, by = c("Date", "DOY")) %>%
    left_join(geom, by = "DOY") %>%
    mutate(
      T_PAR = pmin(pmax(PAR_fraction, 0.001), 1.0),
      sza_raw = -cos_theta_eff * log(T_PAR),
      sza_val = ifelse(!is.na(flag_csi_valid) & flag_csi_valid, sza_raw, NA_real_),
      sza_med = zoo::rollapply(sza_val, 5, function(x) if (sum(!is.na(x)) >= 3) median(x, na.rm = TRUE) else NA_real_, fill = NA, align = "center")
    ) %>%
    filter(!is.na(flag_csi_valid) & flag_csi_valid)
  p05 <- filter(par_tr, Site == site_id, Year == yr, spec_id == "sza_05")[1, ]
  p25 <- filter(par_tr, Site == site_id, Year == yr, spec_id == "sza_025")[1, ]
  doy_grid <- 1:365
  fits <- bind_rows(
    tibble(Bound = "Original (k\u2082 \u2265 0.05)", DOY = doy_grid,
           Fitted = double_logistic(doy_grid, p05$A1, p05$A2, p05$k1, p05$k2, p05$t1, p05$t2, p05$offset)),
    tibble(Bound = "Relaxed (k\u2082 \u2265 0.025)", DOY = doy_grid,
           Fitted = double_logistic(doy_grid, p25$A1, p25$A2, p25$k1, p25$k2, p25$t1, p25$t2, p25$offset))
  ) %>%
    mutate(Bound = factor(Bound, levels = c("Original (k\u2082 \u2265 0.05)", "Relaxed (k\u2082 \u2265 0.025)")))
  list(obs = fc, fits = fits, p05 = p05, p25 = p25)
}

build_case_panel <- function(site_id, yr, tag_txt, title_txt, sub_txt, show_y = TRUE) {
  cd <- load_case_data(site_id, yr)
  p05 <- cd$p05; p25 <- cd$p25
  ymax_obs <- max(cd$obs$sza_raw, na.rm = TRUE)
  lbl <- sprintf(
    "k\u2082 \u2265 0.05:  k\u2082=%.3f, EOS=%.1f, QA%d\nk\u2082 \u2265 0.025: k\u2082=%.3f, EOS=%.1f, QA%d",
    p05$k2, p05$PAR_EOS, p05$EOS_QA, p25$k2, p25$PAR_EOS, p25$EOS_QA
  )
  ggplot() +
    geom_hline(yintercept = 0, linetype = "dotted", color = "grey70", linewidth = 0.4) +
    geom_point(data = cd$obs, aes(DOY, sza_raw), color = "grey65", size = 0.9, alpha = 0.5) +
    geom_line(data = drop_na(cd$obs, sza_med), aes(DOY, sza_med), color = "grey45", linewidth = 0.45, alpha = 0.8) +
    geom_vline(xintercept = p05$PAR_EOS, color = "#D97706", linetype = "dashed", linewidth = 0.65) +
    geom_vline(xintercept = p25$PAR_EOS, color = "#1565C0", linetype = "dotted", linewidth = 0.75) +
    geom_line(data = cd$fits, aes(DOY, Fitted, color = Bound, linetype = Bound), linewidth = 0.85) +
    geom_label(
      aes(x = 180, y = ymax_obs * 0.98, label = lbl),
      hjust = 0, vjust = 1, size = 2.75, family = FONT_FAM,
      fill = alpha("white", 0.90), linewidth = 0.2, color = "grey15"
    ) +
    scale_color_manual(
      values = c("Original (k\u2082 \u2265 0.05)" = "#D97706", "Relaxed (k\u2082 \u2265 0.025)" = "#1565C0"),
      name = "SZA fit bound"
    ) +
    scale_linetype_manual(
      values = c("Original (k\u2082 \u2265 0.05)" = "dashed", "Relaxed (k\u2082 \u2265 0.025)" = "solid"),
      name = "SZA fit bound"
    ) +
    scale_x_continuous(breaks = c(60, 140, 220, 300, 360), limits = c(1, 366)) +
    labs(
      tag = tag_txt,
      title = title_txt,
      subtitle = sub_txt,
      x = "Day of year (DOY)",
      y = if (show_y) expression("SZA-adjusted optical depth (" * tau[SZA] * ")") else NULL
    ) +
    theme_supp(11.0)
}

p_C <- build_case_panel(
  "33", 2024L, "(C)",
  "Resolved example: Site 33 (Beech, 2024)",
  "Relaxes from bound (QA1 \u2192 QA2) with stable EOS (\u22120.3 d)",
  show_y = TRUE
)
p_D <- build_case_panel(
  "70", 2025L, "(D)",
  "Problematic example: Site 70 (Oak, 2025)",
  "Remains QA1 (k\u2082 = 0.026); +22.4 d EOS shift & non-asymptotic tail",
  show_y = FALSE
)

top_row <- (p_A | p_B) + plot_layout(widths = c(1.05, 1.0))
bot_row <- (p_C | p_D) + plot_layout(guides = "collect") & theme(legend.position = "bottom")

fig_s3 <- wrap_elements(top_row) / wrap_elements(bot_row) + plot_layout(heights = c(1.0, 1.05))

stem <- "Figure_S3_sza_slope_bound_sensitivity"
ggsave(file.path(OUT_DIR, paste0(stem, ".png")), fig_s3,
       width = 12.6, height = 9.4, dpi = 300, device = ragg::agg_png, bg = "white")
ggsave(file.path(OUT_DIR, paste0(stem, ".pdf")), fig_s3,
       width = 12.6, height = 9.4, device = cairo_pdf, bg = "white")
message("Saved Figure S3 PNG and PDF successfully.")
