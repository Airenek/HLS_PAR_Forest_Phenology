# ==============================================================================
# Step 4: Generate 6 Diagnostic Figures (300 dpi PNG only) for EVI Amplitude
#         Reference Definition Assessment (V0-V5)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(patchwork)
  library(showtext)
  library(sysfonts)
  library(ragg)
})

resolve_assessment_dirs <- function() {
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  cand_wd <- file.path(wd, "diagnostics", "evi_amplitude_reference_assessment")
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) return(list(wf_root = wd, assess_dir = cand_wd))
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    sp <- normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = FALSE)
    assess_dir <- dirname(dirname(sp))
    wf_root <- dirname(dirname(assess_dir))
    if (file.exists(file.path(wf_root, "data", "analysis", "qa2_records.csv"))) {
      return(list(wf_root = wf_root, assess_dir = assess_dir))
    }
  }
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  cand <- file.path(wd, "diagnostics", "evi_amplitude_reference_assessment")
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) {
    return(list(wf_root = wd, assess_dir = cand))
  }
  stop("Cannot resolve publication_workflow root.")
}

DIRS <- resolve_assessment_dirs()
WF_ROOT    <- DIRS$wf_root
ASSESS_DIR <- DIRS$assess_dir
DATA_OUT   <- file.path(ASSESS_DIR, "data")
TAB_OUT    <- file.path(ASSESS_DIR, "tables")
FIG_OUT    <- file.path(ASSESS_DIR, "figures")
dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)

# Register Bitter font identically to scripts/manuscript_figures/main/common_main.R
reg_font <- tryCatch(systemfonts::match_fonts("Bitter")$path, error = function(e) "")
bld_font <- tryCatch(systemfonts::match_fonts("Bitter", weight = "bold")$path, error = function(e) reg_font)
itl_font <- tryCatch(systemfonts::match_fonts("Bitter", italic = TRUE)$path, error = function(e) reg_font)
PLOT_FONT <- if (nzchar(reg_font) && file.exists(reg_font)) {
  sysfonts::font_add("Bitter", regular = reg_font, bold = bld_font, italic = itl_font)
  showtext::showtext_auto()
  showtext::showtext_opts(dpi = 300)
  "Bitter"
} else {
  "sans"
}

GRP_COLS <- c("All sites" = "#334155", "Beech" = "#007C91", "Oak" = "#D89000")
SP_COLS  <- c("Beech" = "#007C91", "Oak" = "#D89000")
VAR_COLS <- c(
  "V0" = "#1E293B",
  "V1" = "#2563EB",
  "V2" = "#0D9488",
  "V3" = "#C0392B",
  "V4" = "#9333EA",
  "V5" = "#D97706"
)
VAR_SHORT <- c(
  "V0" = "V0\n(Primary)",
  "V1" = "V1\n(Spr.plat)",
  "V2" = "V2\n(Spr.win)",
  "V3" = "V3\n(Spr.amp)",
  "V4" = "V4\n(Extrema)",
  "V5" = "V5\n(q90 plat)"
)
VAR_CODES <- c("V0", "V1", "V2", "V3", "V4", "V5")
VAR_KEY_SUB <- "Variants: V0 = Primary (sep. P/B) | V1 = Common spring plateau | V2 = Common spring winter | V3 = Common spring amp. | V4 = Annual extrema | V5 = Summer q90 plateau"

theme_diag <- function(base_size = 10.5) {
  theme_classic(base_size = base_size, base_family = PLOT_FONT) +
    theme(
      panel.grid.major = element_line(color = "grey88", linetype = "dashed", linewidth = 0.25),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = base_size - 0.5),
      legend.text = element_text(size = base_size - 1.0),
      plot.title = element_text(size = base_size + 0.5, face = "bold", color = "grey15", hjust = 0, margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 1.5, color = "grey38", margin = margin(b = 5)),
      axis.title = element_text(size = base_size - 0.5, color = "grey15"),
      axis.text = element_text(size = base_size - 1.5, color = "grey20"),
      strip.background = element_rect(fill = "#F8FAFC", color = "grey80", linewidth = 0.35),
      strip.text = element_text(face = "bold", size = base_size - 0.8, color = "grey15"),
      plot.margin = margin(7, 9, 7, 7)
    )
}

save_png <- function(plot_obj, filename, width_in, height_in, dpi = 300) {
  p <- file.path(FIG_OUT, filename)
  showtext::showtext_opts(dpi = dpi)
  ggsave(p, plot = plot_obj, width = width_in, height = height_in, dpi = dpi,
         device = ragg::agg_png, bg = "white")
  message(sprintf("Saved %s (%.1f x %.1f in)", filename, width_in, height_in))
}

# Load summary tables
corr_tbl <- fread(file.path(TAB_OUT, "correspondence_summary_all_samples.csv")) %>% as_tibble()
cont_tbl <- fread(file.path(TAB_OUT, "paired_bootstrap_contrasts_vs_v0.csv")) %>% as_tibble()
qa_tbl   <- fread(file.path(TAB_OUT, "qa_retention_summary.csv")) %>% as_tibble()
sh_tbl   <- fread(file.path(TAB_OUT, "phenodate_shifts_vs_v0.csv")) %>% as_tibble()
rv_tbl   <- fread(file.path(TAB_OUT, "reference_variability_and_year_anomalies.csv")) %>% as_tibble()
ya_tbl   <- fread(file.path(TAB_OUT, "year_anomalies_by_year.csv")) %>% as_tibble()
gp_tbl   <- fread(file.path(TAB_OUT, "ground_positioning_summary.csv")) %>% as_tibble()
lf_tbl   <- fread(file.path(TAB_OUT, "ground_leaf_fall_interval_summary.csv")) %>% as_tibble()
ga_tbl   <- fread(file.path(TAB_OUT, "ground_anomaly_correspondence_summary.csv")) %>% as_tibble()

cal_raw  <- fread(file.path(DATA_OUT, "calibration_site_year_all_variants.csv")) %>%
  as_tibble() %>% mutate(Site = as.character(Site)) %>% filter(!is.na(par_doy), Species %in% c("BE", "OK"))

recode_sp <- function(x) {
  factor(recode(x, "All" = "All sites", "BE" = "Beech", "OK" = "Oak"),
         levels = c("All sites", "Beech", "Oak"))
}

# ==============================================================================
# FIGURE 1: Pooled, Between-site, Within-site & Year-controlled r + Paired dr
# ==============================================================================
d_r <- corr_tbl %>%
  filter(sample_mode == "common_all_qa2") %>%
  mutate(
    sp_lbl = recode_sp(species),
    level_lbl = factor(
      recode(level, "pooled" = "Pooled r", "between" = "Between-site r",
             "within" = "Within-site r", "within_year" = "Year-controlled r"),
      levels = c("Pooled r", "Between-site r", "Within-site r", "Year-controlled r")
    ),
    season_lbl = factor(if_else(phase == "SOS", "Spring (SOS, n = 76)", "Autumn (EOS, n = 60)"),
                        levels = c("Spring (SOS, n = 76)", "Autumn (EOS, n = 60)")),
    variant = factor(variant, levels = names(VAR_SHORT))
  )

p1_top <- ggplot(
  filter(d_r, phase == "SOS"),
  aes(x = variant, y = r, color = sp_lbl, group = sp_lbl)
) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey55", linewidth = 0.4) +
  geom_errorbar(aes(ymin = r_lo, ymax = r_hi), position = position_dodge(0.45), width = 0.18, linewidth = 0.48) +
  geom_point(position = position_dodge(0.45), size = 2.2) +
  facet_wrap(~level_lbl, nrow = 1) +
  scale_color_manual(values = GRP_COLS, guide = "none") +
  scale_x_discrete(labels = VAR_CODES) +
  coord_cartesian(ylim = c(-0.15, 1.04)) +
  labs(title = "A) Spring (SOS) Pearson correlations on common joint-QA2 sample (n = 76, 30 sites)",
       subtitle = VAR_KEY_SUB, x = NULL, y = "Pearson r (95% CI)") +
  theme_diag(9.8) +
  theme(axis.text.x = element_text(size = 8.5, face = "bold"))

p1_mid <- ggplot(
  filter(d_r, phase == "EOS"),
  aes(x = variant, y = r, color = sp_lbl, group = sp_lbl)
) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey55", linewidth = 0.4) +
  geom_errorbar(aes(ymin = r_lo, ymax = r_hi), position = position_dodge(0.45), width = 0.18, linewidth = 0.48) +
  geom_point(position = position_dodge(0.45), size = 2.2) +
  facet_wrap(~level_lbl, nrow = 1) +
  scale_color_manual(values = GRP_COLS, guide = "none") +
  scale_x_discrete(labels = VAR_CODES) +
  coord_cartesian(ylim = c(-0.35, 1.04)) +
  labs(title = "B) Autumn (EOS) Pearson correlations on common joint-QA2 sample (n = 60, 29 sites; within n = 56, 25 sites)", x = NULL, y = "Pearson r (95% CI)") +
  theme_diag(9.8) +
  theme(axis.text.x = element_text(size = 8.5, face = "bold"))

d_dr <- cont_tbl %>%
  filter(sample_mode == "common_all_qa2", phase == "EOS",
         metric %in% c("pooled_r", "between_r", "within_r", "within_year_r")) %>%
  mutate(
    sp_lbl = recode_sp(species),
    level_lbl = factor(
      recode(metric, "pooled_r" = "Pooled r", "between_r" = "Between-site r",
             "within_r" = "Within-site r", "within_year_r" = "Year-controlled r"),
      levels = c("Pooled r", "Between-site r", "Within-site r", "Year-controlled r")
    ),
    variant = factor(variant, levels = c("V1", "V2", "V3", "V4", "V5")),
    sig_shape = if_else(ci_excludes_zero, "95% CI excludes 0", "95% CI includes 0")
  )

p1_bot <- ggplot(
  d_dr,
  aes(x = variant, y = diff_alt_minus_v0, color = sp_lbl, shape = sig_shape)
) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.5) +
  geom_errorbar(aes(ymin = diff_ci_lo, ymax = diff_ci_hi), position = position_dodge(0.5), width = 0.2, linewidth = 0.5) +
  geom_point(position = position_dodge(0.5), size = 2.4, fill = "white", stroke = 0.85) +
  facet_wrap(~level_lbl, nrow = 1) +
  scale_color_manual(values = GRP_COLS, name = "Group") +
  scale_shape_manual(values = c("95% CI excludes 0" = 16, "95% CI includes 0" = 21), name = "Paired contrast") +
  scale_x_discrete(labels = VAR_CODES[-1]) +
  coord_cartesian(ylim = c(-0.92, 0.78)) +
  labs(title = "C) Autumn (EOS) paired differences relative to V0 (Vk \u2212 V0, 95% paired site-cluster bootstrap CI)",
       x = "Amplitude-reference variant", y = "\u0394r (variant \u2212 V0)") +
  theme_diag(9.8) +
  theme(axis.text.x = element_text(size = 8.5, face = "bold"))

fig1 <- (p1_top / p1_mid / p1_bot) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_png(fig1, "fig1_correlations_across_variants.png", width_in = 13.2, height_in = 9.8)

# ==============================================================================
# FIGURE 2: Mean PAR - EVI Timing Difference, Unadjusted RMSE, and QA2 Retention
# ==============================================================================
d_p <- corr_tbl %>%
  filter(sample_mode == "common_all_qa2", level == "pooled") %>%
  mutate(
    sp_lbl = recode_sp(species),
    season_lbl = factor(if_else(phase == "SOS", "Spring (SOS)", "Autumn (EOS)"), levels = c("Spring (SOS)", "Autumn (EOS)")),
    variant = factor(variant, levels = names(VAR_SHORT))
  )

p2_gap <- ggplot(d_p, aes(x = variant, y = mean_PAR_minus_EVI, color = sp_lbl, group = sp_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.45) +
  geom_errorbar(aes(ymin = gap_lo, ymax = gap_hi), position = position_dodge(0.45), width = 0.18, linewidth = 0.5) +
  geom_point(position = position_dodge(0.45), size = 2.4) +
  facet_wrap(~season_lbl, scales = "free_y") +
  scale_color_manual(values = GRP_COLS, name = "Group") +
  scale_x_discrete(labels = VAR_SHORT) +
  labs(title = "A) Mean PAR \u2212 EVI timing difference (common joint-QA2 sample)", x = NULL, y = "Mean PAR \u2212 EVI (days)") +
  theme_diag(10) +
  theme(axis.text.x = element_text(size = 8.2, lineheight = 0.9))

p2_rmse <- ggplot(d_p, aes(x = variant, y = unadj_RMSE, color = sp_lbl, group = sp_lbl)) +
  geom_errorbar(aes(ymin = rmse_lo, ymax = rmse_hi), position = position_dodge(0.45), width = 0.18, linewidth = 0.5) +
  geom_point(position = position_dodge(0.45), size = 2.4) +
  facet_wrap(~season_lbl, scales = "free_y") +
  scale_color_manual(values = GRP_COLS, guide = "none") +
  scale_x_discrete(labels = VAR_SHORT) +
  labs(title = "B) Unadjusted EVI RMSE relative to PAR (days, common joint-QA2 sample)", x = NULL, y = "RMSE vs. PAR (days)") +
  theme_diag(10) +
  theme(axis.text.x = element_text(size = 8.2, lineheight = 0.9))

d_qa <- qa_tbl %>%
  mutate(
    sp_lbl = recode_sp(species),
    season_lbl = factor(if_else(phase == "SOS", "Spring (SOS)", "Autumn (EOS)"), levels = c("Spring (SOS)", "Autumn (EOS)")),
    variant = factor(variant, levels = names(VAR_SHORT))
  )

p2_qa <- ggplot(d_qa, aes(x = variant, y = joint_qa2_pct, fill = sp_lbl)) +
  geom_col(position = position_dodge(0.80), width = 0.72, alpha = 0.9) +
  geom_text(
    aes(label = sprintf("%d", joint_qa2)),
    position = position_dodge(0.80), vjust = -0.35, size = 2.5, family = PLOT_FONT, fontface = "bold"
  ) +
  geom_text(
    aes(y = 14, label = sprintf("%.0f%%", joint_qa2_pct)),
    position = position_dodge(0.80), size = 2.15, family = PLOT_FONT, color = "white", fontface = "bold"
  ) +
  facet_wrap(~season_lbl) +
  scale_fill_manual(values = GRP_COLS, guide = "none") +
  scale_x_discrete(labels = VAR_SHORT) +
  coord_cartesian(ylim = c(0, 108)) +
  labs(title = "C) Joint EVI\u2013PAR QA2 retention (count above bar; % of eligible BE/OK paired site-years inside bar)",
       x = "Amplitude-reference variant", y = "Joint QA2 (%)") +
  theme_diag(10) +
  theme(axis.text.x = element_text(size = 8.2, lineheight = 0.9))

fig2 <- (p2_gap / p2_rmse / p2_qa) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_png(fig2, "fig2_timing_rmse_and_qa2.png", width_in = 12.6, height_in = 9.4)

# ==============================================================================
# FIGURE 3: Distributions of SOS and EOS Shifts Relative to V0
# ==============================================================================
cal_w <- cal_raw %>%
  select(Site, Year, Species, phase, variant, evi_doy, joint_qa2) %>%
  pivot_wider(names_from = variant, values_from = c(evi_doy, joint_qa2), names_sep = "_")

d_sh <- map_dfr(c("V1", "V2", "V3", "V4", "V5"), function(v) {
  qcol <- paste0("joint_qa2_", v)
  ecol <- paste0("evi_doy_", v)
  cal_w %>%
    filter(joint_qa2_V0, .data[[qcol]]) %>%
    transmute(
      Site, Year,
      species = factor(recode(Species, "BE" = "Beech", "OK" = "Oak"), levels = c("Beech", "Oak")),
      phase = factor(if_else(phase == "SOS", "A) Spring SOS shifts (Vk \u2212 V0)", "B) Autumn EOS shifts (Vk \u2212 V0)"),
                     levels = c("A) Spring SOS shifts (Vk \u2212 V0)", "B) Autumn EOS shifts (Vk \u2212 V0)")),
      variant = factor(v, levels = c("V1", "V2", "V3", "V4", "V5")),
      shift = .data[[ecol]] - evi_doy_V0
    )
})

sh_med <- d_sh %>%
  group_by(phase, species, variant) %>%
  summarise(med = median(shift), .groups = "drop") %>%
  mutate(y_lab = if_else(str_starts(as.character(phase), "A"), 2.9, 22.8))

fig3 <- ggplot(d_sh, aes(x = variant, y = shift, fill = species, color = species)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.5) +
  geom_boxplot(position = position_dodge(0.76), width = 0.62, alpha = 0.22, outlier.shape = NA, linewidth = 0.5) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.76), size = 1.55, alpha = 0.65) +
  geom_text(
    data = sh_med,
    aes(x = variant, y = y_lab, label = sprintf("%+.1f", med), group = species),
    position = position_dodge(0.76), size = 2.75, family = PLOT_FONT, fontface = "bold", show.legend = FALSE
  ) +
  facet_wrap(~phase, scales = "free_y") +
  scale_color_manual(values = SP_COLS, name = "Species") +
  scale_fill_manual(values = SP_COLS, name = "Species") +
  scale_x_discrete(labels = VAR_SHORT[-1]) +
  labs(subtitle = "Values at top show median phenodate shift relative to V0 (days)",
       x = "Amplitude-reference variant", y = "Phenodate shift relative to V0 (days)") +
  theme_diag(10.5)
save_png(fig3, "fig3_phenodate_shifts_vs_v0.png", width_in = 12.0, height_in = 6.0)

# ==============================================================================
# FIGURE 4: Reference-Level Variability & Beech 2023-2025 Year Anomalies
# ==============================================================================
d_rv1 <- rv_tbl %>%
  filter(sample_mode == "common_all_qa2", phase == "EOS", species %in% c("BE", "OK"),
         variable %in% c("b_spring", "b_autumn", "b_ann_min", "p_spring", "p_autumn", "p_q90_summer", "p_ann_max")) %>%
  mutate(
    species = factor(recode(species, "BE" = "Beech", "OK" = "Oak"), levels = c("Beech", "Oak")),
    var_lbl = factor(
      recode(variable,
             "b_spring" = "Win. spring (B_sp)", "b_autumn" = "Win. autumn (B_au)", "b_ann_min" = "Ann. min",
             "p_spring" = "Plat. spring (P_sp)", "p_autumn" = "Plat. autumn (P_au)",
             "p_q90_summer" = "Plat. q90", "p_ann_max" = "Ann. max"),
      levels = c("Win. spring (B_sp)", "Win. autumn (B_au)", "Ann. min",
                 "Plat. spring (P_sp)", "Plat. autumn (P_au)", "Plat. q90", "Ann. max")
    )
  )

p4_a <- ggplot(d_rv1, aes(x = var_lbl, y = within_site_sd, fill = species)) +
  geom_col(position = position_dodge(0.75), width = 0.68, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.3f", within_site_sd)), position = position_dodge(0.75),
            vjust = -0.3, size = 2.6, family = PLOT_FONT) +
  scale_fill_manual(values = SP_COLS, name = "Species") +
  coord_cartesian(ylim = c(0, 0.041)) +
  labs(title = "A) Within-site interannual SD of EOS reference levels", x = NULL, y = "Within-site SD (EVI units)") +
  theme_diag(9.8) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 8.4))

d_rv2 <- rv_tbl %>%
  filter(sample_mode == "common_all_qa2", phase == "EOS", species %in% c("BE", "OK"),
         str_starts(variable, "threshold_")) %>%
  mutate(
    species = factor(recode(species, "BE" = "Beech", "OK" = "Oak"), levels = c("Beech", "Oak")),
    variant = factor(str_remove(variable, "threshold_"), levels = names(VAR_SHORT))
  )

p4_b <- ggplot(d_rv2, aes(x = variant, y = within_site_sd, fill = species)) +
  geom_col(position = position_dodge(0.75), width = 0.68, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.3f", within_site_sd)), position = position_dodge(0.75),
            vjust = -0.3, size = 2.6, family = PLOT_FONT) +
  scale_fill_manual(values = SP_COLS, name = "Species") +
  scale_x_discrete(labels = VAR_SHORT) +
  coord_cartesian(ylim = c(0, 0.027)) +
  labs(title = "B) Within-site interannual SD of resulting EOS 50% threshold", x = NULL, y = "Within-site SD (EVI units)") +
  theme_diag(9.8) +
  theme(axis.text.x = element_text(size = 8.2, lineheight = 0.9))

d_ya_ref <- ya_tbl %>%
  filter(sample_mode == "common_all_qa2", phase == "EOS", species == "BE",
         variable %in% c("b_spring", "b_autumn", "p_spring", "p_autumn", "p_q90_summer")) %>%
  mutate(
    var_lbl = factor(
      recode(variable, "b_spring" = "Win. spring", "b_autumn" = "Win. autumn",
             "p_spring" = "Plat. spring", "p_autumn" = "Plat. autumn", "p_q90_summer" = "Plat. q90"),
      levels = c("Win. spring", "Win. autumn", "Plat. spring", "Plat. autumn", "Plat. q90")
    )
  )

p4_c <- ggplot(d_ya_ref, aes(x = factor(Year), y = mean_anom, color = var_lbl, group = var_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.45) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.5) +
  scale_color_manual(
    values = c("Win. spring" = "#0D9488", "Win. autumn" = "#1E293B",
               "Plat. spring" = "#2563EB", "Plat. autumn" = "#C0392B", "Plat. q90" = "#D97706"),
    name = "Reference level"
  ) +
  labs(title = "C) Beech EOS mean year anomalies in reference EVI levels", x = "Year", y = "Site-centered anomaly (EVI)") +
  theme_diag(9.8)

d_ya_doy <- ya_tbl %>%
  filter(sample_mode == "common_all_qa2", phase == "EOS", species == "BE",
         variable %in% c("evi_doy_V0", "evi_doy_V1", "evi_doy_V2", "evi_doy_V3", "evi_doy_V5", "par_doy")) %>%
  mutate(
    var_lbl = factor(
      recode(variable,
             "evi_doy_V0" = "V0 (Primary)", "evi_doy_V1" = "V1 (Spr.plat)",
             "evi_doy_V2" = "V2 (Spr.win)", "evi_doy_V3" = "V3 (Spr.amp)",
             "evi_doy_V5" = "V5 (q90 plat)", "par_doy" = "PAR EOS"),
      levels = c("PAR EOS", "V0 (Primary)", "V1 (Spr.plat)", "V2 (Spr.win)", "V3 (Spr.amp)", "V5 (q90 plat)")
    )
  )

p4_d <- ggplot(d_ya_doy, aes(x = factor(Year), y = mean_anom, color = var_lbl, linetype = var_lbl, group = var_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.45) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.5) +
  scale_color_manual(
    values = c("PAR EOS" = "black", "V0 (Primary)" = "#1E293B", "V1 (Spr.plat)" = "#2563EB",
               "V2 (Spr.win)" = "#0D9488", "V3 (Spr.amp)" = "#C0392B", "V5 (q90 plat)" = "#D97706"),
    name = "Phenodate series"
  ) +
  scale_linetype_manual(
    values = c("PAR EOS" = "solid", "V0 (Primary)" = "dashed", "V1 (Spr.plat)" = "dotted",
               "V2 (Spr.win)" = "solid", "V3 (Spr.amp)" = "dotdash", "V5 (q90 plat)" = "twodash"),
    name = "Phenodate series"
  ) +
  labs(title = "D) Resulting Beech EOS year anomalies vs. PAR EOS", x = "Year", y = "Site-centered anomaly (days)") +
  theme_diag(9.8)

fig4 <- ((p4_a | p4_b) / (p4_c | p4_d)) +
  plot_layout(guides = "keep")
save_png(fig4, "fig4_reference_threshold_variability.png", width_in = 13.0, height_in = 8.4)

# ==============================================================================
# FIGURE 5: Representative Site-Year EVI Trajectories & Alternative Thresholds
# ==============================================================================
fits_cal <- fread(file.path(WF_ROOT, "data", "EVI", "calibration", "phenology", "evi_whittaker_fits.csv")) %>%
  as_tibble() %>% mutate(Site = as.character(Site))
obs_cal <- fread(file.path(WF_ROOT, "data", "EVI", "calibration", "processed", "EVI_unsmoothed_filtered_all_years.csv")) %>%
  as_tibble() %>% mutate(Site = as.character(Site)) %>% filter(flag_final_keep == TRUE)

eos_cases <- cal_raw %>%
  filter(phase == "EOS") %>%
  select(Site, Year, Species, elevation, par_doy, flag_winter_floor_applied, summer_plateau_drop, variant, evi_doy, threshold, joint_qa2) %>%
  pivot_wider(names_from = variant, values_from = c(evi_doy, threshold, joint_qa2), names_sep = "_") %>%
  mutate(
    abs_v1_v0 = abs(evi_doy_V1 - evi_doy_V0),
    abs_v2_v0 = abs(evi_doy_V2 - evi_doy_V0),
    abs_v4_v0 = abs(evi_doy_V4 - evi_doy_V0),
    all_qa2 = joint_qa2_V0 & joint_qa2_V1 & joint_qa2_V2 & joint_qa2_V3 & joint_qa2_V4 & joint_qa2_V5
  )

# Programmatically pick 6 distinct illustrative site-years
c1 <- eos_cases %>% filter(Species == "BE", all_qa2, !flag_winter_floor_applied) %>% slice_min(abs_v1_v0 + abs_v2_v0, n = 1, with_ties = FALSE) %>%
  mutate(case_title = sprintf("Typical Beech (Site %s, %d)", Site, Year))
c2 <- eos_cases %>% filter(Species == "OK", all_qa2, !flag_winter_floor_applied) %>% slice_min(abs_v1_v0 + abs_v2_v0, n = 1, with_ties = FALSE) %>%
  mutate(case_title = sprintf("Typical Oak (Site %s, %d)", Site, Year))
c3 <- eos_cases %>% filter(Species == "BE", Year == 2024, all_qa2) %>% slice_max(abs_v1_v0 + abs_v2_v0, n = 1, with_ties = FALSE) %>%
  mutate(case_title = sprintf("Beech 2024 early decline (Site %s, %d)", Site, Year))
c4 <- eos_cases %>% filter(all_qa2) %>% slice_max(abs_v1_v0, n = 1, with_ties = FALSE) %>%
  mutate(case_title = sprintf("Strong upper-plateau drop (Site %s, %d)", Site, Year))
c5 <- eos_cases %>% filter(flag_winter_floor_applied == TRUE, joint_qa2_V0, joint_qa2_V2) %>% slice_max(abs_v2_v0, n = 1, with_ties = FALSE) %>%
  mutate(case_title = sprintf("Winter-floor clamp active (Site %s, %d)", Site, Year))
c6 <- eos_cases %>% filter(!paste(Site, Year) %in% c(paste(c1$Site, c1$Year), paste(c3$Site, c3$Year), paste(c4$Site, c4$Year), paste(c5$Site, c5$Year))) %>%
  filter(all_qa2) %>% slice_max(abs_v4_v0, n = 1, with_ties = FALSE) %>%
  mutate(case_title = sprintf("V4 annual-extrema shift (Site %s, %d)", Site, Year))

picked <- bind_rows(c1, c2, c3, c4, c5, c6)

plot_traj_panel <- function(row_df) {
  s <- row_df$Site; yr <- row_df$Year
  f_df <- fits_cal %>% filter(Site == s, Year == yr, between(DOY_cont, 1, 366))
  o_df <- obs_cal %>% filter(Site == s, Year == yr, between(DOY_cont, 1, 366))

  th_df <- tibble(
    variant = factor(c("V0", "V1", "V2", "V3", "V4", "V5"), levels = names(VAR_COLS)),
    th = c(row_df$threshold_V0, row_df$threshold_V1, row_df$threshold_V2,
           row_df$threshold_V3, row_df$threshold_V4, row_df$threshold_V5),
    eos = c(row_df$evi_doy_V0, row_df$evi_doy_V1, row_df$evi_doy_V2,
            row_df$evi_doy_V3, row_df$evi_doy_V4, row_df$evi_doy_V5)
  )

  ggplot() +
    annotate("rect", xmin = 145, xmax = 195, ymin = -Inf, ymax = Inf, fill = "#EFF6FF", alpha = 0.75) +
    annotate("rect", xmin = 200, xmax = 230, ymin = -Inf, ymax = Inf, fill = "#FEF2F2", alpha = 0.75) +
    geom_vline(xintercept = row_df$par_doy, linetype = "solid", color = "black", linewidth = 0.65) +
    geom_segment(
      data = th_df,
      aes(x = 225, xend = eos, y = th, yend = th, color = variant),
      linetype = "dashed", linewidth = 0.45, alpha = 0.85
    ) +
    geom_point(data = o_df, aes(x = DOY_cont, y = mean_EVI), color = "grey45", size = 1.1, alpha = 0.75) +
    geom_line(data = f_df, aes(x = DOY_cont, y = fitted), color = "grey15", linewidth = 0.7) +
    geom_point(data = th_df, aes(x = eos, y = th, color = variant), size = 2.4) +
    scale_color_manual(values = VAR_COLS, name = "Variant EOS") +
    coord_cartesian(xlim = c(100, 355), ylim = c(0.10, 0.92)) +
    labs(
      title = row_df$case_title,
      subtitle = sprintf("EOS: V0=%.1f | V1=%.1f | V2=%.1f | V3=%.1f | V4=%.1f | V5=%.1f | PAR=%.1f",
                         row_df$evi_doy_V0, row_df$evi_doy_V1, row_df$evi_doy_V2,
                         row_df$evi_doy_V3, row_df$evi_doy_V4, row_df$evi_doy_V5, row_df$par_doy),
      x = "DOY", y = "HLS EVI"
    ) +
    theme_diag(9.2) +
    theme(plot.subtitle = element_text(size = 7.4))
}

traj_plots <- lapply(seq_len(nrow(picked)), function(i) plot_traj_panel(picked[i, ]))
fig5 <- wrap_plots(traj_plots, ncol = 3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_png(fig5, "fig5_representative_evi_trajectories.png", width_in = 14.0, height_in = 8.6)

# ==============================================================================
# FIGURE 6: Independent CHMI Ground-Phenology Comparison (common_qa1, 2017-2025)
# ==============================================================================
d_gp_sp <- gp_tbl %>%
  filter(sample_mode == "common_qa1", phase == "SOS", Ground_phase == "PL50") %>%
  mutate(variant = factor(variant, levels = names(VAR_SHORT)),
         species = factor(species, levels = c("Beech", "Oak")))

p6_a <- ggplot(d_gp_sp, aes(x = variant, y = mean_EVI_minus_ground, color = species, group = species)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.45) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.4), width = 0.16, linewidth = 0.5) +
  geom_point(position = position_dodge(0.4), size = 2.4, shape = 21, fill = "white", stroke = 0.9) +
  scale_color_manual(values = SP_COLS, name = "Species") +
  scale_x_discrete(labels = VAR_SHORT) +
  labs(title = "A) Spring ground offset at LU\u2085\u2080 (common QA \u2265 1)", x = NULL, y = "EVI \u2212 LU\u2085\u2080 (days)") +
  theme_diag(9.8) +
  theme(axis.text.x = element_text(size = 8.0, lineheight = 0.9))

d_gp_au <- gp_tbl %>%
  filter(sample_mode == "common_qa1", phase == "EOS", Ground_phase %in% c("ZL100", "OL10", "LF50_midpoint")) %>%
  mutate(
    variant = factor(variant, levels = names(VAR_SHORT)),
    species = factor(species, levels = c("Beech", "Oak")),
    gp_lbl = factor(recode(Ground_phase, "ZL100" = "LC\u2081\u2080\u2080", "OL10" = "LF\u2081\u2080", "LF50_midpoint" = "LF\u2085\u2080*"),
                    levels = c("LC\u2081\u2080\u2080", "LF\u2081\u2080", "LF\u2085\u2080*"))
  )

p6_b <- ggplot(d_gp_au, aes(x = variant, y = mean_EVI_minus_ground, color = species, shape = gp_lbl, group = interaction(species, gp_lbl))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.45) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.6), width = 0.14, linewidth = 0.45) +
  geom_point(position = position_dodge(0.6), size = 2.2, fill = "white", stroke = 0.85) +
  scale_color_manual(values = SP_COLS, name = "Species") +
  scale_shape_manual(values = c("LC\u2081\u2080\u2080" = 22, "LF\u2081\u2080" = 21, "LF\u2085\u2080*" = 17), name = "Ground phase") +
  scale_x_discrete(labels = VAR_SHORT) +
  labs(title = "B) Autumn ground offset relative to LC\u2081\u2080\u2080, LF\u2081\u2080, and LF\u2085\u2080*", x = NULL, y = "EVI \u2212 ground (days)") +
  theme_diag(9.8) +
  theme(axis.text.x = element_text(size = 8.0, lineheight = 0.9))

d_lf <- lf_tbl %>%
  filter(sample_mode == "common_qa1") %>%
  mutate(
    variant = factor(variant, levels = names(VAR_SHORT)),
    species = factor(species, levels = c("Beech", "Oak")),
    position = factor(position, levels = c("Before", "Within", "After"))
  )

p6_c <- ggplot(d_lf, aes(x = variant, y = percent, fill = position)) +
  geom_col(position = "stack", width = 0.72) +
  geom_text(
    aes(label = if_else(percent >= 8, sprintf("%.0f%%", percent), "")),
    position = position_stack(vjust = 0.5), size = 2.7, family = PLOT_FONT, color = "white", fontface = "bold"
  ) +
  facet_wrap(~species) +
  scale_fill_manual(
    values = c("Before" = "#CBD5E1", "Within" = "#007C91", "After" = "#334155"),
    labels = c("Before" = "Before LF\u2081\u2080", "Within" = "Within LF\u2081\u2080\u2013LF\u2081\u2080\u2080", "After" = "After LF\u2081\u2080\u2080"),
    name = "Leaf-fall placement"
  ) +
  scale_x_discrete(labels = VAR_CODES) +
  labs(title = "C) Autumn EVI placement relative to observed leaf-fall interval", x = "Amplitude-reference variant", y = "Share of site-years (%)") +
  theme_diag(9.8) +
  theme(axis.text.x = element_text(size = 8.6, face = "bold"))

d_ga <- ga_tbl %>%
  filter(sample_mode == "common_qa1") %>%
  mutate(
    variant = factor(variant, levels = names(VAR_SHORT)),
    sp_lbl = factor(recode(species, "All" = "All sites"), levels = c("All sites", "Beech", "Oak")),
    season_lbl = factor(if_else(phase == "SOS", "Spring: EVI vs. LU\u2085\u2080", "Autumn: EVI vs. LF\u2085\u2080*"),
                        levels = c("Spring: EVI vs. LU\u2085\u2080", "Autumn: EVI vs. LF\u2085\u2080*"))
  )

p6_d <- ggplot(d_ga, aes(x = variant, y = within_r, color = sp_lbl, group = sp_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.45) +
  geom_errorbar(aes(ymin = r_lo, ymax = r_hi), position = position_dodge(0.48), width = 0.18, linewidth = 0.48) +
  geom_point(position = position_dodge(0.48), size = 2.3) +
  facet_wrap(~season_lbl) +
  scale_color_manual(values = GRP_COLS, name = "Group") +
  scale_x_discrete(labels = VAR_CODES) +
  labs(title = "D) Within-coordinate interannual anomaly r vs. ground targets",
       subtitle = "Variant codes V0\u2013V5 match panels A and B", x = "Amplitude-reference variant", y = "Within-coordinate Pearson r (95% CI)") +
  theme_diag(9.8) +
  theme(axis.text.x = element_text(size = 8.6, face = "bold"))

fig6 <- ((p6_a | p6_b) / (p6_c | p6_d)) +
  plot_layout(guides = "keep")
save_png(fig6, "fig6_independent_ground_comparison.png", width_in = 13.2, height_in = 8.8)

message("Step 4 completed successfully.")
