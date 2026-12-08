# ==============================================================================
# Figure 6: Ecological Positioning of Base EVI Phenodates Relative to Ground
#           Phenophases (Spring & Autumn, 2017-2025, EVI QA >= 1)
#
# Layout (2 x 2, purely ecological / interpretive — Base EVI only):
#   A) Spring phenophase progression (mean Base EVI - ground, 95% cluster CI)
#   B) Autumn phenophase progression (mean Base EVI - ground, 95% cluster CI)
#   C) Spring ecological positioning (100% stacked individual site-year intervals)
#   D) Autumn ecological positioning (Leaf coloration & Leaf fall separate stacks)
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

ROOT_DIR <- resolve_workflow_root()
DIAG_DIR <- file.path(ROOT_DIR, "diagnostics", "figure_6_ecological_positioning")
dir.create(DIAG_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Load frozen independent ground positioning records (2017-2025, EVI QA >= 1)
# ------------------------------------------------------------------------------
raw_gp_path <- file.path(ROOT_DIR, "data", "analysis", "ground_positioning_records.csv")
spring_phases <- c("RA", "PL10", "PL50", "PL100", "LX")
spring_xs     <- c(1.0, 2.0, 3.0, 4.0, 5.0)
spring_labels <- c("BB", "LU\u2081\u2080", "LU\u2085\u2080", "LU\u2081\u2080\u2080", "FL")
spring_ascii  <- c("BB", "LU10", "LU50", "LU100", "FL")
autumn_phases <- c("ZL10", "ZL100", "OL10", "LF50_midpoint", "OL100")
autumn_xs     <- c(1.0, 2.0, 3.5, 4.5, 5.5)
autumn_labels <- c("LC\u2081\u2080", "LC\u2081\u2080\u2080", "LF\u2081\u2080", "LF\u2085\u2080*", "LF\u2081\u2080\u2080")
autumn_ascii  <- c("LC10", "LC100", "LF10", "LF50*", "LF100")
sp_levels <- c("Before BB", "BB\u2013LU\u2081\u2080", "LU\u2081\u2080\u2013LU\u2085\u2080", "LU\u2085\u2080\u2013LU\u2081\u2080\u2080", "LU\u2081\u2080\u2080\u2013FL", "After FL")
sp_ascii  <- c("Before BB", "BB-LU10", "LU10-LU50", "LU50-LU100", "LU100-FL", "After FL")
lc_levels <- c("Before LC\u2081\u2080", "LC\u2081\u2080\u2013LC\u2081\u2080\u2080", "After LC\u2081\u2080\u2080")
lc_ascii  <- c("Before LC10", "LC10-LC100", "After LC100")
lf_levels <- c("Before LF\u2081\u2080", "LF\u2081\u2080\u2013LF\u2085\u2080*", "LF\u2085\u2080*\u2013LF\u2081\u2080\u2080", "After LF\u2081\u2080\u2080")
lf_ascii  <- c("Before LF10", "LF10-LF50*", "LF50*-LF100", "After LF100")

if (file.exists(raw_gp_path)) {
  gs <- fread(raw_gp_path) %>% as_tibble() %>% mutate(diff = evi - ground)
  gp_frozen <- fread(file.path(ROOT_DIR, "tables", "supporting", "ground_positioning.csv")) %>% as_tibble()


# ------------------------------------------------------------------------------
# 2. Panels A & B: Coordinate-cluster bootstrap progression (B = 10,000, seed = 20261110)
# ------------------------------------------------------------------------------
B_REPS    <- 10000L
BOOT_SEED <- 20261110L

spring_phases <- c("RA", "PL10", "PL50", "PL100", "LX")
spring_xs     <- c(1.0, 2.0, 3.0, 4.0, 5.0)
spring_labels <- c("BB", "LU\u2081\u2080", "LU\u2085\u2080", "LU\u2081\u2080\u2080", "FL")
spring_ascii  <- c("BB", "LU10", "LU50", "LU100", "FL")

autumn_phases <- c("ZL10", "ZL100", "OL10", "LF50_midpoint", "OL100")
autumn_xs     <- c(1.0, 2.0, 3.5, 4.5, 5.5)
autumn_labels <- c("LC\u2081\u2080", "LC\u2081\u2080\u2080", "LF\u2081\u2080", "LF\u2085\u2080*", "LF\u2081\u2080\u2080")
autumn_ascii  <- c("LC10", "LC100", "LF10", "LF50*", "LF100")

prog_rows <- list()

for (ph in c("SOS", "EOS")) {
  ph_codes <- if (ph == "SOS") spring_phases else autumn_phases
  ph_xs    <- if (ph == "SOS") spring_xs     else autumn_xs
  ph_ascii <- if (ph == "SOS") spring_ascii  else autumn_ascii
  ph_disp  <- if (ph == "SOS") spring_labels else autumn_labels

  for (sp in c("Beech", "Oak")) {
    sub_sp <- gs %>% filter(phase == ph, species == sp, Ground_phase %in% ph_codes)
    clusters <- sort(unique(sub_sp$cluster))
    K <- length(clusters)

    set.seed(BOOT_SEED)
    W <- t(replicate(B_REPS, tabulate(sample.int(K, K, replace = TRUE), nbins = K)))

    S_mat <- matrix(0, nrow = K, ncol = length(ph_codes), dimnames = list(clusters, ph_codes))
    N_mat <- matrix(0, nrow = K, ncol = length(ph_codes), dimnames = list(clusters, ph_codes))
    G_mat <- matrix(0, nrow = K, ncol = length(ph_codes), dimnames = list(clusters, ph_codes))
    agg <- sub_sp %>%
      group_by(cluster, Ground_phase) %>%
      summarise(s = sum(diff), g = sum(ground), n = n(), .groups = "drop")
    for (r in seq_len(nrow(agg))) {
      S_mat[agg$cluster[r], agg$Ground_phase[r]] <- agg$s[r]
      N_mat[agg$cluster[r], agg$Ground_phase[r]] <- agg$n[r]
      G_mat[agg$cluster[r], agg$Ground_phase[r]] <- agg$g[r]
    }

    obs_y   <- colSums(S_mat) / colSums(N_mat)
    obs_gnd <- colSums(G_mat) / colSums(N_mat)
    obs_n   <- colSums(N_mat)
    obs_loc <- colSums(N_mat > 0)

    boot_y <- (W %*% S_mat) / (W %*% N_mat)
    ci_lo_y <- apply(boot_y, 2, quantile, probs = 0.025, na.rm = TRUE, names = FALSE)
    ci_hi_y <- apply(boot_y, 2, quantile, probs = 0.975, na.rm = TRUE, names = FALSE)

    for (j in seq_along(ph_codes)) {
      proc_name <- if (ph == "SOS") {
        "Spring leaf unfolding"
      } else if (str_starts(ph_codes[j], "ZL")) {
        "Leaf coloration"
      } else {
        "Leaf fall"
      }
      prog_rows[[length(prog_rows) + 1L]] <- tibble(
        phase = ph,
        species = sp,
        Ground_phase = ph_codes[j],
        phase_label_ascii = ph_ascii[j],
        phase_label_disp = ph_disp[j],
        process = proc_name,
        axis_x = ph_xs[j],
        n = as.integer(obs_n[j]),
        locations = as.integer(obs_loc[j]),
        mean_ground_doy = unname(obs_gnd[j]),
        mean_diff = unname(obs_y[j]),
        ci_lo = unname(ci_lo_y[j]),
        ci_hi = unname(ci_hi_y[j])
      )
    }
  }
}

df_prog <- bind_rows(prog_rows) %>%
  mutate(species = factor(species, levels = c("Beech", "Oak")))

# Verify exact match to frozen ground_positioning.csv
chk_gp <- inner_join(
  df_prog %>% mutate(species = as.character(species)),
  gp_frozen,
  by = c("phase", "Ground_phase", "species"),
  suffix = c("_calc", "_froz")
)
stopifnot(
  nrow(chk_gp) == nrow(gp_frozen),
  all(chk_gp$n_calc == chk_gp$n_froz),
  max(abs(chk_gp$mean_diff - chk_gp$mean_EVI_minus_ground)) < 1e-10
)
fwrite(df_prog, file.path(DIAG_DIR, "ground_progression_base_evi.csv"))

# ------------------------------------------------------------------------------
# 3. Direct Individual Site-Year Interval Classification (Panels C & D)
#    Uses only complete and chronologically ordered site-year records per sequence
# ------------------------------------------------------------------------------
excl_rows <- list()

# 3a. Spring unfolding sequence: BB (RA) <= LU10 (PL10) <= LU50 (PL50) <= LU100 (PL100) <= FL (LX)
sp_wide <- gs %>%
  filter(phase == "SOS", Ground_phase %in% spring_phases) %>%
  select(Site, cluster, species, Year, evi, Ground_phase, ground) %>%
  pivot_wider(names_from = Ground_phase, values_from = ground) %>%
  mutate(
    is_complete = is.finite(evi) & is.finite(RA) & is.finite(PL10) & is.finite(PL50) & is.finite(PL100) & is.finite(LX),
    is_ordered  = is_complete & (RA <= PL10) & (PL10 <= PL50) & (PL50 <= PL100) & (PL100 <= LX)
  )

sp_excl <- sp_wide %>%
  filter(!is_ordered) %>%
  transmute(
    sequence = "Spring leaf unfolding",
    Site, cluster, species, Year, evi,
    reason = if_else(!is_complete, "Missing phase in sequence", "Non-chronological sequence (e.g., FL < LU100)"),
    details = sprintf("BB=%.0f, LU10=%.0f, LU50=%.0f, LU100=%.0f, FL=%.0f", RA, PL10, PL50, PL100, LX)
  )
if (nrow(sp_excl) > 0) excl_rows[[length(excl_rows) + 1L]] <- sp_excl

sp_levels <- c("Before BB", "BB\u2013LU\u2081\u2080", "LU\u2081\u2080\u2013LU\u2085\u2080",
               "LU\u2085\u2080\u2013LU\u2081\u2080\u2080", "LU\u2081\u2080\u2080\u2013FL", "After FL")
sp_ascii  <- c("Before BB", "BB-LU10", "LU10-LU50", "LU50-LU100", "LU100-FL", "After FL")

sp_classified <- sp_wide %>%
  filter(is_ordered) %>%
  mutate(
    interval_ascii = case_when(
      evi < RA    ~ "Before BB",
      evi < PL10  ~ "BB-LU10",
      evi < PL50  ~ "LU10-LU50",
      evi < PL100 ~ "LU50-LU100",
      evi <= LX   ~ "LU100-FL",
      TRUE        ~ "After FL"
    )
  )

# 3b. Autumn Leaf coloration sequence: LC10 (ZL10) <= LC100 (ZL100)
lc_wide <- gs %>%
  filter(phase == "EOS", Ground_phase %in% c("ZL10", "ZL100")) %>%
  select(Site, cluster, species, Year, evi, Ground_phase, ground) %>%
  pivot_wider(names_from = Ground_phase, values_from = ground) %>%
  mutate(
    is_complete = is.finite(evi) & is.finite(ZL10) & is.finite(ZL100),
    is_ordered  = is_complete & (ZL10 <= ZL100)
  )

lc_excl <- lc_wide %>%
  filter(!is_ordered) %>%
  transmute(
    sequence = "Autumn leaf coloration",
    Site, cluster, species, Year, evi,
    reason = if_else(!is_complete, "Missing phase in sequence", "Non-chronological sequence (LC100 < LC10)"),
    details = sprintf("LC10=%.0f, LC100=%.0f", ZL10, ZL100)
  )
if (nrow(lc_excl) > 0) excl_rows[[length(excl_rows) + 1L]] <- lc_excl

lc_levels <- c("Before LC\u2081\u2080", "LC\u2081\u2080\u2013LC\u2081\u2080\u2080", "After LC\u2081\u2080\u2080")
lc_ascii  <- c("Before LC10", "LC10-LC100", "After LC100")

lc_classified <- lc_wide %>%
  filter(is_ordered) %>%
  mutate(
    interval_ascii = case_when(
      evi < ZL10   ~ "Before LC10",
      evi <= ZL100 ~ "LC10-LC100",
      TRUE         ~ "After LC100"
    )
  )

# 3c. Autumn Leaf fall sequence: LF10 (OL10) <= LF50* (LF50_midpoint) <= LF100 (OL100)
lf_wide <- gs %>%
  filter(phase == "EOS", Ground_phase %in% c("OL10", "LF50_midpoint", "OL100")) %>%
  select(Site, cluster, species, Year, evi, Ground_phase, ground) %>%
  pivot_wider(names_from = Ground_phase, values_from = ground) %>%
  mutate(
    is_complete = is.finite(evi) & is.finite(OL10) & is.finite(LF50_midpoint) & is.finite(OL100),
    is_ordered  = is_complete & (OL10 <= LF50_midpoint) & (LF50_midpoint <= OL100)
  )

lf_excl <- lf_wide %>%
  filter(!is_ordered) %>%
  transmute(
    sequence = "Autumn leaf fall",
    Site, cluster, species, Year, evi,
    reason = if_else(!is_complete, "Missing phase in sequence", "Non-chronological sequence (OL100 < OL10)"),
    details = sprintf("LF10=%.0f, LF50*=%.1f, LF100=%.0f", OL10, LF50_midpoint, OL100)
  )
if (nrow(lf_excl) > 0) excl_rows[[length(excl_rows) + 1L]] <- lf_excl

lf_levels <- c("Before LF\u2081\u2080", "LF\u2081\u2080\u2013LF\u2085\u2080*",
               "LF\u2085\u2080*\u2013LF\u2081\u2080\u2080", "After LF\u2081\u2080\u2080")
lf_ascii  <- c("Before LF10", "LF10-LF50*", "LF50*-LF100", "After LF100")

lf_classified <- lf_wide %>%
  filter(is_ordered) %>%
  mutate(
    interval_ascii = case_when(
      evi < OL10          ~ "Before LF10",
      evi < LF50_midpoint ~ "LF10-LF50*",
      evi <= OL100        ~ "LF50*-LF100",
      TRUE                ~ "After LF100"
    )
  )

df_excl <- bind_rows(excl_rows)
fwrite(df_excl, file.path(DIAG_DIR, "ecological_positioning_exclusions.csv"))

summarize_intervals <- function(df, seq_name, ascii_levels, disp_levels) {
  grid <- expand_grid(species = c("Beech", "Oak"), interval_ascii = ascii_levels)
  tot <- df %>%
    group_by(species) %>%
    summarise(n_total = n(), locations = n_distinct(cluster), .groups = "drop")
  cnt <- df %>%
    count(species, interval_ascii, name = "n_interval")
  grid %>%
    left_join(tot, by = "species") %>%
    left_join(cnt, by = c("species", "interval_ascii")) %>%
    mutate(
      n_interval = replace_na(n_interval, 0L),
      pct = 100 * n_interval / n_total,
      sequence = seq_name,
      interval_disp = disp_levels[match(interval_ascii, ascii_levels)],
      sp_label = sprintf("%s\n(n = %d)", species, n_total)
    ) %>%
    select(sequence, species, sp_label, n_total, locations, interval_ascii, interval_disp, n_interval, pct)
}

tab_sp <- summarize_intervals(sp_classified, "Spring leaf unfolding", sp_ascii, sp_levels)
tab_lc <- summarize_intervals(lc_classified, "Autumn leaf coloration", lc_ascii, lc_levels)
tab_lf <- summarize_intervals(lf_classified, "Autumn leaf fall", lf_ascii, lf_levels)

df_intervals <- bind_rows(tab_sp, tab_lc, tab_lf)
fwrite(df_intervals, file.path(DIAG_DIR, "ecological_positioning_intervals.csv"))

  message("Exported Figure 6 Base EVI tables to: ", DIAG_DIR)
} else {
  message("[INFO] Regenerating Figure 6 from archived aggregate summaries (restricted CHMI individual records not present).")
  df_prog <- fread(file.path(DIAG_DIR, "ground_progression_base_evi.csv")) %>% as_tibble() %>% mutate(species = factor(species, levels = c("Beech", "Oak")))
  df_intervals <- fread(file.path(DIAG_DIR, "ecological_positioning_intervals.csv")) %>% as_tibble()
  tab_sp <- filter(df_intervals, sequence == "Spring leaf unfolding")
  tab_lc <- filter(df_intervals, sequence == "Autumn leaf coloration")
  tab_lf <- filter(df_intervals, sequence == "Autumn leaf fall")
}


# ------------------------------------------------------------------------------
# 4. Upper Panels A & B (Base EVI progression, Species legend inside Panel A)
# ------------------------------------------------------------------------------
SPRING_XLIM <- c(0.60, 5.40)
AUTUMN_XLIM <- c(0.60, 5.90)

d_a <- df_prog %>%
  filter(phase == "SOS") %>%
  mutate(x_pos = axis_x + if_else(species == "Beech", -0.07, 0.07))

p_a <- ggplot(d_a, aes(x = x_pos, y = mean_diff, color = species, group = species)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.6) +
  geom_line(linewidth = 0.85, alpha = 0.90) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.12, linewidth = 0.65, alpha = 0.90) +
  geom_point(size = 3.0, stroke = 0.7, shape = 21, aes(fill = species), color = "white") +
  scale_color_manual(values = SPECIES_COLS, name = "Species") +
  scale_fill_manual(values = SPECIES_COLS, name = "Species") +
  scale_x_continuous(breaks = spring_xs, labels = spring_labels, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(-25, 15, by = 5)) +
  coord_cartesian(xlim = SPRING_XLIM, ylim = c(-28, 19)) +
  guides(
    color = guide_legend(nrow = 1, override.aes = list(size = 3.2, linewidth = 0.9)),
    fill  = guide_legend(nrow = 1)
  ) +
  labs(
    title = "A) Spring phenophase progression",
    x = NULL,
    y = "Base EVI \u2212 ground phenodate (days)"
  ) +
  theme_main(12.2) +
  theme(
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(size = 11, face = "plain", color = "grey20"),
    legend.position = "inside",
    legend.position.inside = c(0.24, 0.16),
    legend.title = element_text(face = "plain", size = 11.7),
    legend.background = element_rect(fill = alpha("white", 0.92), color = "grey80", linewidth = 0.35),
    legend.margin = margin(4, 8, 4, 8),
    plot.margin = margin(8, 10, 6, 8)
  )

d_b <- df_prog %>%
  filter(phase == "EOS") %>%
  mutate(x_pos = axis_x + if_else(species == "Beech", -0.07, 0.07))

p_b <- ggplot(d_b, aes(x = x_pos, y = mean_diff, color = species, group = interaction(species, process))) +
  geom_vline(xintercept = 2.75, linetype = "dotted", color = "grey60", linewidth = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.6) +
  geom_line(linewidth = 0.85, alpha = 0.90) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.10, linewidth = 0.65, alpha = 0.90) +
  geom_point(size = 3.0, stroke = 0.7, shape = 21, aes(fill = species), color = "white") +
  annotate("text", x = 1.5, y = 18.0, label = "Leaf coloration",
           family = PLOT_FONT, fontface = "plain", size = 3.8, color = "#7A5200") +
  annotate("text", x = 4.5, y = 18.0, label = "Leaf fall",
           family = PLOT_FONT, fontface = "plain", size = 3.8, color = "#1B5E20") +
  scale_color_manual(values = SPECIES_COLS, guide = "none") +
  scale_fill_manual(values = SPECIES_COLS, guide = "none") +
  scale_x_continuous(breaks = autumn_xs, labels = autumn_labels, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(-45, 15, by = 15)) +
  coord_cartesian(xlim = AUTUMN_XLIM, ylim = c(-50, 21)) +
  labs(
    title = "B) Autumn phenophase progression",
    x = NULL,
    y = NULL
  ) +
  theme_main(12.2) +
  theme(
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(size = 11, face = "plain", color = "grey20"),
    legend.position = "none",
    plot.margin = margin(8, 10, 6, 8)
  )

# ------------------------------------------------------------------------------
# 5. Lower Panels C & D: Horizontal 100% Stacked Bar Charts
# ------------------------------------------------------------------------------
build_stacked_panel <- function(tab, pal, dark_text_levels, panel_title, sub_title = NULL,
                                bar_w = 0.62, legend_rows = 1L, show_xlab = TRUE,
                                plot_marg = margin(6, 12, 6, 8)) {
  sp_order <- rev(unique(tab$sp_label)) # Oak bottom, Beech top
  lvl_order <- unique(tab$interval_disp)

  df_p <- tab %>%
    mutate(
      sp_f  = factor(sp_label, levels = sp_order),
      int_f = factor(interval_disp, levels = lvl_order)
    ) %>%
    arrange(sp_f, int_f) %>%
    group_by(sp_f) %>%
    mutate(
      cum_end = cumsum(pct),
      cum_mid = cum_end - pct / 2,
      lbl_txt = if_else(pct >= 5.5, sprintf("%.0f%%", pct), ""),
      lbl_col = if_else(interval_disp %in% dark_text_levels, "grey15", "white")
    ) %>%
    ungroup()

  col_map <- setNames(pal, lvl_order)

  p <- ggplot(df_p, aes(x = pct, y = sp_f, fill = int_f)) +
    geom_col(width = bar_w, position = position_stack(reverse = TRUE),
             color = "white", linewidth = 0.55) +
    geom_text(aes(x = cum_mid, label = lbl_txt, color = I(lbl_col)),
              family = PLOT_FONT, fontface = "plain", size = 3.5) +
    scale_fill_manual(values = col_map, breaks = lvl_order, name = NULL) +
    scale_x_continuous(
      breaks = seq(0, 100, by = 25),
      labels = function(x) paste0(x, "%"),
      expand = c(0, 0)
    ) +
    coord_cartesian(xlim = c(0, 100), clip = "off") +
    guides(fill = guide_legend(nrow = legend_rows, byrow = TRUE,
                               keywidth = unit(1.0, "lines"), keyheight = unit(0.85, "lines"))) +
    labs(
      title = panel_title,
      subtitle = sub_title,
      x = if (show_xlab) "Share of matched site-years (%)" else NULL,
      y = NULL
    ) +
    theme_main(12.2) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_line(color = "grey88", linetype = "dashed", linewidth = 0.25),
      axis.text.y = element_text(size = 10.8, face = "plain", color = "grey15", lineheight = 1.08),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.subtitle = element_text(size = 11.0, face = "plain", color = "grey25", margin = margin(b = 3)),
      legend.position = "bottom",
      legend.title = element_text(face = "plain", size = 11.7),
      legend.text = element_text(size = 10.0),
      legend.spacing.x = unit(6, "pt"),
      legend.spacing.y = unit(2, "pt"),
      legend.margin = margin(t = 2, b = 2),
      plot.margin = plot_marg
    )

  if (!show_xlab) {
    p <- p + theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank()
    )
  }
  p
}

spring_pal <- c("#E4EAE6", "#C5E1C2", "#88C999", "#44A068", "#1E7445", "#0E472A")
p_c <- build_stacked_panel(
  tab = tab_sp,
  pal = spring_pal,
  dark_text_levels = sp_levels[1:3],
  panel_title = "C) Spring ecological positioning",
  sub_title = "Leaf unfolding",
  bar_w = 0.66,
  legend_rows = 2L,
  show_xlab = TRUE,
  plot_marg = margin(6, 14, 6, 8)
)

lc_pal <- c("#F4E8CC", "#E09F3E", "#9E3F19")
p_d_lc <- build_stacked_panel(
  tab = tab_lc,
  pal = lc_pal,
  dark_text_levels = lc_levels[1:2],
  panel_title = "D) Autumn ecological positioning",
  sub_title = "Leaf coloration",
  bar_w = 0.66,
  legend_rows = 1L,
  show_xlab = FALSE,
  plot_marg = margin(6, 14, 2, 8)
) +
  theme(plot.subtitle = element_text(size = 11.0, face = "plain", color = "#7A5200", margin = margin(b = 3)))

lf_pal <- c("#DDE4DF", "#C4934E", "#9D4A2E", "#5B2316")
p_d_lf <- build_stacked_panel(
  tab = tab_lf,
  pal = lf_pal,
  dark_text_levels = lf_levels[1:2],
  panel_title = NULL,
  sub_title = "Leaf fall",
  bar_w = 0.66,
  legend_rows = 1L,
  show_xlab = TRUE,
  plot_marg = margin(2, 14, 6, 8)
) +
  theme(plot.subtitle = element_text(size = 11.0, face = "plain", color = "#1B5E20", margin = margin(b = 3)))

# ------------------------------------------------------------------------------
# 6. Assemble 2 x 2 figure cleanly & export PNG
# ------------------------------------------------------------------------------
top_row <- (p_a | p_b)
bot_left <- (p_c / plot_spacer()) + plot_layout(heights = c(1.42, 0.70))
bot_right <- (p_d_lc / p_d_lf) + plot_layout(heights = c(1.12, 1.0))
bot_row <- (bot_left | bot_right) + plot_layout(widths = c(1, 1))

fig6 <- (top_row / bot_row) +
  plot_layout(heights = c(1.05, 1.10))

save_main_figure(fig6, "figure_6", width_in = 12.6, height_in = 9.0, root_dir = ROOT_DIR)
