# ==============================================================================
# Figure 5: Spatial Correspondence and Interannual Tracking
#   PAR on x-axis and EVI on y-axis (Panels A, B, D, E), matching Figures 3/4
#   Shows Pooled, Between-site, Within-site, and Year-controlled in Panels C & F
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
qa2 <- fread(file.path(ROOT_DIR, "data", "analysis", "qa2_records.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site))
tab2 <- fread(file.path(ROOT_DIR, "tables", "main", "table_2_timing_correspondence.csv")) %>%
  as_tibble()
tab_yc <- fread(file.path(ROOT_DIR, "tables", "supporting", "year_controlled_correspondence.csv")) %>%
  as_tibble()

relation_panel <- function(ph, lev, tag_title) {
  d <- filter(qa2, phase == ph)
  if (lev == "between") {
    # Site means: PAR (y) on x-axis, EVI (x) on y-axis
    d <- d %>% group_by(Site, species) %>% summarise(par_val = mean(y), evi_val = mean(x), .groups = "drop")
  } else {
    # Within-site anomalies: PAR (yanom) on x-axis, EVI (xanom) on y-axis
    d <- d %>% filter(n_years >= 2) %>% transmute(Site, species, par_val = yanom, evi_val = xanom)
  }
  st <- filter(tab2, phase == ph, level == lev, species != "All")
  lim <- range(c(d$par_val, d$evi_val))
  lim <- lim + c(-1, 1) * diff(lim) * 0.12
  if (lev == "between") {
    lim <- c(floor(lim[1]), ceiling(lim[2]))
  }

  n_line <- if (lev == "between") {
    sprintf("n = %d sites", n_distinct(d$Site))
  } else {
    sprintf("n = %d (%d sites)", nrow(d), n_distinct(d$Site))
  }
  r_be <- st$r[st$species == "BE"]
  r_ok <- st$r[st$species == "OK"]
  inplot_lbl <- sprintf("%s\nBeech r = %.2f\nOak r = %.2f", n_line, r_be, r_ok)

  ggplot(d, aes(par_val, evi_val, color = species)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey40", linewidth = 0.80) +
    geom_smooth(aes(group = species), method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.80, linetype = "dashed") +
    geom_point(size = 2.6, alpha = 0.84) +
    annotate("text", x = lim[1] + 0.04 * diff(lim), y = lim[2] - 0.04 * diff(lim),
             label = inplot_lbl, hjust = 0, vjust = 1, family = PLOT_FONT,
             size = 3.6, color = "grey20", lineheight = 1.15) +
    scale_color_manual(values = SPECIES_COLS, labels = c(BE = "Beech", OK = "Oak"), name = "Species") +
    scale_x_continuous(breaks = pretty(lim, n = 5)) +
    scale_y_continuous(breaks = pretty(lim, n = 5)) +
    guides(color = guide_legend(nrow = 1, override.aes = list(size = 3.2, alpha = 1))) +
    coord_cartesian(xlim = lim, ylim = lim, expand = FALSE) +
    labs(
      title = tag_title,
      x = if (lev == "within") "PAR phenodate anomaly (days)" else "Site-mean PAR phenodate (DOY)",
      y = if (lev == "within") "EVI phenodate anomaly (days)" else "Site-mean EVI phenodate (DOY)"
    ) +
    theme_main(12.2) +
    theme(aspect.ratio = 1)
}

cor_panel <- function(ph, title_txt) {
  d <- bind_rows(
    tab2 %>% filter(phase == ph, level %in% c("pooled", "between", "within")) %>%
      select(phase, species, level, r, r_lo, r_hi),
    tab_yc %>% filter(phase == ph, level == "within_year") %>%
      select(phase, species, level, r, r_lo, r_hi)
  ) %>%
    mutate(
      group = factor(species, levels = c("OK", "BE", "All"), labels = c("Oak", "Beech", "All sites")),
      # Reverse level order so Pooled renders as the uppermost bar in each group
      level = factor(level, levels = c("within_year", "within", "between", "pooled"),
                     labels = c("Year-controlled", "Within-site", "Between-site", "Pooled"))
    )

  ggplot(d, aes(r, group, color = level)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey65", linewidth = 0.45) +
    geom_errorbar(aes(xmin = r_lo, xmax = r_hi), orientation = "y",
                  width = 0.16, position = position_dodge(width = 0.72), linewidth = 0.78) +
    geom_point(position = position_dodge(width = 0.72), size = 2.8) +
    scale_color_manual(values = SCALE_COLS,
                       breaks = c("Pooled", "Between-site", "Within-site", "Year-controlled"),
                       name = "Scale") +
    guides(color = guide_legend(nrow = 1, override.aes = list(size = 3.2))) +
    coord_cartesian(xlim = c(-0.15, 1.02)) +
    scale_x_continuous(breaks = seq(0, 1, by = 0.25), expand = expansion(mult = c(0.02, 0.04))) +
    labs(
      title = title_txt,
      x = "Pearson r (95% bootstrap CI)",
      y = NULL
    ) +
    theme_main(12.2) +
    theme(
      panel.grid.major.y = element_blank(),
      aspect.ratio = 1,
      axis.text.y = element_text(face = "bold", color = "grey20", size = 10.8)
    )
}

fig5 <- (
  (relation_panel("SOS", "between", "A) Spring: spatial correspondence") |
   relation_panel("SOS", "within",  "B) Spring: interannual tracking") |
   cor_panel("SOS", "C) Spring correlation across scales")) /
  (relation_panel("EOS", "between", "D) Autumn: spatial correspondence") |
   relation_panel("EOS", "within",  "E) Autumn: interannual tracking") |
   cor_panel("EOS", "F) Autumn correlation across scales"))
) +
  plot_layout(guides = "collect", widths = c(1, 1, 1)) &
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11.5)
  )

save_main_figure(fig5, "figure_5", width_in = 12.6, height_in = 8.8, root_dir = ROOT_DIR)
