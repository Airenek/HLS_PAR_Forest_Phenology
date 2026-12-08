# ==============================================================================
# Figure S1: Partitioning of phenological variability and regression slopes
#            across analytical levels
# Sources: frozen tables/supporting/variance_partition.csv,
#          tables/main/table_2_timing_correspondence.csv,
#          tables/supporting/year_controlled_correspondence.csv
# Outputs: supplementary_publication/figures/Figure_S1_variability_and_slopes.{pdf,png}
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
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

# Scale palette matching Main Figure 5 (common_main.R)
SCALE_PAL <- c(
  "Pooled"          = "#475569",
  "Between-site"    = "#2B6CB0",
  "Within-site"     = "#C0392B",
  "Year-controlled" = "#B58900"
)

theme_supp <- function(base_size = 11.5) {
  theme_classic(base_size = base_size, base_family = FONT_FAM) +
    theme(
      panel.grid.major = element_line(color = "grey86", linetype = "dashed", linewidth = 0.25),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 0.5),
      plot.title = element_text(size = base_size + 0.5, face = "plain", hjust = 0, margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 2.0, color = "grey35", margin = margin(b = 5)),
      plot.tag = element_text(face = "bold", size = base_size + 2.0),
      axis.title = element_text(size = base_size - 0.5, color = "grey15"),
      axis.text = element_text(size = base_size - 1.5, color = "grey20"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size - 0.5, color = "grey15"),
      plot.margin = margin(8, 12, 8, 8)
    )
}

# Load strictly from frozen tables
vp_raw <- fread(file.path(ROOT, "tables", "supporting", "variance_partition.csv")) %>% as_tibble()
tab2   <- fread(file.path(ROOT, "tables", "main", "table_2_timing_correspondence.csv")) %>% as_tibble()
yc     <- fread(file.path(ROOT, "tables", "supporting", "year_controlled_correspondence.csv")) %>% as_tibble()

# Panel A: Sum-of-squares partitioning
v <- vp_raw %>%
  select(phase, species, signal, between_pct, within_pct) %>%
  pivot_longer(c(between_pct, within_pct), names_to = "level", values_to = "percent") %>%
  mutate(
    group  = factor(species, levels = c("OK", "BE", "All"), labels = c("Oak", "Beech", "All sites")),
    season = factor(phase, levels = c("SOS", "EOS"), labels = c("Spring (SOS)", "Autumn (EOS)")),
    level  = factor(recode(level, between_pct = "Between-site", within_pct = "Within-site"),
                    levels = names(SCALE_PAL)),
    signal = factor(recode(signal, EVI = "HLS EVI", PAR = "Below-canopy PAR"),
                    levels = c("Below-canopy PAR", "HLS EVI"))
  )

p_A <- ggplot(v, aes(percent, group, color = level)) +
  geom_point(position = position_dodge(width = 0.44), size = 2.6) +
  geom_text(
    aes(label = sprintf("%.0f%%", percent), hjust = if_else(percent < 50, 1.28, -0.28)),
    position = position_dodge(width = 0.44),
    size = 3.0, family = FONT_FAM, show.legend = FALSE
  ) +
  facet_grid(season ~ signal) +
  scale_color_manual(
    values = SCALE_PAL[c("Between-site", "Within-site")],
    limits = c("Between-site", "Within-site"),
    breaks = c("Between-site", "Within-site"),
    name = "Variance share component:"
  ) +
  guides(color = guide_legend(nrow = 1, override.aes = list(size = 3.0))) +
  scale_x_continuous(limits = c(-4, 105), breaks = seq(0, 100, 25)) +
  labs(
    tag = "(A)",
    title = "Partitioning of phenodate sum of squares",
    subtitle = "Observed site-year variability decomposed into between-site and within-site components",
    x = "Share of total sum of squares (%)",
    y = NULL
  ) +
  theme_supp(11.5) +
  theme(
    panel.spacing = unit(5, "mm"),
    legend.position = "top",
    legend.justification = "left",
    legend.title = element_text(size = 10.5, face = "bold", color = "grey20"),
    legend.margin = margin(t = 0, r = 0, b = 2, l = 0),
    legend.box.margin = margin(t = -2, b = 2)
  )

# Panel B: Regression slopes (PAR ~ EVI) across analytical levels
s <- bind_rows(
  tab2 %>% select(phase, species, level, n, sites, slope, slope_lo, slope_hi),
  yc %>% select(phase, species, level, n, sites, slope, slope_lo, slope_hi)
) %>%
  mutate(
    group  = factor(species, levels = c("OK", "BE", "All"), labels = c("Oak", "Beech", "All sites")),
    season = factor(phase, levels = c("SOS", "EOS"), labels = c("Spring (SOS)", "Autumn (EOS)")),
    level  = factor(level, levels = c("pooled", "between", "within", "within_year"),
                    labels = names(SCALE_PAL))
  )

p_B <- ggplot(s, aes(slope, group, color = level, shape = level)) +
  geom_vline(xintercept = c(0, 1), color = "grey60", linetype = "dotted", linewidth = 0.6) +
  geom_errorbar(aes(xmin = slope_lo, xmax = slope_hi),
                orientation = "y", width = 0.12,
                position = position_dodge(width = 0.68), linewidth = 0.65) +
  geom_point(position = position_dodge(width = 0.68), size = 2.5) +
  facet_wrap(~season) +
  scale_color_manual(values = SCALE_PAL, limits = names(SCALE_PAL)) +
  scale_shape_manual(
    values = c("Pooled" = 16, "Between-site" = 15, "Within-site" = 18, "Year-controlled" = 17),
    limits = names(SCALE_PAL)
  ) +
  guides(color = guide_legend(nrow = 1, override.aes = list(size = 3.0))) +
  labs(
    tag = "(B)",
    title = "Ordinary least-squares slopes (PAR ~ EVI) across analytical levels",
    subtitle = "Whole-site cluster percentile bootstrap 95% confidence intervals (10,000 replicates)",
    x = "OLS slope (PAR change per unit EVI change, days per day)",
    y = NULL
  ) +
  theme_supp(11.5) +
  theme(panel.spacing = unit(6, "mm"))

fig_s1 <- (p_A / p_B) +
  plot_layout(heights = c(1.26, 1.0))

stem <- "Figure_S1_variability_and_slopes"
ggsave(file.path(OUT_DIR, paste0(stem, ".png")), fig_s1,
       width = 12.6, height = 9.2, dpi = 300, device = ragg::agg_png, bg = "white")
ggsave(file.path(OUT_DIR, paste0(stem, ".pdf")), fig_s1,
       width = 12.6, height = 9.2, device = cairo_pdf, bg = "white")
message("Saved Figure S1 PNG and PDF successfully.")
