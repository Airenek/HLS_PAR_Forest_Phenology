# ==============================================================================
# Figure S2: Species contrasts and paired seasonal differences in within-site slopes
# Sources: frozen tables/supporting/formal_species_contrasts.csv,
#          tables/supporting/paired_season_contrasts.csv
# Outputs: supplementary_publication/figures/Figure_S2_species_and_seasonal_contrasts.{pdf,png}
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
      axis.text = element_text(size = base_size - 1.0, color = "grey20"),
      plot.margin = margin(8, 12, 8, 10)
    )
}

sp_c <- fread(file.path(ROOT, "tables", "supporting", "formal_species_contrasts.csv")) %>%
  as_tibble() %>%
  mutate(
    model = factor(model,
                   levels = c("elevation_controlled", "year_controlled", "primary"),
                   labels = c("+ Elevation", "+ Common year", "Primary")),
    season = factor(phase, levels = c("SOS", "EOS"),
                    labels = c("Spring (SOS)", "Autumn (EOS)"))
  )

p_A <- ggplot(sp_c, aes(estimate, model, color = season, shape = season)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.6) +
  geom_errorbar(aes(xmin = lo, xmax = hi),
                orientation = "y", width = 0.14,
                position = position_dodge(width = 0.48), linewidth = 0.70) +
  geom_point(position = position_dodge(width = 0.48), size = 3.0) +
  scale_color_manual(values = c("Spring (SOS)" = "#2B6CB0", "Autumn (EOS)" = "#C0392B")) +
  scale_shape_manual(values = c("Spring (SOS)" = 16, "Autumn (EOS)" = 18)) +
  scale_x_continuous(breaks = seq(-0.4, 0.8, by = 0.2)) +
  labs(
    tag = "(A)",
    title = "Direct species contrast under contextual controls (Oak minus Beech)",
    subtitle = "Mixed-effects species \u00d7 anomaly interaction; nominal (unadjusted) 95% Satterthwaite CIs (Holm-adjusted p-values in Table S5)",
    x = "Within-site slope difference: Oak \u2212 Beech (days per day)",
    y = NULL
  ) +
  theme_supp(11.5)

seas_c <- fread(file.path(ROOT, "tables", "supporting", "paired_season_contrasts.csv")) %>%
  as_tibble() %>%
  mutate(
    species = factor(species, levels = c("OK", "BE", "All"),
                     labels = c("Oak\n(n = 30, 12 sites)",
                                "Beech\n(n = 27, 13 sites)",
                                "All sites\n(n = 57, 25 sites)"))
  )

p_B <- ggplot(seas_c, aes(estimate, species)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.6) +
  geom_errorbar(aes(xmin = lo, xmax = hi),
                orientation = "y", width = 0.14, color = "#334155", linewidth = 0.70) +
  geom_point(size = 3.0, color = "#475569", shape = 16) +
  scale_x_continuous(breaks = seq(-0.8, 0.2, by = 0.2)) +
  labs(
    tag = "(B)",
    title = "Paired seasonal contrast on common multi-year sites (Autumn minus Spring)",
    subtitle = "EOS minus SOS within-site OLS slope (PAR ~ EVI); site-block bootstrap 95% intervals (10,000 draws)",
    x = "Within-site slope difference: Autumn (EOS) − Spring (SOS) (days per day)",
    y = NULL
  ) +
  theme_supp(11.5)

fig_s2 <- (p_A / p_B) + plot_layout(heights = c(1.05, 1.0))

stem <- "Figure_S2_species_and_seasonal_contrasts"
ggsave(file.path(OUT_DIR, paste0(stem, ".png")), fig_s2,
       width = 9.8, height = 7.4, dpi = 300, device = ragg::agg_png, bg = "white")
ggsave(file.path(OUT_DIR, paste0(stem, ".pdf")), fig_s2,
       width = 9.8, height = 7.4, device = cairo_pdf, bg = "white")
message("Saved Figure S2 PNG and PDF successfully.")
