# ==============================================================================
# Figure 3: Start of Season — Calibration, Trajectory Alignment & Validation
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
fig3 <- build_season_figure("SOS", ROOT_DIR)
save_main_figure(fig3, "figure_3", width_in = 12.2, height_in = 8.9, root_dir = ROOT_DIR)
