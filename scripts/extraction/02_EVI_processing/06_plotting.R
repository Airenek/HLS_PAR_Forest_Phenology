# Compatibility entry point; each generated figure has its own script.
for (yr in 2023:2025) source(sprintf("scripts/manuscript_figures/supplementary/evi_final_fit_%d.R",yr))
