# Supplementary Figs 13-17 (referee revision, December 2026): panels are the plots written by the revision tracks
# (analysis/revision/<track>/plots), assembled here with panel letters. The plots themselves are made by the track
# code from the aggregate tables in analysis/revision/<track>/tables.
suppressPackageStartupMessages({library(png); library(grid); library(ggplot2); library(patchwork)})
A <- "analysis/revision/"
panel <- function(f) {
  img <- readPNG(file.path(A, f))
  ggplot() + annotation_custom(rasterGrob(img, interpolate = TRUE), -Inf, Inf, -Inf, Inf) +
    theme_void() + theme(aspect.ratio = dim(img)[1] / dim(img)[2])
}
compose <- function(n, name, files, ncol = 1, width_mm = 180) {
  ps <- lapply(files, panel)
  p <- wrap_plots(ps, ncol = ncol)
  if (length(files) > 1) p <- p + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 9))
  asp <- sum(sapply(files, function(f) { d <- dim(readPNG(file.path(A, f))); d[1] / d[2] })) / ncol
  h <- min(width_mm * asp, 240)
  for (ext in c("png", "pdf")) ggsave(sprintf("fig/SuppFig%d_%s.%s", n, name, ext), p, width = width_mm, height = h, units = "mm", dpi = 300)
  cat("Supplementary Fig.", n, name, length(files), "panel(s)\n")
}
compose(13, "ancient_control", "B/plots/anc_interaction_plot.png")
compose(14, "lift_controls", c("C/plots/lift_controls_gained_placements.png", "C/plots/lift_threshold_sweep_gained_incorrect_net.png",
                               "C/plots/lift_threshold_sweep_precision_new_conf.png", "C/plots/lift_controls_real_libraries.png",
                               "C/plots/lift_damage_edit_distance.png"))
compose(15, "cn1_chain_validation", c("E/plots/cn1_chain_validation_error_rates.png", "E/plots/cn1_chain_validation_gained_reads.png"))
compose(16, "reference_bias", c("D/plots/refbias_alt_fraction_by_route.png", "D/plots/refbias_route_differences.png", "D/plots/D_t15_read_fate.png"))
compose(17, "paralogue_screen", "F/plots/paralogue_screen_plot.png")
