source("R/theme_adna.R")
# Supplementary Fig. 13: ancient control genomes and six references (revision track B).
# Pre-specified contrast: summed rates of CN1 and T2T-YAO against summed rates of CHM13 and HG002, per library and per group.
# Input: analysis/revision/B/tables/anc_divergence_six_refs.tsv (aggregate per-library rates; no genotypes).
# Run from the repository root: Rscript R/revision/suppfig13.R

t <- rd("analysis/revision/B/tables/anc_divergence_six_refs.tsv") %>%
  filter(reference == "cn1+yao", baseline == "chm13+hg002", metric %in% c("other_mm", "indels"), level %in% c("library", "group"))

# Groups as named in the text. The exome group (23 libraries) gets a wider slot so that every library is a separate point.
grp <- tibble(group = c("Americas_exome", "Americas_shotgun", "Europe", "Africa", "East Asia"),
              name  = c("Americas,\nexome capture", "Americas,\nshotgun", "Europe", "Africa", "East Asia,\npositive control"),
              slot  = c(3.2, 1.2, 1.2, 1.2, 1.2)) %>%
  mutate(right = cumsum(slot), left = right - slot, mid = (left + right) / 2)
n_lib <- t %>% filter(level == "library", metric == "other_mm") %>% count(group)
grp <- grp %>% left_join(n_lib, by = "group") %>% mutate(label = sprintf("%s\n(n = %d)", name, n))
grp_cols <- c("Americas_exome" = "#1B7837", "Americas_shotgun" = "#762A83", "Europe" = "#E69F00", "Africa" = "#CC79A7", "East Asia" = "#4D4D4D")
metric_title <- c(other_mm = "Non-damage mismatches per read", indels = "Indels per read")

# Libraries in ascending order within each group, spread over 78% of the slot
lib <- t %>% filter(level == "library") %>% left_join(grp, by = "group") %>% group_by(metric, group) %>% arrange(rel_pct, .by_group = TRUE) %>%
  mutate(x = if (n() > 1) mid + slot * 0.78 * (seq_len(n()) - (n() + 1) / 2) / n() else mid) %>% ungroup()
med <- t %>% filter(level == "group") %>% left_join(grp, by = "group") %>% mutate(x0 = mid - 0.43 * slot, x1 = mid + 0.43 * slot)
stopifnot(nrow(lib) == 2 * 36, nrow(med) == 2 * 5, !anyNA(lib$x), !anyNA(med$x0))
ylim <- range(c(lib$ci_low, lib$ci_high, med$ci_low, med$ci_high))

panel <- function(m) {
  ggplot(filter(lib, metric == m)) +
    geom_rect(data = filter(med, metric == m), aes(xmin = x0, xmax = x1, ymin = ci_low, ymax = ci_high), fill = "grey88") +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
    geom_linerange(aes(x, ymin = ci_low, ymax = ci_high, colour = group), linewidth = 0.3) +
    geom_point(aes(x, rel_pct, colour = group), size = 0.75) +
    geom_segment(data = filter(med, metric == m), aes(x = x0, xend = x1, y = rel_pct, yend = rel_pct), linewidth = 0.45, colour = "black") +
    scale_colour_manual(values = grp_cols, guide = "none") +
    scale_x_continuous(breaks = grp$mid, labels = grp$label, limits = c(0, max(grp$right)), expand = expansion(add = 0.05)) +
    scale_y_continuous(limits = ylim, breaks = seq(-8, 4, 2), labels = function(v) sub("-", "−", format(v, trim = TRUE))) +
    labs(x = NULL, y = "Relative difference, CN1 + YAO\nagainst CHM13 + HG002 (%)", title = metric_title[[m]]) +
    theme(axis.ticks.x = element_blank(), plot.margin = margin(3, 6, 2, 3))
}
p <- (panel("other_mm") | panel("indels")) + plot_layout(axis_titles = "collect") + plot_annotation(tag_levels = "a")
save_fig(p, "fig/SuppFig13_ancient_control", 183, 78)
cat("Supplementary Fig. 13 written\n")
