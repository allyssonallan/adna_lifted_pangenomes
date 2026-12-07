# Supplementary Fig. 14: controls for the lift (revision track C). Simulated reads with known origin (a-c, e) and
# the 24 real libraries (d). All counts are confident placements (mapping quality >= 25) on GRCh37 coordinates.
# a, net change in correct and incorrect placements against direct GRCh37 mapping (BWA aln), per arm, stratum and read set;
# b, the same two quantities for the lift over the grid of commit thresholds, chromosomes 1-22 and X;
# c, precision of newly confident reads over the same grid; d, net change in confident reads on the real libraries,
# all reads and after the symmetric filter; e, edit distances that ignore C>T and G>A.
# Inputs: analysis/revision/C/tables/{lift_controls.tsv, lift_threshold_sweep.tsv.gz, lift_controls_real_libraries.tsv,
# lift_damage_edit_distance.tsv}. Run from the repository root: Rscript R/revision/suppfig14.R
source("R/theme_adna.R")
tabs <- "analysis/revision/C/tables/"

set_lab <- c(user = "Exome-like", untreated = "Untreated", none = "No damage")   # damage profile of the simulated read set
strata  <- c(contig_primary_1_22_X = "Chromosomes 1–22 and X", notdifficult = "Not difficult",
             alldifficult = "All difficult regions", segdups = "Segmental duplications")
ci_cols <- c("Correct placements" = "#009E73", "Incorrect placements" = "#E69F00")   # Okabe-Ito; not the assembly colours
txt  <- 1.8                                                                          # geom_text size in mm (5.1 pt)
num  <- function(x) str_replace(formatC(x, format = "d", big.mark = ","), "-", "−")
grid_x <- theme(panel.grid.major.x = element_line(linewidth = 0.2, colour = "grey90"), axis.ticks.y = element_blank())
# Width of a label in mm at size txt (Liberation Sans: digits 0.556 em, minus 0.584 em, comma, space and slash 0.278 em)
lab_mm <- function(s) (str_count(s, "[0-9]") * 0.556 + str_count(s, "−") * 0.584 + str_count(s, "[ ,/.]") * 0.278 + str_count(s, "[()]") * 0.333) * txt

# Horizontal bars of the net change in correct and incorrect placements, both numbers printed to the right of the bars.
# d: one row per bar pair with columns row (factor, top to bottom), set, col (facet column), gained_correct_net,
# gained_incorrect_net (and precision_new_conf, printed in brackets if precision = TRUE). panel_mm: approximate width
# of one facet, used to reserve room for the numbers.
net_bars <- function(d, panel_mm, free_x = TRUE, precision = FALSE, n_breaks = 4) {
  d <- d %>% mutate(row = fct_rev(row), x = pmax(gained_correct_net, gained_incorrect_net, 0),
                    label = paste0(" ", num(gained_correct_net), " / ", num(gained_incorrect_net),
                                   if (precision) sprintf(" (%.1f)", 100 * precision_new_conf) else ""))
  long <- d %>% pivot_longer(c(gained_correct_net, gained_incorrect_net), names_to = "what", values_to = "n") %>%
    mutate(what = factor(names(ci_cols)[(what == "gained_incorrect_net") + 1], levels = names(ci_cols)))
  k <- max((lab_mm(d$label) + 1) / panel_mm); k <- k / (1 - k)       # share of the bar range to add on the right
  rng <- d %>% group_by(across(any_of(if (free_x) "col" else character()))) %>%
    summarise(lo = min(0, gained_correct_net, gained_incorrect_net), hi = max(x), .groups = "drop") %>%
    mutate(lo = lo - ifelse(lo < 0, 0.02, 0) * (hi - lo), hi = hi + k * (hi - lo))
  blank <- rng %>% pivot_longer(c(lo, hi), values_to = "n") %>% crossing(distinct(d, set)) %>% mutate(row = d$row[1])
  if (!free_x) blank <- crossing(blank, distinct(d, col))
  brk <- function(lim) { lo <- min(lim[1], 0); hi <- (lim[2] + k * lo) / (1 + k); b <- pretty(c(lo, hi), n = n_breaks); b[b >= lim[1] & b <= max(hi, 0) + 0.02 * diff(lim)] }
  ggplot(long, aes(n, row)) +
    geom_col(aes(fill = what), position = position_dodge2(width = 0.8, padding = 0, reverse = TRUE), width = 0.8, orientation = "y") +
    geom_blank(data = blank) + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") +
    geom_text(data = d, aes(x, row, label = label), hjust = 0, size = txt, family = fam, colour = "grey15") +
    facet_grid(set ~ col, scales = if (free_x) "free_x" else "fixed", switch = "y") +
    scale_fill_manual(values = ci_cols, name = "Net change in") +
    scale_x_continuous(labels = label_number(scale = 1e-3, style_negative = "minus"), breaks = brk, expand = c(0, 0)) +
    grid_x + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 0, vjust = 0.5, margin = margin(r = 3)),
                   strip.clip = "off", panel.spacing.x = unit(5, "pt"), panel.spacing.y = unit(4, "pt"),
                   legend.position = "bottom", legend.direction = "horizontal", legend.key.spacing.x = unit(8, "pt"))
}

# ----- a: lifts, union baseline and unmodified preset against direct GRCh37 mapping -----
arm_lift <- c(chm13_to_hs37d5 = "Lift, CHM13 → GRCh37", cn1_to_hs37d5 = "Lift, CN1 → GRCh37", grch38_to_hs37d5 = "Lift, GRCh38 → GRCh37 (control)",
              union_mapq_chm13 = "Union, GRCh37 and CHM13", union_mapq_cn1 = "Union, GRCh37 and CN1", union_mapq_grch38 = "Union, GRCh37 and GRCh38")
arm_mem  <- c(upstream_rules_mq30_as100_hd5_bwaaln_src_bwamem_realign_chm13 = "Preset, CHM13 → GRCh37",
              upstream_rules_mq30_as100_hd5_bwaaln_src_bwamem_realign_cn1 = "Preset, CN1 → GRCh37", direct_hs37d5_bwamem = "Direct GRCh37, BWA-MEM")
ctrl <- rd(paste0(tabs, "lift_controls.tsv")) %>% filter(coord == "hs37d5", stratum %in% names(strata)) %>%
  mutate(set = factor(set_lab[damage_level], levels = set_lab), col = factor(strata[stratum], levels = strata))
a1 <- ctrl %>% filter(arm %in% names(arm_lift)) %>% mutate(row = factor(arm_lift[arm], levels = arm_lift))
a2 <- ctrl %>% filter(arm %in% names(arm_mem)) %>% mutate(row = factor(arm_mem[arm], levels = arm_mem)) %>% droplevels()
# "Preset" is the arm the text quotes (preset thresholds on the BWA aln source alignment, deferred reads re-aligned with
# BWA-MEM); the full upstream workflow (arms upstream_workflow_bwamem_*) is within 600 reads of it and is not drawn.
# The preset and BWA-MEM arms exist for the exome-like and untreated read sets only (not run on the no-damage set)
stopifnot(nrow(a1) == 6 * 3 * 4, nrow(a2) == 3 * 2 * 4, !anyNA(a1$gained_correct_net), !anyNA(a2$gained_correct_net), !anyNA(a1$precision_new_conf), !anyNA(a2$precision_new_conf))
pa1 <- net_bars(a1, 34, precision = TRUE) + guides(fill = "none") +
  labs(x = NULL, y = NULL, title = "Lifts with the rule of this study and union of two direct alignments, against direct GRCh37 mapping")
pa2 <- net_bars(a2, 34, precision = TRUE, n_breaks = 2) + theme(strip.text.x = element_blank()) +
  labs(x = "Net change against direct GRCh37 mapping with BWA aln (thousands of reads)\nNumbers beside the bars: correct / incorrect (precision of newly confident reads, %)", y = NULL,
       title = "Unmodified levioSAM2 preset and direct BWA-MEM mapping (other horizontal scales)")

# ----- b, c: threshold sweep, chromosomes 1-22 and X -----
lift_lab <- c(chm13 = "CHM13 → GRCh37", cn1 = "CN1 → GRCh37", grch38 = "GRCh38 → GRCh37 (control)")
sw <- rd(paste0(tabs, "lift_threshold_sweep.tsv.gz")) %>% filter(nm_type == "NM", target == "hs37d5", stratum == "contig_primary_1_22_X") %>%
  mutate(lift = factor(lift_lab[source], levels = lift_lab), set = factor(paste(set_lab[damage_level], "reads"), levels = paste(set_lab[1:2], "reads")),
         precision_pct = 100 * precision_new_conf)
stopifnot(nrow(sw) == 3 * 2 * 18 * 9, !anyNA(sw$lift), !anyNA(sw$set))
marks <- tibble(commit_min_mapq = c(25, 25, 30), commit_max_ed = c(5, 2, 5), key_x = c(20.3, 26.2, 32.1),
                setting = fct_inorder(c("Setting of this study (mapping quality 25, edit distance 5)", "Edit distance 2 (mapping quality 25)", "Mapping quality 30 (edit distance 5)")))
heat <- function(v, fmt, fill, strips = TRUE, x_text = TRUE, key = FALSE) {
  d <- sw %>% mutate(v = .data[[v]]); mk <- inner_join(d, marks, by = c("commit_min_mapq", "commit_max_ed")) %>% mutate(label = fmt(v))
  pt <- function(...) geom_point(..., fill = "white", colour = "black", size = 1.05, stroke = 0.3)
  ggplot(d, aes(commit_min_mapq, commit_max_ed)) + geom_tile(aes(fill = v)) +
    annotate("rect", xmin = 19.5, xmax = 37.5, ymin = 1.5, ymax = 10.5, fill = NA, colour = "grey30", linewidth = 0.2) +
    geom_text(data = filter(d, v < 0), label = "−", size = txt, family = fam, colour = "#762A83") +   # net loss
    pt(data = mk, aes(shape = setting)) +
    # values at the three marked settings, printed above each grid
    pt(data = mk, aes(x = key_x, y = 11.5, shape = setting), show.legend = FALSE) +
    geom_text(data = mk, aes(x = key_x + 0.75, y = 11.5, label = label), hjust = 0, size = txt, family = fam, colour = "grey15") +
    (if (strips) ggh4x::facet_nested(~ lift + set, nest_line = element_line(linewidth = 0.25, colour = "grey15")) else facet_grid(~ lift + set)) +
    scale_shape_manual(values = c(21, 24, 22), name = NULL, guide = if (key) guide_legend(position = "top", order = 1) else "none") +
    scale_x_continuous(breaks = c(20, 25, 30, 35), expand = c(0, 0)) + scale_y_continuous(breaks = seq(2, 10, 2), limits = c(1.5, 12.4), expand = c(0, 0)) +
    fill + guides(fill = guide_colourbar(position = "right", barwidth = unit(2.2, "mm"), barheight = unit(9, "mm"), frame.colour = "grey30", frame.linewidth = 0.2, ticks.colour = "grey30")) +
    labs(x = if (x_text) "Minimum mapping quality to commit a read" else NULL, y = "Maximum\nedit distance") +
    theme(axis.line = element_blank(), panel.spacing.x = unit(4, "pt"), legend.title = element_text(size = base_pt - 1, margin = margin(b = 4)),
          strip.text.x = if (strips) element_text(hjust = 0.5, margin = margin(t = 1.5, b = 1.5)) else element_blank(),
          axis.text.x = if (x_text) element_text() else element_blank(), legend.justification.top = "left", legend.key.spacing.x = unit(8, "pt"),
          legend.justification.right = "center")
}
# Diverging scale with white at zero and the same slope on both sides (the lift loses correct placements at low thresholds)
rc <- c(min(sw$gained_correct_net), max(sw$gained_correct_net)); stopifnot(rc[1] < 0, rc[2] > -rc[1])
fill_cor <- scale_fill_gradientn(colours = c(colorRampPalette(c("white", "#762A83"))(100)[round(100 * -rc[1] / rc[2])], "white", "#00735C"),
                                 values = rescale(c(rc[1], 0, rc[2])), limits = rc, breaks = c(0, 3000, 6000, 9000), labels = label_comma(), name = "Correct")
fill_inc <- scale_fill_gradientn(colours = c("#FFF8E6", "#E69F00", "#6B3D00"), limits = c(0, 3000), labels = label_comma(), name = "Incorrect")
fill_pre <- scale_fill_scico(palette = "devon", direction = -1, limits = c(75, 95), begin = 0.1, name = "Precision (%)")
stopifnot(sw$gained_incorrect_net > 0, sw$gained_incorrect_net < 3000, sw$precision_pct > 75, sw$precision_pct < 95)
pb1 <- heat("gained_correct_net", num, fill_cor, x_text = FALSE, key = TRUE) +
  labs(title = "Threshold sweep, chromosomes 1–22 and X: net change in correct (upper row) and incorrect (lower row) placements")
pb2 <- heat("gained_incorrect_net", num, fill_inc, strips = FALSE)
pc  <- heat("precision_pct", function(x) sprintf("%.1f", x), fill_pre) + labs(title = "Threshold sweep, chromosomes 1–22 and X: precision of newly confident reads")

# ----- d: real libraries, net change in confident reads, all reads and after the symmetric filter -----
real_lab <- c(chm13_to_hs37d5 = "CHM13 → GRCh37", chm13_to_grch38 = "CHM13 → GRCh38", cn1_to_hs37d5 = "CN1 → GRCh37", cn1_to_grch38 = "CN1 → GRCh38",
              grch38_to_hs37d5 = "GRCh38 → GRCh37 (control)", hs37d5_to_grch38 = "GRCh37 → GRCh38 (control)")
flt <- c("All reads", "After removing reads that no other reference places confidently")
rl <- rd(paste0(tabs, "lift_controls_real_libraries.tsv")) %>% mutate(i = match(lift, names(real_lab)), src = ref_short[str_remove(lift, "_to_.*")])
stopifnot(nrow(rl) == 6, !anyNA(rl$i), rl$libraries == 24, rl$net == rl$conf_lifted - rl$conf_direct_target,
          rl$net_sym == rl$net - rl$only_lifted_amb_others + rl$only_direct_amb_others)
D <- bind_rows(rl %>% transmute(i, src, filter = flt[1], reads = net, libs = libs_net_gt0, pct = 100 * net / conf_direct_target),
               rl %>% transmute(i, src, filter = flt[2], reads = net_sym, libs = libs_netsym_gt0, pct = 100 * net_sym / conf_direct_target)) %>%
  mutate(filter = factor(filter, levels = flt), y = -i + ifelse(filter == flt[1], 0.2, -0.2))
ylim_d <- c(-6.55, 0.1)
pd <- ggplot(D, aes(pct, y)) + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_rect(aes(xmin = pmin(pct, 0), xmax = pmax(pct, 0), ymin = y - 0.19, ymax = y + 0.19, fill = src, alpha = filter)) +
  scale_fill_manual(values = ref_cols, guide = "none") +
  scale_alpha_manual(values = c(1, 0.4), name = NULL, guide = guide_legend(override.aes = list(fill = "grey25"), nrow = 1)) +
  scale_y_continuous(breaks = -seq_along(real_lab), labels = real_lab, limits = ylim_d, expand = c(0, 0)) +
  scale_x_continuous(labels = label_number(style_negative = "minus"), breaks = seq(-0.1, 0.2, 0.1)) +
  labs(x = "Net change in confident reads after the lift\n(% of reads confident after direct mapping)", y = NULL, title = "Real libraries (n = 24, pooled)") +
  # One facet with an empty strip outside the axis, as in panel e: patchwork then puts the x axes of d and e in the same
  # row, next to the panels (it orders axis and strip rows by where a plot has its strips)
  facet_grid("" ~ ., switch = "y") +
  grid_x + theme(legend.position = "bottom", legend.justification = "left", legend.location = "plot", legend.key.spacing.x = unit(8, "pt"),
                 strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 1, margin = margin()))
tab_x <- c(9, 23, 33)   # right edges of the three columns of numbers, mm
D_tab <- bind_rows(D %>% transmute(y, x = tab_x[1], label = str_replace(sprintf("%+.3f", pct), "-", "−")),
                   D %>% transmute(y, x = tab_x[2], label = str_replace(num(reads), "^(?=[0-9])", "+")),
                   D %>% transmute(y, x = tab_x[3], label = as.character(libs)))
pd_tab <- ggplot(D_tab, aes(x, y, label = label)) + geom_text(hjust = 1, size = txt, family = fam, colour = "grey15") +
  annotate("text", x = tab_x, y = -0.1, label = c("Per cent", "Reads", "Libraries\nwith gain"), hjust = 1, vjust = 0, size = txt, family = fam, lineheight = 0.9) +
  scale_y_continuous(limits = ylim_d, expand = c(0, 0)) + scale_x_continuous(limits = c(0, tab_x[3] + 0.5), expand = c(0, 0)) + coord_cartesian(clip = "off") +
  labs(title = " ") + theme_void(base_size = base_pt, base_family = fam) + theme(plot.title = element_text(size = base_pt, margin = margin(b = 2)), plot.margin = margin(3, 4, 2, 0))

# ----- e: edit distance without damage-type substitutions (commit rule: mapping quality 25, edit distance 5) -----
ed_lab <- c(NM = "All mismatches counted", NM_excl_terminal3 = "Ignored in terminal 3 bases", NM_excl_terminal5 = "Ignored in terminal 5 bases", NM_excl_all_CT_GA = "Ignored anywhere")
E <- rd(paste0(tabs, "lift_damage_edit_distance.tsv")) %>% filter(stratum == "contig_primary_1_22_X", source %in% c("chm13", "cn1")) %>%
  mutate(row = factor(ed_lab[str_remove(arm, ".*_hd5_")], levels = ed_lab), set = factor(set_lab[damage_level], levels = set_lab),
         col = factor(lift_lab[source], levels = lift_lab[1:2]))
stopifnot(nrow(E) == 2 * 3 * 4, !anyNA(E$row))
pe <- net_bars(E, 25, free_x = FALSE) + theme(legend.justification = "right", legend.location = "plot") +
  labs(x = "Net change against direct GRCh37 mapping\n(thousands of reads); numbers: correct / incorrect", y = NULL,
       title = "Edit distance with C→T and G→A ignored, chromosomes 1–22 and X")

# ----- assemble -----
# Three blocks, each aligned within itself and freed from the others (their axis labels differ too much in width).
# Plots that continue a panel (second block of a, lower row of b, table of d) take an empty tag.
no_tag <- theme(plot.tag = element_blank())
blk_a  <- (pa1 / (pa2 + no_tag)) + plot_layout(heights = c(3, 1))
blk_bc <- (pb1 / (pb2 + no_tag) / pc)
blk_de <- (pd | (pd_tab + no_tag) | pe) + plot_layout(widths = c(30, 33.5, 52))
p <- free(blk_a) / free(blk_bc) / blk_de + plot_layout(heights = c(88, 86, 36)) +
  plot_annotation(tag_levels = list(c("a", "", "b", "", "c", "d", "", "e")))
save_fig(p, "fig/SuppFig14_lift_controls", 183, 234)
cat("Supplementary Fig. 14 written\n")
