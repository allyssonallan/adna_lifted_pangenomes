source("R/theme_adna.R")
set.seed(20261202)
arm_lab <- c(chm13_to_hs37d5 = "CHM13 \u2192 GRCh37", cn1_to_hs37d5 = "CN1 \u2192 GRCh37", chm13_to_grch38 = "CHM13 \u2192 GRCh38", cn1_to_grch38 = "CN1 \u2192 GRCh38")
arm_src <- c(chm13_to_hs37d5 = "T2T-CHM13", cn1_to_hs37d5 = "T2T-CN1", chm13_to_grch38 = "T2T-CHM13", cn1_to_grch38 = "T2T-CN1")
slog <- scales::pseudo_log_trans(sigma = 0.05, base = 10)

# ---- a: duplicate-rule sensitivity (all primary-library comparisons)
t36 <- rd(wbs("dedup_sensitivity")) %>% filter(library_group == "primary24")
ds <- t36 %>%
  select(metric, verdict, markdup = median_rel_diff_pct_markdup, `No duplicate removal` = median_rel_diff_pct_nodedup, `Fragment-level (start and end)` = median_rel_diff_pct_fragdedup) %>%
  pivot_longer(c(`No duplicate removal`, `Fragment-level (start and end)`), names_to = "rule", values_to = "alt") %>%
  mutate(metric = recode(metric, bp_ge1x = "Bases covered \u2265 1\u00d7", aligned_bases_bp = "Aligned bases (depth)"),
         metric = factor(metric, levels = c("Bases covered \u2265 1\u00d7", "Aligned bases (depth)")), robust = ifelse(str_starts(verdict, "robust"), "Robust", "Depends on the rule"))
nb <- t36 %>% group_by(metric) %>% summarise(n = n(), r = sum(str_starts(verdict, "robust")))
pa <- ggplot(ds, aes(markdup, alt)) + geom_abline(slope = 1, intercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_point(aes(shape = rule, colour = robust), size = 1, stroke = 0.35, alpha = 0.85) + facet_wrap(~metric) +
  scale_x_continuous(trans = slog, breaks = c(-30, -3, -0.3, 0, 0.3, 3, 30, 100)) + scale_y_continuous(trans = slog, breaks = c(-30, -3, -0.3, 0, 0.3, 3, 30, 100)) +
  scale_shape_manual(values = c(`No duplicate removal` = 1, `Fragment-level (start and end)` = 4), name = NULL, guide = guide_legend(order = 2)) +
  scale_colour_manual(values = c(Robust = "grey35", `Depends on the rule` = "#C0392B"), name = NULL, guide = guide_legend(order = 1)) +  # fixed legend order (it varied between runs)
  labs(x = "Median change with samtools markdup (%)", y = "Median change with the\nalternative rule (%)",
       title = sprintf("Breadth: %d of %d comparisons are robust to the duplicate rule; aligned bases: %d of %d",
                       nb$r[nb$metric == "bp_ge1x"], nb$n[nb$metric == "bp_ge1x"], nb$r[nb$metric == "aligned_bases_bp"], nb$n[nb$metric == "aligned_bases_bp"])) +
  theme(legend.position = "right")

# ---- b: fate of the lost reads
pf <- rd("fig_data/cov_par_fate.tsv") %>% filter(region %in% c("chrX_PAR1", "chrY_ampliconic", "chrY_other")) %>%
  mutate(region = recode(region, chrX_PAR1 = "chrX PAR1", chrY_ampliconic = "chrY ampliconic", chrY_other = "chrY, other"), arm = factor(arm_lab[test_arm], levels = rev(arm_lab)),
         mechanism = factor(mechanism, levels = c("No chain block; read confident on T2T", "No chain block; read MAPQ < 25 on T2T", "T2T places the read on an autosome", "T2T places the read on chrX", "Lifted to another region")))
pb <- ggplot(pf, aes(pct_of_direct_confident, arm, fill = mechanism)) + geom_col(width = 0.65) + facet_wrap(~region, scales = "free_x") +
  scale_fill_manual(values = c("#7A1F1F", "#D98880", "#2E6F8E", "#8FBBD0", "grey70"), name = "Why the read is not in the lifted alignment") +
  labs(x = "Reads lost, % of confident reads in direct mapping (24 libraries pooled)", y = NULL,
       title = "Lost reads lie in T2T sequence without a chain block (PAR1, ampliconic chrY)\nor are placed on an autosome by the T2T reference (rest of chrY)") +
  theme(legend.position = "bottom", legend.direction = "vertical") + guides(fill = guide_legend(ncol = 2))

# ---- c: two remedies
fx <- rd("fig_data/cov_par_fix.tsv") %>% mutate(arm = factor(arm_lab[test_arm], levels = arm_lab), region = recode(region, chrX_PAR = "chrX PAR", chrY = "chrY"),
         set = recode(read_set, lifted_original = "Lift as used", fix2_PAR_patched_chain = "PAR-patched chain", fix1_unliftable_reads_take_direct_record = "Unliftable reads take\nthe direct record"),
         set = factor(set, levels = c("Lift as used", "PAR-patched chain", "Unliftable reads take\nthe direct record")))
pc <- ggplot(fx, aes(arm, median_rel_diff_pct, colour = set)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_pointrange(aes(ymin = rel_ci95_low, ymax = rel_ci95_high), position = position_dodge(width = 0.6), size = 0.15, linewidth = 0.35) + facet_wrap(~region) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.5, base = 10), breaks = c(-30, -10, -3, -1, 0, 1, 3)) +
  scale_colour_manual(values = c("grey45", "#1B7837", "#762A83"), name = NULL) +
  labs(x = NULL, y = "Bases covered \u2265 1\u00d7 vs direct (%)", title = "A PAR-patched chain removes the PAR loss; giving unliftable reads\ntheir direct record removes the PAR and chrY losses") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right")

# ---- d: sex metrics
sx <- rd("fig_data/cov_sex_metrics.tsv") %>% mutate(armf = factor(arm_lab[arm], levels = arm_lab), src = arm_src[arm])
ch <- sx %>% group_by(armf) %>% summarise(n = sum(as.character(sex_call_changes_vs_direct) %in% c("TRUE", "True", "true")), med = median(R_y_rel_change_vs_direct_pct), .groups = "drop")
pd <- ggplot(sx, aes(armf, R_y_rel_change_vs_direct_pct, colour = src)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
  ggbeeswarm::geom_quasirandom(size = 0.7, width = 0.25, alpha = 0.9) + stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "black") +
  geom_text(data = ch, aes(armf, 33, label = paste0(n, " of 24\nsex calls\nchange")), inherit.aes = FALSE, size = 1.9, family = fam, lineheight = 0.9) +
  scale_colour_manual(values = src_cols, guide = "none") + coord_cartesian(ylim = c(-85, 44)) +
  labs(x = NULL, y = "Y read-density ratio vs direct\nmapping to the same build (%)",
       title = sprintf("Lifting lowers the Y read ratio (medians %s to %s%%);\nsex calls change only against direct GRCh38", format(round(min(ch$med), 1), nsmall = 1), format(round(max(ch$med), 1), nsmall = 1))) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

s10 <- (pa / pb / (pc | pd) + plot_layout(heights = c(1, 1.05, 1))) + plot_annotation(tag_levels = "a")
save_fig(s10, "fig/SuppFig10_dedup_PAR_chrY", 183, 205)
