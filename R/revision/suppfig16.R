# Supplementary Fig. 16: reference bias and the genotype discordances of lifting (revision track D).
# Run from the repository root: Rscript R/revision/suppfig16.R
# Data: aggregate tables in analysis/revision/D/tables (pooled and per-library rates, counts of reads; no genotypes).
source("R/theme_adna.R")
set.seed(20261207)
D <- "analysis/revision/D/tables/"

route_lab <- c(hs37d5_direct = "GRCh37 direct", hs37d5_from_chm13 = "CHM13 → GRCh37", hs37d5_from_cn1 = "CN1 → GRCh37",
               grch38_direct = "GRCh38 direct", grch38_from_chm13 = "CHM13 → GRCh38", grch38_from_cn1 = "CN1 → GRCh38",
               chm13_direct = "CHM13 direct", cn1_direct = "CN1 direct")
class_lab <- c(all = "All transversions", t2t_same = "CHM13 and CN1 carry the GRCh37 reference allele",
               chm13_alt = "CHM13 carries the GRCh37 alternate allele", cn1_alt = "CN1 carries the GRCh37 alternate allele")
class_col <- setNames(c("grey10", "#8A8F98", src_cols[["T2T-CHM13"]], src_cols[["T2T-CN1"]]), class_lab)
class_shp <- setNames(c(16, 15, 17, 18), class_lab)
metric_lab <- c(alt37_fraction = "All covered sites", het_split_alt_fraction = "Heterozygous sites (defined on a disjoint half of the reads)")
dodge <- position_dodge(width = 0.86)
stripes <- function(n) annotate("rect", ymin = seq(2, n, 2) - 0.5, ymax = seq(2, n, 2) + 0.5, xmin = -Inf, xmax = Inf, fill = "grey95", colour = NA)
num_col <- function(...) geom_text(aes(x = Inf, label = lab, group = cls), position = dodge, hjust = 1, size = 1.83, family = fam, colour = "grey15", ...)
forest_theme <- theme(legend.position = "bottom", panel.spacing.x = unit(10, "pt"), strip.text = element_text(size = base_pt, hjust = 0, margin = margin(b = 2)))

# ---- a: share of reads carrying the GRCh37 alternate allele, by route (pooled, 24 libraries) ----
rb <- rd(paste0(D, "refbias_by_route.tsv")) %>% filter(library == "POOLED_primary24", metric %in% names(metric_lab)) %>%
  mutate(route = factor(route_lab[route], levels = rev(route_lab)), cls = factor(class_lab[site_class], levels = rev(class_lab)),
         panel = factor(metric_lab[metric], levels = metric_lab), across(c(estimate, ci_lo, ci_hi), ~ 100 * .x), lab = sprintf("%.2f", estimate))
pa <- ggplot(rb, aes(estimate, route, colour = cls, shape = cls)) + stripes(8) +
  geom_vline(data = tibble(panel = factor(metric_lab[2], levels = metric_lab), x = 50), aes(xintercept = x), linetype = 2, linewidth = 0.25, colour = "grey40") +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), position = dodge, size = 0.16, linewidth = 0.3) + num_col() +
  facet_wrap(~panel, nrow = 1, scales = "free_x") + scale_x_continuous(expand = expansion(mult = c(0.04, 0.13))) +
  scale_colour_manual(values = class_col, breaks = unname(class_lab), name = NULL) + scale_shape_manual(values = class_shp, breaks = unname(class_lab), name = NULL) +
  labs(x = "Reads carrying the GRCh37 alternate allele (%)", y = NULL, title = "Alternate-allele read fraction by route (24 libraries pooled)") +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)) + forest_theme

# ---- b: paired differences between routes, percentage points ----
pair_lab <- c("hs37d5_from_chm13|hs37d5_direct" = "CHM13 → GRCh37\nminus GRCh37 direct", "hs37d5_from_cn1|hs37d5_direct" = "CN1 → GRCh37\nminus GRCh37 direct",
              "grch38_from_chm13|grch38_direct" = "CHM13 → GRCh38\nminus GRCh38 direct", "grch38_from_cn1|grch38_direct" = "CN1 → GRCh38\nminus GRCh38 direct",
              "chm13_direct|hs37d5_direct" = "CHM13 direct\nminus GRCh37 direct", "cn1_direct|hs37d5_direct" = "CN1 direct\nminus GRCh37 direct")
bpan <- c(alt37_fraction = "All covered sites (small points, 24 libraries)", het_split_alt_fraction = "Heterozygous sites (pooled estimate only)")
df <- rd(paste0(D, "refbias_route_differences.tsv")) %>% mutate(pair = paste(route_a, route_b, sep = "|")) %>%
  filter(pair %in% names(pair_lab), library_group == "primary24", metric %in% names(bpan)) %>%
  mutate(pair = factor(pair_lab[pair], levels = rev(pair_lab)), cls = factor(class_lab[site_class], levels = rev(class_lab)),
         panel = factor(bpan[metric], levels = bpan), across(c(diff_a_minus_b, ci_lo, ci_hi), ~ 100 * .x))
lib <- df %>% filter(library != "POOLED_primary24", metric == "alt37_fraction")
npos <- lib %>% group_by(pair, cls) %>% summarise(n_pos = sum(diff_a_minus_b > 0), n_lib = n(), .groups = "drop")
pool <- df %>% filter(library == "POOLED_primary24") %>% left_join(npos, by = c("pair", "cls")) %>%
  mutate(lab = ifelse(metric == "alt37_fraction", sprintf("%+.3f (%d/%d)", diff_a_minus_b, n_pos, n_lib), sprintf("%+.3f", diff_a_minus_b)), lab = sub("-", "−", lab))
stopifnot(all(npos$n_lib == 24), nrow(pool) == 48)
pb <- ggplot(pool, aes(diff_a_minus_b, pair, colour = cls, shape = cls)) + stripes(6) + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_point(data = lib, position = position_jitterdodge(jitter.width = 0, jitter.height = 0.05, dodge.width = 0.86, seed = 1), size = 0.35, alpha = 0.45, stroke = 0, shape = 16, show.legend = FALSE) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), position = dodge, size = 0.16, linewidth = 0.3) + num_col() +
  facet_wrap(~panel, nrow = 1, scales = "free_x") + scale_x_continuous(expand = expansion(mult = c(0.04, 0.27)), labels = function(x) ifelse(x == 0, "0", sub("-", "−", sprintf("%+.1f", x)))) +
  scale_colour_manual(values = class_col, breaks = unname(class_lab), name = NULL) + scale_shape_manual(values = class_shp, breaks = unname(class_lab), name = NULL) +
  labs(x = "Difference in reads carrying the GRCh37 alternate allele (percentage points)", y = NULL, title = "Paired differences in alternate-allele read fraction between routes") +
  forest_theme + theme(legend.position = "none")

# ---- c: reads lost and gained in the lift, per genotype (GRCh37 pairs) ----
# Convention of the track's plot: reads that only replace another duplicate representative are left out of both counts.
gt_lab <- c(het_to_hom = "Heterozygous →\nhomozygous", hom_to_het = "Homozygous →\nheterozygous", conc_het = "Concordant\nheterozygous")
lift_lab <- c(hs37d5_direct__vs__hs37d5_from_chm13 = "CHM13 → GRCh37 against GRCh37 direct", hs37d5_direct__vs__hs37d5_from_cn1 = "CN1 → GRCh37 against GRCh37 direct")
rf <- rd(paste0(D, "D_t15_read_fate.tsv")) %>% filter(pair %in% names(lift_lab), class %in% names(gt_lab)) %>%
  group_by(pair, class, allele_GRCh37) %>%
  summarise(n_gt = sum(n_genotypes_traced), lost = sum(lost_not_at_site + lost_mapq_below_25), gained = sum(gained_total - gained_dedup_other_representative_in_direct),
            reads_direct = sum(reads_in_direct), .groups = "drop") %>%
  pivot_longer(c(lost, gained), names_to = "fate", values_to = "reads") %>%
  mutate(per_gt = reads / n_gt, lift = factor(lift_lab[pair], levels = lift_lab),
         gt = factor(sprintf("%s\n(n = %s)", gt_lab[class], comma(n_gt)), levels = unique(sprintf("%s\n(n = %s)", gt_lab[class], comma(n_gt))[order(match(class, names(gt_lab)))])),
         allele = factor(c(ref = "Reference", alt = "Alternate")[allele_GRCh37], levels = c("Reference", "Alternate")),
         fate = factor(c(lost = "Lost in the lift", gained = "Gained in the lift")[fate], levels = c("Lost in the lift", "Gained in the lift")))
fate_col <- c("Lost in the lift" = "#762A83", "Gained in the lift" = "#1B7837")
pc <- ggplot(rf, aes(allele, per_gt, fill = fate)) + geom_col(position = position_dodge(width = 0.8), width = 0.72) +
  geom_text(aes(label = sprintf("%.2f", per_gt), group = fate), position = position_dodge(width = 0.8), vjust = -0.45, size = 1.83, family = fam, colour = "grey15") +
  ggh4x::facet_nested(~lift + gt, scales = "free_x", nest_line = element_line(linewidth = 0.25, colour = "grey15"), solo_line = TRUE) +
  scale_fill_manual(values = fate_col, name = NULL) + scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "GRCh37 allele carried by the reads", y = "Reads per genotype", title = "Reads lost and gained in the lift at genotypes that change, and at concordant heterozygotes") +
  theme(legend.position = "bottom", strip.text = element_text(size = base_pt - 0.5, hjust = 0.5, margin = margin(t = 1.5, b = 1.5)), panel.spacing.x = unit(5, "pt"))

p <- pa / pb / free(pc, side = "l") + plot_layout(heights = c(8.2, 6.2, 4.2)) + plot_annotation(tag_levels = "a")
save_fig(p, "fig/SuppFig16_reference_bias", 183, 222)

# numbers for the legend and the text
cat("panel a, pooled values (%):\n"); print(rb %>% select(panel, route, cls, estimate, ci_lo, ci_hi) %>% arrange(panel, desc(cls), desc(route)), n = 64)
cat("panel b, pooled differences (percentage points) and libraries above zero:\n"); print(pool %>% mutate(n_pos = ifelse(metric == "alt37_fraction", n_pos, NA)) %>% select(panel, pair, cls, diff_a_minus_b, ci_lo, ci_hi, n_pos) %>% arrange(panel, desc(pair), desc(cls)) %>% mutate(pair = sub("\n", " ", pair)), n = 48)
cat("panel c, reads per genotype:\n"); print(rf %>% select(lift, class, allele, fate, n_gt, reads, reads_direct, per_gt) %>% arrange(lift, match(class, names(gt_lab)), allele, fate), n = 24, width = 200)
cat("Supplementary Fig. 16 done\n")
