source("R/theme_adna.R")
set.seed(20261202)
# ---------------- a: study design schematic ----------------
box <- function(x, y, w, h, lab, fill = "white", col = "grey25", size = 1.85, fc = "grey10", fontface = "plain")
  list(annotate("rect", xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2, fill = fill, colour = col, linewidth = 0.25),
       annotate("text", x = x, y = y, label = lab, size = size, colour = fc, family = fam, lineheight = 0.92, fontface = fontface))
arr <- function(x, y, xend, yend, col = "grey35", lt = 1) annotate("segment", x = x, y = y, xend = xend, yend = yend, colour = col, linewidth = 0.3, linetype = lt, arrow = arrow(length = unit(1.1, "mm"), type = "closed"))
refy <- c(4.15, 3.05, 1.95, 0.85)
refs <- c("GRCh37 (hs37d5)", "GRCh38", "T2T-CHM13", "T2T-CN1")
pa <- ggplot() + coord_cartesian(xlim = c(0, 12), ylim = c(0.25, 4.75), expand = FALSE) + theme_void(base_family = fam) +
  box(1.25, 2.5, 2.4, 4.3, "Ancient Indigenous\nAmerican DNA\n\n23 exome captures\n(USER-treated)\n\n1 shotgun genome\n(untreated)\n\n2.19 B reads", fill = "#F2F2F2") +
  arr(2.5, 2.5, 2.95, 2.5) +
  box(3.95, 2.5, 1.9, 2.2, "Adapter trimming\n\nbwa aln\n(aDNA settings)\n\nMAPQ ≥ 25") +
  lapply(seq_along(refs), function(i) list(arr(4.95, 2.5, 5.45, refy[i], col = ref_cols[refs[i]]),
         box(6.5, refy[i], 2.0, 0.78, refs[i], fill = alpha(ref_cols[refs[i]], 0.18), col = ref_cols[refs[i]], fontface = "bold"))) +
  arr(7.55, 1.95, 8.75, 3.55, col = ref_cols["T2T-CHM13"]) + arr(7.55, 0.85, 8.75, 3.35, col = ref_cols["T2T-CN1"]) +
  arr(7.55, 4.15, 8.75, 3.85, col = ref_cols["GRCh37 (hs37d5)"], lt = 2) + arr(7.55, 3.05, 8.75, 3.7, col = ref_cols["GRCh38"], lt = 2) +
  annotate("label", x = 8.0, y = 2.2, label = "levioSAM2\naDNA lift", size = 1.75, family = fam, colour = "grey15", lineheight = 0.9, label.size = 0, fill = "white", label.padding = unit(0.05, "lines")) +
  box(10.4, 3.7, 2.9, 1.15, "GRC coordinates\ngnomAD · AADR · capture panels", fill = "white") +
  box(10.4, 1.45, 2.9, 2.1, "Evaluation\nbreadth · depth · divergence\nsimulation (gargammel, GIAB)\nvariants · MHC\npipeline survey", fill = "#FBF3EE", col = "#D55E00") +
  labs(title = "Same reads mapped to four references; T2T alignments lifted into GRC coordinates") +
  theme(plot.title = element_text(size = base_pt, family = fam, margin = margin(b = 2)), plot.title.position = "plot", plot.tag = element_text(size = base_pt + 2.5, face = "bold", family = fam), plot.margin = margin(3, 3, 2, 3))

# ---------------- b: divergence (ggstatsplot) ----------------
pp <- rd("fig_data/divergence_paired.tsv") %>% filter(set == "primary_raw", baseline == "hs37d5", metric == "other_mm") %>%
  mutate(ref = factor(ref_short[reference], levels = ref_short[c("grch38", "chm13", "cn1")]))
fr <- friedman.test(rel_change_pct ~ ref | sample, data = pp)
kw <- unname(fr$statistic) / (24 * (3 - 1))
pb <- ggwithinstats(pp, x = ref, y = rel_change_pct, type = "nonparametric", pairwise.display = "none", results.subtitle = FALSE,
                    bf.message = FALSE, centrality.plotting = TRUE, ggtheme = theme_adna(),
                    centrality.label.args = list(size = 1.75, nudge_x = 0.42, segment.linetype = 0, label.size = 0.12, label.padding = unit(0.08, "lines"), family = fam),
                    centrality.point.args = list(size = 2.2, colour = "black"),
                    point.args = list(size = 1, alpha = 0.7, stroke = 0), point.path.args = list(alpha = 0.18, linewidth = 0.2, colour = "grey40"),
                    violin.args = list(width = 0.5, alpha = 0.12, linewidth = 0.2), boxplot.args = list(width = 0.18, alpha = 0, linewidth = 0.25),
                    centrality.path.args = list(linewidth = 0.5, colour = "grey30", alpha = 0.6)) +
  scale_colour_manual(values = unname(ref_cols[levels(pp$ref)])) + scale_fill_manual(values = unname(ref_cols[levels(pp$ref)])) +
  geom_hline(yintercept = 0, linewidth = 0.25, linetype = 2, colour = "grey40") +
  scale_x_discrete(labels = function(x) sub(" \\(n = 24\\)", "", x)) +
  labs(x = NULL, y = "Non-damage mismatches\nper read vs GRCh37 (%)", title = "CN1 is the least divergent reference (deduplicated reads)",
       subtitle = sprintf("Friedman χ²(2) = %.1f, p = %.1e, Kendall's W = %.2f; n = 24 libraries", fr$statistic, fr$p.value, kw)) +
  theme(plot.subtitle = element_text(size = base_pt - 1.2, family = fam, colour = "grey30"), legend.position = "none")

# ---------------- c: breadth change by stratum (lifted vs direct GRC) ----------------
cv <- rd("fig_data/cov_lift_strata_breadth.tsv")
ord <- c("Genome (chr1–22, X, Y)", "CDS", "Not difficult", "Extreme GC", "Tandem repeats/homopolymers", "Segmental duplications", "CDS ∩ segdups",
         "Low mappability", "CDS ∩ low mappability", "KIR", "MHC", "CMRG genes", "chrX PAR", "chrY")
cv <- cv %>% filter(region_label %in% ord) %>% mutate(region_label = factor(region_label, levels = rev(ord)),
        lifted_from = factor(lifted_from, levels = c("T2T-CHM13", "T2T-CN1")), target = factor(target, levels = c("GRCh37", "GRCh38")))
tr <- function(x) sign(x) * log10(1 + abs(x) / 0.05)
itr <- function(y) sign(y) * 0.05 * (10^abs(y) - 1)
st <- scales::trans_new("slog", tr, itr)
pc <- ggplot(cv, aes(x = median_rel_diff_pct, y = region_label, colour = lifted_from, shape = target)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = 2.5, fill = "grey93") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_errorbarh(aes(xmin = rel_ci95_low, xmax = rel_ci95_high), height = 0, linewidth = 0.3, position = position_dodge(width = 0.75)) +
  geom_point(size = 1.15, position = position_dodge(width = 0.75), stroke = 0.35, fill = "white") +
  scale_x_continuous(trans = st, breaks = c(-30, -5, -1, -0.1, 0, 0.1, 1, 5, 30), labels = c("−30", "−5", "−1", "−0.1", "0", "0.1", "1", "5", "30")) +
  scale_colour_manual(values = src_cols, name = "Lifted from") + scale_shape_manual(values = c(GRCh37 = 16, GRCh38 = 21), name = "Into") +
  labs(x = "Bases covered ≥1× vs direct mapping (% change)", y = NULL,
       title = "Lifted vs direct mapping: CN1 lifts gain most in low-mappability\nand duplicated sequence; chrY loses in every arm") +
  theme(legend.position = "bottom", legend.box = "horizontal", legend.margin = margin(t = -2))

# ---------------- d: simulation, correct vs incorrect gains ----------------
sg <- rd("fig_data/sim_stratum_correct_incorrect.tsv") %>% filter(damage_level == "user", coord == "hs37d5",
        stratum %in% c("notdifficult", "cds", "cmrg_genes", "gc_lt25_or_gt65", "lowmappability", "segdups", "MHC")) %>%
  mutate(stratum = recode(stratum, notdifficult = "Not difficult", cds = "CDS", cmrg_genes = "CMRG genes", gc_lt25_or_gt65 = "Extreme GC",
                          lowmappability = "Low mappability", segdups = "Segmental dup.", MHC = "MHC", chrX_PAR = "chrX PAR"),
         stratum = factor(stratum, levels = rev(c("Not difficult", "CDS", "CMRG genes", "Extreme GC", "Low mappability", "Segmental dup.", "MHC", "chrX PAR"))),
         src = ifelse(grepl("^chm13", arm), "T2T-CHM13", "T2T-CN1")) %>%
  pivot_longer(c(d_correct, d_incorrect), names_to = "kind", values_to = "delta") %>%
  mutate(kind = recode(kind, d_correct = "Correct placements", d_incorrect = "Incorrect placements"),
         per10k = 1e4 * delta / n_reads)
pd_ <- ggplot(sg, aes(x = per10k, y = stratum, fill = src, alpha = kind)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = NA) +
  facet_wrap(~kind, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = src_cols, name = NULL) + scale_alpha_manual(values = c("Correct placements" = 1, "Incorrect placements" = 0.55), guide = "none") +
  labs(x = "Change vs direct GRCh37 (reads per 10,000 simulated)", y = NULL,
       title = "Simulated reads of known origin: gains in duplications include misplacements") +
  theme(legend.position = "bottom", legend.margin = margin(t = -2), panel.spacing = unit(6, "pt"))

# ---------------- e: variant errors vs depth (GIAB HG002 ancientised) ----------------
ds <- rd("fig_data/sim_s2_depth_series.tsv") %>% filter(callset == "qual30", coord == "hs37d5", arm != "direct_hs37d5") %>%
  mutate(src = ifelse(grepl("^chm13", arm), "T2T-CHM13", "T2T-CN1"),
         damage = factor(recode(damage_level, user = "USER-treated", untreated = "Untreated", none = "No damage"), levels = c("No damage", "USER-treated", "Untreated")))
pe <- ggplot(ds, aes(x = mean_target_depth_x, y = rel_change_errors_vs_direct_pct, colour = src)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_ribbon(aes(ymin = rel_change_ci95_lo_pct, ymax = rel_change_ci95_hi_pct, fill = src), colour = NA, alpha = 0.15) +
  geom_line(linewidth = 0.4) + geom_point(size = 0.9) +
  facet_wrap(~damage, nrow = 1) +
  scale_x_log10(breaks = c(2, 5, 10, 20, 47)) + scale_colour_manual(values = src_cols, name = NULL) + scale_fill_manual(values = src_cols, guide = "none") +
  labs(x = "Mean CDS depth (×)", y = "Change in variant errors\n(FP + FN) vs direct (%)", title = "GIAB HG002 exome reads given aDNA damage: lifting lowers variant errors at low depth") +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1), panel.spacing = unit(3, "pt"))

# ---------------- f: variant sites removed / added by lifting (GRCh37) ----------------
pv <- rd("fig_data/var_private_sites.tsv") %>% filter(build == "hs37d5") %>%
  mutate(src = factor(ifelse(grepl("chm13", comparison), "CHM13 → GRCh37", "CN1 → GRCh37"), levels = c("CN1 → GRCh37", "CHM13 → GRCh37")),
         dir = ifelse(grepl("^removed", site_set), "Removed by lift", "Added by lift"),
         cls = recode(contig_class, hs37d5_decoy_contig = "hs37d5 decoy", unplaced_or_unlocalized_contig = "Unplaced contigs", primary_chromosome = "Chromosomes"),
         signed = ifelse(dir == "Removed by lift", -n_sites, n_sites),
         cls = factor(cls, levels = c("hs37d5 decoy", "Unplaced contigs", "Chromosomes")))
lab_f <- pv %>% filter(cls == "Chromosomes") %>% mutate(lab = paste0(round(pct_known_1kg), "% known"))
tot_f <- pv %>% group_by(src, dir) %>% summarise(tot = sum(signed), .groups = "drop")
lab_f <- lab_f %>% left_join(tot_f, by = c("src", "dir"))
pf <- ggplot(pv, aes(y = src, x = signed, fill = cls)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.15) + geom_vline(xintercept = 0, linewidth = 0.25) +
  geom_text(data = lab_f, aes(label = lab, x = tot), hjust = ifelse(lab_f$signed > 0, -0.08, 1.08), size = 1.8, family = fam, colour = "grey15") +
  scale_fill_manual(values = c("Chromosomes" = "#4D4D4D", "Unplaced contigs" = "#A6A6A6", "hs37d5 decoy" = "#E3D7C3"), name = NULL, breaks = c("Chromosomes", "Unplaced contigs", "hs37d5 decoy")) +
  scale_x_continuous(labels = function(x) scales::label_comma()(abs(x)), limits = c(-4300, 7300), breaks = c(-2000, 0, 2000, 4000)) +
  annotate("text", x = c(-4200, 7200), y = 2.55, label = c("← removed by lift", "added by lift →"), hjust = c(0, 1), size = 1.8, family = fam, colour = "grey30") +
  labs(y = NULL, x = "High-tier variant sites (n)",
       title = "GRCh37 variant calls: 97% shared with direct mapping;\nthe lift removes decoy calls, CN1 adds mostly novel ones") +
  theme(legend.position = "bottom", legend.key.size = unit(5, "pt"), legend.margin = margin(t = -2), axis.text.y = element_text(colour = rev(src_cols)))

# ---------------- i: reads confident only after lifting or only after direct mapping ----------------
lo <- rd("fig_data/lift_only_reads.tsv") %>% mutate(side = recode(side, "Only after direct mapping" = "Only direct"), side = recode(side, "Only after lifting" = "Only lifted")) %>%
  mutate(route = factor(recode(lift, chm13_to_hs37d5 = "CHM13 → GRCh37", cn1_to_hs37d5 = "CN1 → GRCh37", chm13_to_grch38 = "CHM13 → GRCh38", cn1_to_grch38 = "CN1 → GRCh38"),
                        levels = rev(c("CHM13 → GRCh37", "CN1 → GRCh37", "CHM13 → GRCh38", "CN1 → GRCh38"))),
         side = factor(side, levels = c("Only lifted", "Only direct")),
         other_refs = factor(other_refs, levels = c("MAPQ ≥ 25 on another reference", "MAPQ < 25 on the three other references")),
         reads_M = reads / 1e6)
ln <- rd("fig_data/lift_only_reads_net.tsv") %>%
  mutate(route = factor(recode(lift, chm13_to_hs37d5 = "CHM13 → GRCh37", cn1_to_hs37d5 = "CN1 → GRCh37", chm13_to_grch38 = "CHM13 → GRCh38", cn1_to_grch38 = "CN1 → GRCh38"), levels = levels(lo$route)),
         lab = gsub("-", "−", sprintf("%s\nnet %+.2f M → %+.2f M", route, net / 1e6, net_sym / 1e6)))
lo <- lo %>% left_join(ln %>% select(route, lab), by = "route") %>% mutate(lab = factor(lab, levels = ln$lab[order(ln$route)]))
pg <- ggplot(lo, aes(x = reads_M, y = lab, fill = other_refs)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.15) +
  facet_wrap(~ side, nrow = 1) +
  scale_fill_manual(values = c("MAPQ ≥ 25 on another reference" = "grey72", "MAPQ < 25 on the three other references" = "#B2182B"), name = NULL) +
  scale_x_continuous(limits = c(0, 4.8), breaks = 0:4, expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Confident reads (millions, 24 libraries pooled)", y = NULL,
       title = "The CN1-lift read gain is reads that no other\nreference places confidently (net: before → after removal)") +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.key.size = unit(5, "pt"), legend.margin = margin(t = -2), strip.text = element_text(size = base_pt - 0.5), panel.spacing.x = unit(6, "pt"), axis.text.y = element_text(size = base_pt - 1, lineheight = 0.9))

# ---------------- h: MHC HLA genes ----------------
mg <- rd("fig_data/mhc_gene_arms.tsv") %>%
  mutate(arm = factor(recode(arm, grch38 = "GRCh38 direct", chm13_to_grch38 = "CHM13 → GRCh38 (standard)", chm13_to_grch38_nodefer_hd5 = "CHM13 → GRCh38 (no defer)",
                             chm13 = "CHM13 native", cn1 = "CN1 native"),
                      levels = c("GRCh38 direct", "CHM13 → GRCh38 (standard)", "CHM13 → GRCh38 (no defer)", "CHM13 native", "CN1 native")),
         gene = factor(gene, levels = c("HLA-A", "HLA-B", "HLA-C", "HLA-DRB1", "HLA-DRB3", "HLA-DRB5", "HLA-DQA1", "HLA-DQB1", "HLA-DPB1")))
base38 <- mg %>% filter(arm == "GRCh38 direct") %>% select(gene, base = reads)
mg <- mg %>% left_join(base38, by = "gene")
arm_cols <- c("GRCh38 direct" = "#56B4E9", "CHM13 → GRCh38 (standard)" = "#9ECAE9", "CHM13 → GRCh38 (no defer)" = "#3F7FB5", "CHM13 native" = "#0072B2", "CN1 native" = "#D55E00")
arm_shp <- c("GRCh38 direct" = 21, "CHM13 → GRCh38 (standard)" = 24, "CHM13 → GRCh38 (no defer)" = 25, "CHM13 native" = 16, "CN1 native" = 16)
ph <- ggplot(mg %>% filter(!is.na(reads)), aes(x = gene, y = reads, colour = arm, shape = arm, fill = arm)) +
  geom_point(size = 1.4, stroke = 0.35, position = position_dodge(width = 0.55)) +
  scale_colour_manual(values = arm_cols, name = NULL) + scale_fill_manual(values = alpha(arm_cols, 0.25), name = NULL) + scale_shape_manual(values = arm_shp, name = NULL) +
  scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = NULL, y = "Confident CDS reads\n(pooled, 24 libraries)", title = "MHC: CHM13 gains HLA-DQ reads natively; the standard lift does not keep them") +
  theme(axis.text.x = element_text(face = "italic", angle = 35, hjust = 1), legend.position = "right", legend.key.size = unit(5, "pt"))

# ---------------- i: HLA-DQA1 allele fraction depends on reference ----------------
dq <- rd("fig_data/mhc_dqa1_table4.tsv") %>% filter(rsid %in% c("rs3207966", "rs1047985", "rs1047993", "rs1047989")) %>%
  mutate(arm = factor(recode(arm, hs37d5 = "GRCh37 direct", chm13_to_hs37d5 = "CHM13 → GRCh37", chm13_to_hs37d5_nodefer_hd5 = "no-defer lift (hd 5)",
                             chm13_to_hs37d5_nodefer_hd15 = "no-defer lift (hd 15)", chm13 = "CHM13 native"),
                      levels = c("GRCh37 direct", "CHM13 → GRCh37", "no-defer lift (hd 5)", "no-defer lift (hd 15)", "CHM13 native")),
         n = reads_ancestral + reads_derived,
         lo = qbeta(0.025, reads_derived + 0.5, reads_ancestral + 0.5), hi = qbeta(0.975, reads_derived + 0.5, reads_ancestral + 0.5))
pi_ <- ggplot(dq, aes(x = arm, y = pooled_read_derived_fraction, group = rsid, colour = rsid)) +
  geom_hline(yintercept = 1, linetype = 2, linewidth = 0.25, colour = "grey50") +
  geom_line(linewidth = 0.35) + geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.12, linewidth = 0.3) +
  scale_colour_manual(values = c(rs3207966 = "#6A3D9A", rs1047985 = "#CC79A7", rs1047993 = "#009E73", rs1047989 = "#E69F00"), name = NULL) +
  scale_y_continuous(limits = c(0.3, 1.06), breaks = seq(0.4, 1, 0.2)) +
  annotate("text", x = "CHM13 native", y = 1.045, label = "published: fixed", hjust = 1, size = 1.8, family = fam, colour = "grey35") +
  labs(x = NULL, y = "Derived-allele read fraction\n(pooled, 23 exomes, 95% CI)", title = "<i>HLA-DQA1</i> allele fractions depend on the reference") +
  theme(plot.title = element_markdown(size = base_pt), axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right", legend.key.size = unit(5, "pt"))

# ---------------- j: pipeline survey ----------------
pm <- rd("fig_data/pipeline_matrix.tsv") %>% select(-category) %>% pivot_longer(-pipeline, names_to = "feature", values_to = "status") %>%
  mutate(pipeline = factor(pipeline, levels = rev(unique(pipeline))), feature = factor(feature, levels = c("Accepts custom FASTA", "Offers CHM13 (key/profile)", "Ships and tests CHM13", "Lift-over stage", "Pangenome graph")),
         status = factor(status, levels = c("yes", "partial", "no", "not documented", "n/a")))
pj <- ggplot(pm, aes(x = feature, y = pipeline, fill = status)) + geom_tile(colour = "white", linewidth = 0.5) +
  scale_fill_manual(values = c(yes = "#009E73", partial = "#F0E442", no = "#B2182B", `not documented` = "#D9D9D9", `n/a` = "white"), name = NULL, drop = FALSE) +
  scale_x_discrete(position = "top", labels = c("Accepts custom FASTA" = "Custom\nFASTA", "Offers CHM13 (key/profile)" = "CHM13\noffered", "Ships and tests CHM13" = "CHM13\ntested", "Lift-over stage" = "Lift-\nover", "Pangenome graph" = "Graph\nreference")) +
  labs(x = NULL, y = NULL, title = "No aDNA pipeline tests CHM13 or has a lift-over stage") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x.top = element_text(size = base_pt - 1, vjust = 0, lineheight = 0.85),
        axis.text.y = element_text(size = base_pt - 1), legend.position = "right", legend.key.size = unit(5, "pt"), legend.text = element_text(size = base_pt - 1))

# ---------------- assemble ----------------
r1 <- (free(pa) | pb) + plot_layout(widths = c(0.63, 0.37))
r2 <- (pc | pd_) + plot_layout(widths = c(0.46, 0.54))
r3 <- (pe | pf) + plot_layout(widths = c(0.55, 0.45))
r4 <- (ph | pi_) + plot_layout(widths = c(0.58, 0.42))
r5 <- (pg | pj) + plot_layout(widths = c(0.42, 0.58))
fig <- (r1 / r2 / r3 / r4 / r5) + plot_layout(heights = c(0.85, 1.3, 0.85, 1, 1.25)) + plot_annotation(tag_levels = "a")
save_fig(fig, "fig/Figure1", 183, 247)
cat("done\n")
