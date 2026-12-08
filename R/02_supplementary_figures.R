source("R/theme_adna.R")
set.seed(20261202)
arm_lab <- c(chm13_to_hs37d5 = "CHM13 → GRCh37", cn1_to_hs37d5 = "CN1 → GRCh37", chm13_to_grch38 = "CHM13 → GRCh38", cn1_to_grch38 = "CN1 → GRCh38")
srcof <- function(a) ifelse(grepl("^chm13", a), "T2T-CHM13", "T2T-CN1")
lt_cols <- c("Exome capture" = "#1B7837", "Untreated shotgun" = "#762A83", "GRCh37-ordered export (sensitivity)" = "#B0B0B0")

# ===== Supplementary Fig. 1: authentication and QC =====
qc <- rd(wbs("libraries_QC")) %>% mutate(type = case_when(grepl("^Brazil", sample) ~ "GRCh37-ordered export (sensitivity)", sample == "Enoque65" ~ "Untreated shotgun", TRUE ~ "Exome capture"),
        sample = fct_reorder(sample, CtoT_5p_pos1))
s1a <- qc %>% select(sample, type, `5′ C→T` = CtoT_5p_pos1, `3′ G→A` = GtoA_3p_pos1) %>% pivot_longer(3:4) %>%
  ggplot(aes(100 * value, sample, colour = type, shape = name)) + geom_point(size = 1.2) + scale_shape_manual(values = c(16, 1), name = NULL, guide = guide_legend(order = 2)) +
    scale_colour_manual(values = lt_cols, name = NULL, guide = guide_legend(order = 1)) +  # fixed legend order (it varied between runs)
  labs(x = "Terminal misincorporation (%)", y = NULL, title = "5′ C→T: low in the exomes,\nhigh in the untreated shotgun library")
s1b <- ggplot(qc, aes(median_fragment_len, sample, colour = type)) + geom_point(size = 1.2) + scale_colour_manual(values = lt_cols, guide = "none") + labs(x = "Median fragment length (bp)", y = NULL, title = "Fragment length") + theme(axis.text.y = element_blank())
s1c <- ggplot(qc, aes(100 * dup_rate, sample, colour = type)) + geom_point(size = 1.2) + scale_colour_manual(values = lt_cols, guide = "none") + labs(x = "Duplicate rate (%)", y = NULL, title = "Duplicate rate") + theme(axis.text.y = element_blank())
s1d <- ggplot(qc, aes(dedup_mapq25_reads, sample, colour = type)) + geom_vline(xintercept = 1e6, linetype = 2, linewidth = 0.25, colour = "grey50") + geom_point(size = 1.2) + scale_x_log10(labels = label_number(scale_cut = cut_short_scale())) +
  scale_colour_manual(values = lt_cols, guide = "none") + labs(x = "Deduplicated MAPQ ≥ 25 reads", y = NULL, title = "Unique reads (dashed: 1 M)") + theme(axis.text.y = element_blank())
s1 <- (s1a | s1b | s1c | s1d) + plot_layout(guides = "collect", widths = c(1.3, 1, 1, 1)) + plot_annotation(tag_levels = "a") & theme(legend.position = "bottom")
save_fig(s1, "fig/SuppFig1_QC", 183, 95)

# ===== Supplementary Fig. 2: yield, indels, seed validation =====
yl <- rd(wbs("yield_by_arm")) %>% filter(set == "primary_raw")
base <- yl %>% filter(arm == "hs37d5") %>% select(sample, b = pct_mapq25)
y2 <- yl %>% filter(arm != "hs37d5") %>% left_join(base, by = "sample") %>% mutate(d = pct_mapq25 - b,
        arm = factor(recode(arm, grch38 = "GRCh38", chm13 = "CHM13", cn1 = "CN1", chm13_to_hs37d5 = "CHM13 → GRCh37", cn1_to_hs37d5 = "CN1 → GRCh37", chm13_to_grch38 = "CHM13 → GRCh38", cn1_to_grch38 = "CN1 → GRCh38"),
                     levels = c("GRCh38", "CHM13", "CN1", "CHM13 → GRCh37", "CN1 → GRCh37", "CHM13 → GRCh38", "CN1 → GRCh38")),
        src = case_when(grepl("CN1", arm) ~ "T2T-CN1", grepl("CHM13", arm) ~ "T2T-CHM13", TRUE ~ "GRCh38"))
s2a <- ggplot(y2, aes(arm, d, colour = src)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") + geom_quasirandom(size = 0.6, width = 0.25, alpha = 0.8) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.25, colour = "black") + scale_colour_manual(values = c(ref_cols[c("GRCh38", "T2T-CHM13", "T2T-CN1")]), guide = "none") +
  labs(x = NULL, y = "MAPQ ≥ 25 yield vs direct GRCh37\n(percentage points)", title = "Confident-read yield differs by < 0.4 points between arms (n = 24)") + theme(axis.text.x = element_text(angle = 30, hjust = 1))
pp <- rd("fig_data/divergence_paired.tsv") %>% filter(set == "primary_raw", metric == "indels", baseline == "hs37d5") %>% mutate(ref = factor(ref_short[reference], levels = ref_short[c("grch38", "chm13", "cn1")]))
s2b <- ggplot(pp, aes(ref, rel_change_pct, colour = ref)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") + geom_quasirandom(size = 0.7, width = 0.2) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.25, colour = "black") + scale_colour_manual(values = ref_cols, guide = "none") +
  labs(x = NULL, y = "Indels per read vs GRCh37 (%)", title = "Indel rate follows the same order")
sd <- bind_rows(rd(wbs("seed_validation")) %>% mutate(sample = paste(sample, "(pilot)")),
                rd(wbs("seed_untreated")) %>% transmute(sample = "Enoque65 (untreated)", ref = reference, pct_change))
sd <- sd %>% mutate(ref = factor(c(hs37d5 = "GRCh37", grch38 = "GRCh38", chm13 = "CHM13", cn1 = "CN1")[ref], levels = c("GRCh37", "GRCh38", "CHM13", "CN1")))  # pilot libraries were not run on GRCh38
s2c <- ggplot(sd, aes(ref, pct_change, colour = sample)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") + geom_point(size = 1.3, position = position_dodge(width = 0.4)) +
  scale_colour_met_d("Egypt") + labs(colour = NULL, x = NULL, y = "MAPQ ≥ 25 reads, −l 32 vs −l 1024 (%)", title = "Same seeding effect on each reference\ntested; untreated reads lose 0.5%") + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
s2 <- (s2a | s2b | s2c) + plot_layout(widths = c(1.6, 1, 1)) + plot_annotation(tag_levels = "a")
save_fig(s2, "fig/SuppFig2_yield_indels_seed", 183, 75)

# ===== Supplementary Fig. 3: coverage details and negative results =====
cs <- rd("fig_data/cov_supp.tsv") %>% mutate(arm = factor(arm_lab[test_arm], levels = arm_lab), src = srcof(test_arm))
s3a <- cs %>% filter(region == "cds", metric %in% c("bp_ge1x", "bp_ge3x", "bp_ge10x")) %>% mutate(metric = factor(recode(metric, bp_ge1x = "≥1×", bp_ge3x = "≥3×", bp_ge10x = "≥10×"), levels = c("≥1×", "≥3×", "≥10×"))) %>%
  ggplot(aes(metric, median_rel_diff_pct, colour = src)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_pointrange(aes(ymin = rel_ci95_low, ymax = rel_ci95_high), size = 0.15, linewidth = 0.3, position = position_dodge(width = 0.4)) + facet_wrap(~arm, nrow = 1) + scale_colour_manual(values = src_cols, guide = "none") +
  labs(x = "CDS depth threshold", y = "CDS bases covered vs direct (%)", title = "Median CDS breadth change is below 0.25% at every depth threshold (CN1 lifts 0.11–0.23%, CHM13 → GRCh37 0.03–0.04%, CHM13 → GRCh38 ≈ 0)")
s3b <- cs %>% filter(region %in% c("chrX_PAR", "chrY", "chrX"), metric == "bp_ge1x") %>% mutate(region = recode(region, chrX_PAR = "chrX PAR", chrX = "chrX (all)")) %>%
  ggplot(aes(arm, median_rel_diff_pct, colour = src)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_pointrange(aes(ymin = rel_ci95_low, ymax = rel_ci95_high), size = 0.15, linewidth = 0.3) + facet_wrap(~region, nrow = 1, scales = "free_y") + scale_colour_manual(values = src_cols, guide = "none") +
  scale_x_discrete(labels = c("CHM13 → GRCh37" = "CHM13→37", "CN1 → GRCh37" = "CN1→37", "CHM13 → GRCh38" = "CHM13→38", "CN1 → GRCh38" = "CN1→38")) +
  labs(x = "Lift route (→37 GRCh37, →38 GRCh38)", y = "Bases covered ≥1× vs direct (%)", title = "chrY breadth falls in every lifted arm;\nchrX PAR in two of four") + theme(axis.text.x = element_text(angle = 50, hjust = 1))
s3c <- cs %>% filter(region %in% c("false_dup_correct_copy", "false_dup_incorrect_copy", "collapsed_dup_FP"), metric == "bp_ge1x") %>%
  mutate(region = recode(region, false_dup_correct_copy = "False dup.,\ncorrect copy", false_dup_incorrect_copy = "False dup.,\nincorrect copy", collapsed_dup_FP = "Collapsed\ndup.")) %>%
  ggplot(aes(region, median_rel_diff_pct, colour = src)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_pointrange(aes(ymin = rel_ci95_low, ymax = rel_ci95_high), size = 0.15, linewidth = 0.3, position = position_dodge(width = 0.4)) + scale_colour_manual(values = src_cols, name = "Lifted from") +
  labs(x = NULL, y = "Bases covered ≥1× vs direct GRCh38 (%)", title = "GRCh38 assembly errors: reads return\nto the correct copy") + theme(legend.position = "bottom")
db <- rd("fig_data/cov_direct_builds.tsv") %>% filter(metric == "bp_ge1x") %>% mutate(cmp = paste0(ref_short[test_arm], "\nvs ", ref_short[ref_arm]))
s3d <- ggplot(db, aes(fct_reorder(cmp, median_rel_diff_pct), median_rel_diff_pct)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_pointrange(aes(ymin = rel_ci95_low, ymax = rel_ci95_high), size = 0.15, linewidth = 0.3, colour = "grey20") + coord_flip() +
  labs(x = NULL, y = "Difference in bases covered ≥1× (%)", title = "Direct mappings: T2T references cover\n0.2–0.6% more bases; CN1 ≈ CHM13")
s3 <- (s3a / (s3b | s3c | s3d) ) + plot_layout(heights = c(1, 1.25)) + plot_annotation(tag_levels = "a")
save_fig(s3, "fig/SuppFig3_coverage", 183, 150)

# ===== Supplementary Fig. 4: simulation S1 (mapping accuracy) =====
m <- rd("fig_data/sim_s1_accuracy.tsv") %>% mutate(arm2 = factor(recode(arm, direct_hs37d5 = "Direct GRCh37", chm13_to_hs37d5 = "CHM13 → GRCh37", cn1_to_hs37d5 = "CN1 → GRCh37"), levels = c("Direct GRCh37", "CHM13 → GRCh37", "CN1 → GRCh37")),
       damage = factor(recode(damage_level, none = "No damage", user = "Exome-like profile", untreated = "Untreated profile"), levels = c("No damage", "Exome-like profile", "Untreated profile")))
ac <- c("Direct GRCh37" = "#8A8F98", "CHM13 → GRCh37" = "#0072B2", "CN1 → GRCh37" = "#D55E00")
s4a <- m %>% filter(read_length_bin_bp == "all", stratum == "all") %>% ggplot(aes(error_rate_pct, sensitivity_pct, colour = arm2)) + geom_path(linewidth = 0.3) + geom_point(aes(shape = factor(mapq_min)), size = 1.1) +
  facet_wrap(~damage, nrow = 1) + scale_x_log10() + scale_colour_manual(values = ac, name = NULL, guide = guide_legend(order = 1)) +
    scale_shape_manual(values = c(1, 2, 16, 17), name = "MAPQ ≥", guide = guide_legend(order = 2)) +  # fixed legend order (it varied between runs)
  labs(x = "Incorrect placements among aligned reads (%)", y = "Correctly placed reads (%)", title = "All contigs: lifted arms trade ≈ 0.3 points of sensitivity (decoy reads) and a higher error rate")
s4b <- m %>% filter(read_length_bin_bp != "all", stratum == "all", mapq_min == 25) %>% mutate(bin = factor(read_length_bin_bp, levels = c("30-39", "40-49", "50-59", "60-79", "80-99", ">=100"), labels = c("30–39", "40–49", "50–59", "60–79", "80–99", "≥100"))) %>%
  ggplot(aes(bin, sensitivity_pct, colour = arm2, group = arm2)) + geom_line(linewidth = 0.3) + geom_point(size = 0.9) + facet_wrap(~damage, nrow = 1) + scale_colour_manual(values = ac, guide = "none") +
  labs(x = "Read length (bp)", y = "Correctly placed, MAPQ ≥ 25 (%)", title = "Fragment length, not the route, sets sensitivity") + theme(axis.text.x = element_text(angle = 35, hjust = 1))
s4c <- m %>% filter(read_length_bin_bp != "all", stratum == "all", mapq_min == 25) %>% mutate(bin = factor(read_length_bin_bp, levels = c("30-39", "40-49", "50-59", "60-79", "80-99", ">=100"), labels = c("30–39", "40–49", "50–59", "60–79", "80–99", "≥100"))) %>%
  ggplot(aes(bin, error_rate_pct, colour = arm2, group = arm2)) + geom_line(linewidth = 0.3) + geom_point(size = 0.9) + facet_wrap(~damage, nrow = 1) + scale_y_log10() + scale_colour_manual(values = ac, guide = "none") +
  labs(x = "Read length (bp)", y = "Incorrect, MAPQ ≥ 25 (%)", title = "Lifted arms have a higher error rate at every read length (CN1 lift > CHM13 lift > direct)") + theme(axis.text.x = element_text(angle = 35, hjust = 1))
s4 <- (s4a / s4b / s4c) + plot_annotation(tag_levels = "a") & theme(legend.position = "right")
save_fig(s4, "fig/SuppFig4_simulation_mapping", 183, 170)

# ===== Supplementary Fig. 5: simulation S2 (variants) and S3 (cost) =====
v <- rd("fig_data/sim_s2_accuracy.tsv") %>% filter(ancientiser == "gargammel", damage_level == "user", depth_label == "full", truthset == "v4.2.1_x_cds50", stratum == "all", vtype == "SNV+INDEL", !grepl("^direct", arm)) %>%
  mutate(callset = factor(recode(callset, projectqc = "Project QC (literal)", projectqc_nodepth = "Project QC, no depth rule", qual30 = "QUAL ≥ 30"), levels = c("Project QC (literal)", "Project QC, no depth rule", "QUAL ≥ 30")),
         arm = factor(arm_lab[arm], levels = arm_lab), src = srcof(names(arm_lab)[match(arm, arm_lab)]))
s5a <- ggplot(v, aes(arm, rel_change_errors_vs_direct_pct, colour = src, shape = match_level)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_pointrange(aes(ymin = rel_change_ci95_lo_pct, ymax = rel_change_ci95_hi_pct), size = 0.15, linewidth = 0.3, position = position_dodge(width = 0.5)) + facet_wrap(~callset, nrow = 1) +
  scale_colour_manual(values = src_cols, guide = "none") + scale_shape_manual(values = c(allele = 16, genotype = 1), name = "Match") +
  labs(x = NULL, y = "Variant errors vs direct (%)", title = "46.6× exome-like HG002 exome: the result depends on the call set (literal depth rule: null on GRCh37, threshold artefact on GRCh38)") + theme(axis.text.x = element_text(angle = 35, hjust = 1))
st <- rd("fig_data/sim_s2_strata.tsv") %>% filter(!is.na(rel_change_ci95_lo_pct), n_truth >= 500) %>% mutate(stratum = str_replace(stratum, "cds_x_", ""), arm = factor(arm_lab[arm], levels = arm_lab), src = srcof(names(arm_lab)[match(arm, arm_lab)]),
        stratum = recode(stratum, notdifficult = "Not difficult", alldifficult = "All difficult", gc_lt25_or_gt65 = "Extreme GC", tandemrepeats_homopolymers = "Tandem repeats", lowmappability = "Low mappability", segdups = "Segmental dup.", lowmap_or_segdup = "Low map. or segdup", CMRG_smallvar_benchmark_regions = "CMRG benchmark"))
s5b <- ggplot(st, aes(rel_change_errors_vs_direct_pct, stratum, colour = src)) + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_pointrange(aes(xmin = rel_change_ci95_lo_pct, xmax = rel_change_ci95_hi_pct), size = 0.15, linewidth = 0.3, position = position_dodge(width = 0.5)) + facet_wrap(~ifelse(coord == "hs37d5", "GRCh37", "GRCh38")) +
  scale_colour_manual(values = src_cols, name = "Lifted from") + labs(x = "Variant errors vs direct (%), CDS ∩ stratum", y = NULL, title = "Error reduction concentrates in low-mappability and duplicated CDS") + theme(legend.position = "bottom")
rt <- rd("fig_data/sim_runtime.tsv") %>% filter(kind == "measured") %>% mutate(grp = ifelse(grepl("^map", step), "Mapping (bwa aln + samse)", "Lift"),
        lab = step %>% str_replace("map_(.*)__.*", "\\1") %>% str_replace("lift_(.*)__(.*)", "\\1"), part = str_replace(step, ".*__", ""))
rm <- rt %>% filter(grp != "Lift") %>% group_by(lab) %>% summarise(cpu = sum(cpu_s)) %>% mutate(what = "Mapping")
rl <- rt %>% filter(grp == "Lift") %>% transmute(lab, cpu = cpu_s, what = recode(part, leviosam2_lift_only = "Lift only", wrapper_deferred_from_direct = "aDNA wrapper", wrapper_realign_deferred = "Wrapper + re-alignment"))
rr <- bind_rows(rm %>% mutate(lab = ref_short[lab]), rl %>% mutate(lab = arm_lab[lab])) %>% mutate(lab = factor(lab, levels = c(ref_short, arm_lab)), what = factor(what, levels = c("Mapping", "Lift only", "aDNA wrapper", "Wrapper + re-alignment")))
s5c <- ggplot(rr, aes(lab, cpu / 60, fill = what)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) + scale_fill_manual(values = c("Mapping" = "#4D4D4D", "Lift only" = "#C7E9C0", "aDNA wrapper" = "#41AB5D", "Wrapper + re-alignment" = "#00441B"), name = NULL) +
  labs(x = NULL, y = "CPU minutes per 2 M reads", title = "The lift costs 8–9% of T2T mapping CPU") + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")
s5 <- (s5a / (s5b | s5c)) + plot_layout(heights = c(1, 1.2)) + plot_annotation(tag_levels = "a")
save_fig(s5, "fig/SuppFig5_simulation_variants_cost", 183, 160)

# ===== Supplementary Fig. 6: variants, CHM13 vs GRCh37 classes =====
cl <- rd("fig_data/var_chm13_vs_hs37d5_classes.tsv") %>% filter(class != "ALL", class != "shared") %>% pivot_wider(names_from = metric, values_from = value) %>%
  mutate(class = recode(class, reference_allele_flip = "Reference carries\nthe called allele", paralogue_segdup = "Paralogue /\nsegmental dup.", absent_sequence = "Sequence absent\nfrom other assembly", not_liftable = "Not liftable", other = "Other"),
         direction = recode(direction, CHM13_high_tier_sites = "CHM13-only sites", hs37d5_direct_high_tier_sites = "GRCh37-only sites"))
s6a <- ggplot(cl, aes(n_sites, fct_reorder(class, n_sites), fill = direction)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) + scale_x_log10(labels = label_comma()) +
  scale_fill_manual(values = c("CHM13-only sites" = "#0072B2", "GRCh37-only sites" = "#8A8F98"), name = NULL) + labs(x = "High-tier sites (log scale)", y = NULL, title = "Why CHM13 and GRCh37 call sets differ (47,208 sites shared)") + theme(legend.position = "bottom")
s6a$layers[[1]] <- geom_point(aes(colour = direction), size = 1.6, position = position_dodge(width = 0.6))
s6a <- s6a + scale_colour_manual(values = c("CHM13-only sites" = "#0072B2", "GRCh37-only sites" = "#8A8F98"), name = NULL) + guides(fill = "none")
s6b <- ggplot(cl, aes(pct_known_1kg, fct_reorder(class, n_sites), colour = direction)) + geom_point(size = 1.6, position = position_dodge(width = 0.6)) + scale_colour_manual(values = c("CHM13-only sites" = "#0072B2", "GRCh37-only sites" = "#8A8F98"), guide = "none") +
  scale_x_continuous(limits = c(0, 100)) + labs(x = "Known in 1000 Genomes (%)", y = NULL, title = "Allele-flip sites are known polymorphisms (93–97%);\nparalogue-class sites are known less often (28–50%)") + theme(axis.text.y = element_blank())
s6 <- (s6a | s6b) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") & theme(legend.position = "bottom")
save_fig(s6, "fig/SuppFig6_variants_classes", 150, 70)

# ===== Supplementary Fig. 7: MHC per library =====
r <- rd("fig_data/mhc_region_by_arm.tsv") %>% filter(region == "MHC")
b38 <- r %>% filter(arm == "grch38") %>% select(library, b = reads_conf_dedup)
r7 <- r %>% filter(arm %in% c("chm13", "cn1", "chm13_to_grch38", "cn1_to_grch38")) %>% left_join(b38, by = "library") %>% mutate(d = 100 * (reads_conf_dedup / b - 1),
        arm = factor(recode(arm, chm13 = "CHM13 native", cn1 = "CN1 native", chm13_to_grch38 = "CHM13 → GRCh38", cn1_to_grch38 = "CN1 → GRCh38"), levels = c("CHM13 native", "CN1 native", "CHM13 → GRCh38", "CN1 → GRCh38")), src = ifelse(grepl("CHM13", arm), "T2T-CHM13", "T2T-CN1"))
s7a <- ggplot(r7, aes(arm, d, colour = src)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") + geom_quasirandom(size = 0.7, width = 0.2) + stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.25, colour = "black") +
  scale_colour_manual(values = src_cols, guide = "none") + labs(x = NULL, y = "Confident MHC reads vs direct GRCh38 (%)", title = "MHC reads per library (n = 24)") + theme(axis.text.x = element_text(angle = 30, hjust = 1))
mm <- rd("fig_data/mhc_mismatch_by_arm.tsv")
rs <- unique(mm$readset); shared <- rs[grepl("all_8|shared|all8|confident_in_all", rs)][1]; if (is.na(shared)) shared <- rs[length(rs)]
m38 <- mm %>% filter(readset == shared, arm == "grch38") %>% select(library, b = mm_other_per_aligned_base)
m7 <- mm %>% filter(readset == shared, arm %in% c("chm13", "cn1", "chm13_to_grch38", "cn1_to_grch38")) %>% left_join(m38, by = "library") %>% mutate(d = 100 * (mm_other_per_aligned_base / b - 1),
        arm = factor(recode(arm, chm13 = "CHM13 native", cn1 = "CN1 native", chm13_to_grch38 = "CHM13 → GRCh38", cn1_to_grch38 = "CN1 → GRCh38"), levels = c("CHM13 native", "CN1 native", "CHM13 → GRCh38", "CN1 → GRCh38")), src = ifelse(grepl("CHM13", arm), "T2T-CHM13", "T2T-CN1"))
s7b <- ggplot(m7, aes(arm, d, colour = src)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") + geom_quasirandom(size = 0.7, width = 0.2) + stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.25, colour = "black") +
  scale_colour_manual(values = src_cols, guide = "none") + labs(x = NULL, y = "Non-damage mismatch rate vs direct GRCh38 (%)\n(reads confident in all arms)", title = "In the MHC, CHM13 fits better and CN1 worse than GRCh38") + theme(axis.text.x = element_text(angle = 30, hjust = 1))
nd <- rd(wbs("mhc_nodefer_paired"))
s7 <- (s7a | s7b) + plot_annotation(tag_levels = "a")
save_fig(s7, "fig/SuppFig7_MHC", 150, 80)

# ===== Supplementary Fig. 8: sequence absent from GRCh37 =====
ns <- rd(wbs("newseq_per_library")) %>% filter(set == "primary_raw", grepl("chain gaps", region_set)) %>% mutate(ref = ref_short[reference], region_set = str_replace(region_set, " \\(chain gaps >=5kb\\)", "") %>% str_replace("absent_", "absent from ") %>% str_replace("hs37d5", "GRCh37") %>% str_replace("grch38", "GRCh38") %>% str_replace("chm13", "CHM13") %>% str_replace("cn1", "CN1"))
s8a <- ggplot(ns, aes(region_set, pct_of_confident, colour = ref)) + geom_quasirandom(size = 0.7, width = 0.2) + scale_y_log10() + scale_colour_manual(values = ref_cols, name = "Mapped to") + facet_wrap(~ref, scales = "free_x") +
  labs(x = NULL, y = "Confident reads in the sequence (%)", title = "0.1–1% of confident CHM13 reads fall in sequence absent from GRCh37 (n = 24)") + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
nc <- rd(wbs("newseq_classes")) %>% filter(reference == "CHM13") %>% mutate(grp = case_when(grepl("^censat", seq_class) ~ "Satellite / centromeric", seq_class == "CDS" ~ "CDS", seq_class == "gene (non-CDS)" ~ "Gene (non-CDS)", seq_class == "segdup" ~ "Segmental dup.", TRUE ~ "Other"),
        status = recode(status, gained_both = "Unplaceable in GRCh37 and GRCh38", gained_grch38_only = "Unplaceable in GRCh38 only", gained_hs37d5_only = "Unplaceable in GRCh37 only", placed_in_GRC_chromosome = "Placed on a GRC chromosome", placed_in_GRC_decoy = "Placed on the hs37d5 decoy")) %>%
  group_by(grp, status) %>% summarise(reads = sum(dedup_reads), .groups = "drop")
s8b <- ggplot(nc, aes(reads / 1e3, fct_reorder(grp, reads, sum), fill = status)) + geom_col(width = 0.7) + scale_fill_met_d("Hokusai3") +
  labs(fill = "Fate of the same reads on GRC", x = "Deduplicated reads (thousands, 26 libraries pooled)", y = NULL, title = "CHM13 sequence absent from GRCh37: mostly satellite; a quarter\nof its reads are placed on GRC chromosomes") + theme(legend.position = "right")
s8 <- (s8a / s8b) + plot_annotation(tag_levels = "a")
save_fig(s8, "fig/SuppFig8_new_sequence", 170, 130)

# ===== Supplementary Fig. 9: library groups / sensitivity arm =====
g <- rd("fig_data/cov_groups.tsv") %>% mutate(arm = factor(arm_lab[test_arm], levels = arm_lab), grp = recode(library_group, exome23 = "23 exomes (median)", shotgun_Enoque65 = "Enoque65 shotgun", sensitivity_Brazil2 = "Brazil2 (export)", sensitivity_Brazil12 = "Brazil12 (export)"),
        region = recode(region, `primary_chr1-22_X_Y` = "Genome", cds = "CDS", lowmappability = "Low mappability", segdups = "Segmental dup."))
s9 <- ggplot(g, aes(arm, median_rel_diff_pct, colour = grp, shape = grp)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") + geom_point(size = 1.4, position = position_dodge(width = 0.5)) + facet_wrap(~region, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = c("23 exomes (median)" = "#1B7837", "Enoque65 shotgun" = "#762A83", "Brazil2 (export)" = "#B0B0B0", "Brazil12 (export)" = "#6E6E6E"), name = NULL) + scale_shape_manual(values = c("23 exomes (median)" = 16, "Enoque65 shotgun" = 17, "Brazil2 (export)" = 1, "Brazil12 (export)" = 2), name = NULL) +
  labs(x = NULL, y = "Bases covered ≥1× vs direct (%)", title = "CN1-lift gains replicate in the shotgun genome; CHM13 → GRCh38 differs in difficult strata; exports (sensitivity arm) are provisional") + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom", plot.margin = margin(3, 4, 2, 14))
save_fig(s9, "fig/SuppFig9_library_groups", 183, 75)
cat("supp done\n")
