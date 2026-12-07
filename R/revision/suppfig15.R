source("R/theme_adna.R")
# Supplementary Fig. 15: lift of reads simulated from CN1 v1.0.1 (revision track E).
# a, error rate of confident placements per arm and stratum; b, reads confident only after the lift, by outcome.
# Inputs: analysis/revision/E/tables/cn1_chain_validation.tsv (per arm) and cn1_chain_validation_paired.tsv (lifted against direct),
# rows with truth_def == "ind" (truth from 2-kb CN1 tiles aligned to the target). Simulated reads only.
# Run from the repository root: Rscript R/revision/suppfig15.R

# Arms: table code -> plain name. One colour per arm: hue = chain (self-built or published), dark/light = deferral regions.
arm_lab <- c(direct  = "Direct mapping",
             cn1     = "CN1 lift, deferral regions of this study",
             cn1d    = "CN1 lift, CN1-derived deferral regions",
             cn1off  = "Published CN1 chain, deferral regions of this study",
             cn1offd = "Published CN1 chain, CN1-derived deferral regions")
arm_cols <- setNames(c("#8A8F98", "#D55E00", "#F2B48C", "#009E73", "#8FD6C1"), arm_lab)
strata <- c(all = "All reads", notdifficult = "Not difficult", alldifficult = "All difficult regions", segdups = "Segmental duplications",
            lowmappability = "Low mappability", MHC = "MHC", cds = "Coding sequence", `no_truth(no_homologue)` = "No homologue by tile or chain")
profile_lab <- c(user = "Exome-like reads", untreated = "Untreated reads")
target_lab  <- c(hs37d5 = "Target GRCh37", grch38 = "Target GRCh38")
tidy <- function(d) d %>% filter(truth_def == "ind", coord %in% names(target_lab), stratum %in% names(strata)) %>%
  mutate(arm = factor(arm_lab[str_remove(arm, "_(to_)?(hs37d5|grch38)$")], levels = arm_lab),
         stratum = factor(strata[stratum], levels = rev(strata)),
         profile = factor(profile_lab[profile], levels = profile_lab), target = factor(target_lab[coord], levels = target_lab))
bar_w <- 0.84
# Three axis breaks (0, step, 2 x step) that stay inside the panel, so that labels of neighbouring panels do not meet
breaks3 <- function(lim) { m <- lim[2]; cand <- c(1, 2, 3, 5, 10) * 10^floor(log10(m / 2)); step <- max(cand[2 * cand <= m]); c(0, step, 2 * step) }

# ----- a: misplaced reads among confident placements (MAPQ >= 25) -----
A <- rd("analysis/revision/E/tables/cn1_chain_validation.tsv") %>% tidy() %>% filter(coord != "cn1", stratum != strata[["no_truth(no_homologue)"]]) %>% droplevels()
stopifnot(!anyNA(A$arm), nrow(A) == 2 * 7 * (3 + 5), !anyNA(A$error_rate_pct))
pa <- ggplot(A, aes(error_rate_pct, stratum, fill = arm)) +
  geom_col(position = position_dodge2(width = bar_w, preserve = "single", padding = 0, reverse = TRUE), width = bar_w) +
  facet_grid(profile ~ target) +
  scale_fill_manual(values = arm_cols, name = NULL, drop = FALSE, guide = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Misplaced reads among confident placements (%)", y = NULL, title = "Error rate of confident placements") +
  theme(panel.grid.major.x = element_line(linewidth = 0.2, colour = "grey90"), axis.ticks.y = element_blank(), panel.spacing = unit(6, "pt"),
        strip.text.y = element_text(angle = -90, hjust = 0.5, margin = margin(l = 2)))

# ----- b: reads confident after the lift but not on direct mapping, by outcome -----
out_lab <- c(gained_correct = "Correct", gained_incorrect = "Incorrect", gained_no_truth = "No unique homologue")
B <- rd("analysis/revision/E/tables/cn1_chain_validation_paired.tsv") %>% tidy() %>%
  pivot_longer(all_of(names(out_lab)), names_to = "outcome", values_to = "reads") %>% mutate(outcome = factor(out_lab[outcome], levels = out_lab))
stopifnot(!anyNA(B$arm), nrow(B) == 2 * 8 * (2 + 4) * 3, !anyNA(B$reads))
xmax <- B %>% group_by(outcome) %>% summarise(reads = max(reads), .groups = "drop") %>% crossing(distinct(B, profile, target)) %>% mutate(stratum = factor("All reads", levels = levels(B$stratum)))
pb <- ggplot(B, aes(reads, stratum)) +
  geom_blank(data = xmax) +   # same axis range for the two targets within an outcome
  scale_y_discrete(limits = levels(B$stratum)) +
  geom_col(aes(fill = arm), position = position_dodge2(width = bar_w, preserve = "single", padding = 0, reverse = TRUE), width = bar_w) +
  ggh4x::facet_nested(profile ~ target + outcome, scales = "free_x", nest_line = element_line(linewidth = 0.25, colour = "grey15")) +
  scale_fill_manual(values = arm_cols, name = NULL, drop = FALSE, guide = "none") +
  scale_x_continuous(labels = label_comma(), breaks = breaks3, expand = expansion(mult = c(0, 0.06))) +
  labs(x = "Reads confident after the lift and not after direct mapping", y = NULL, title = "Newly confident reads by outcome") +
  theme(panel.grid.major.x = element_line(linewidth = 0.2, colour = "grey90"), axis.ticks.y = element_blank(), panel.spacing.x = unit(7, "pt"), panel.spacing.y = unit(6, "pt"),
        strip.text.y = element_text(angle = -90, hjust = 0.5, margin = margin(l = 2)), strip.text.x = element_text(margin = margin(t = 2.5, b = 2)))

p <- (pa / pb) + plot_layout(heights = c(7, 8), guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", legend.direction = "horizontal", legend.key.spacing.x = unit(8, "pt"))
save_fig(p, "fig/SuppFig15_cn1_chain_validation", 183, 215)
cat("Supplementary Fig. 15 written\n")
