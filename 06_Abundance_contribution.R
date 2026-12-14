library(dplyr)
library(tidyr)
library(ggplot2)
library(sandwich)

# Run 06 first
status <- read.csv("results/06_longitudinal_patterns.csv") %>%
  mutate(gene = gsub("[^a-z0-9]", "", tolower(ARG_subtype)))
families <- read.csv("results/06_family_pattern_counts.csv") %>%
  distinct(family, Group, delivery_mode, antibiotics_in_labour, labour_onset, breastfeeding_1_month)
patterns <- unique(read.csv("results/06_family_pattern_counts.csv")$Pattern)
stopifnot(nrow(families) == 63, !anyDuplicated(status[c("family", "gene")]))

# Average duplicate sample columns, then reshape measured ARG abundance
read_infant <- function(file, age) {
  m <- t(as.matrix(read.csv(file, row.names = 1, check.names = FALSE)))
  ids <- rownames(m)
  m <- rowsum(m, ids)
  m <- sweep(m, 1, as.numeric(table(ids)[rownames(m)]), "/")
  d <- as.data.frame(m, check.names = FALSE)
  d$sample_id <- rownames(m)
  d %>% pivot_longer(-sample_id, names_to = "ARG_subtype", values_to = "abundance") %>%
    mutate(family = sub("_.*$", "", sample_id), Timepoint = age,
           gene = gsub("[^a-z0-9]", "", tolower(ARG_subtype))) %>%
    group_by(family, Timepoint, gene) %>%
    dplyr::summarise(abundance = sum(abundance), .groups = "drop")
}
quant <- bind_rows(read_infant("data/1w_PC_ARG.csv", "I1w"),
                   read_infant("data/1m-PC_ARG.csv", "I1m")) %>%
  semi_join(families, by = "family") %>%
  left_join(select(status, family, gene, Pattern, ARG_class, I1w_presence, I1m_presence),
            by = c("family", "gene"))
stopifnot(!anyNA(quant$Pattern), !anyNA(quant$abundance), all(quant$abundance >= 0),
          nrow(distinct(quant, family, Timepoint)) == 126)
# Denominator: total measured ARG abundance, not only the seven patterns.
quant <- quant %>% group_by(family, Timepoint) %>%
  mutate(total = sum(abundance), present = if_else(Timepoint == "I1w", I1w_presence, I1m_presence),
         measured_abundance = abundance * present, share_pp = 100 * measured_abundance / total) %>% ungroup()
stopifnot(all(quant$total > 0))

# Keep all families, including zero contributions
pattern_share <- crossing(family = families$family, Timepoint = c("I1w", "I1m"), Pattern = patterns) %>%
  left_join(families, by = "family") %>%
  left_join(quant %>% group_by(family, Timepoint, Pattern) %>%
              dplyr::summarise(share_pp = sum(share_pp), .groups = "drop"),
            by = c("family", "Timepoint", "Pattern")) %>%
  mutate(share_pp = replace_na(share_pp, 0), Group = factor(Group, levels = c("Stable", "Dynamic")))
class_share <- crossing(family = families$family, Timepoint = c("I1w", "I1m"),
                         Pattern = patterns, ARG_class = sort(unique(status$ARG_class))) %>%
  left_join(select(families, family, Group), by = "family") %>%
  left_join(quant %>% group_by(family, Timepoint, Pattern, ARG_class) %>%
              dplyr::summarise(share_pp = sum(share_pp), .groups = "drop"),
            by = c("family", "Timepoint", "Pattern", "ARG_class")) %>%
  mutate(share_pp = replace_na(share_pp, 0), Group = factor(Group, levels = c("Stable", "Dynamic")))
write.csv(pattern_share, "results/08_family_pattern_share.csv", row.names = FALSE)
write.csv(class_share, "results/08_family_class_share.csv", row.names = FALSE)

# Wilcoxon tests; retain both age-specific and global BH corrections
compare <- function(d) {
  d %>% dplyr::summarise(mean_Stable = mean(share_pp[Group == "Stable"]),
                         mean_Dynamic = mean(share_pp[Group == "Dynamic"]),
                         P = if (n_distinct(share_pp) > 1)
                           wilcox.test(share_pp ~ Group, exact = FALSE)$p.value else NA_real_,
                         .groups = "drop") %>%
    mutate(Difference_pp = mean_Dynamic - mean_Stable, BH_global = p.adjust(P, "BH")) %>%
    group_by(Timepoint) %>% mutate(BH_P = p.adjust(P, "BH")) %>% ungroup()
}
p_tests <- pattern_share %>% group_by(Timepoint, Pattern) %>% compare()
c_tests <- class_share %>% group_by(Timepoint, Pattern, ARG_class) %>% compare()
write.csv(p_tests, "results/08_pattern_Wilcoxon.csv", row.names = FALSE)
write.csv(c_tests, "results/08_class_Wilcoxon.csv", row.names = FALSE)
p <- ggplot(c_tests, aes(Pattern, ARG_class, fill = Difference_pp)) + geom_tile() +
  facet_wrap(~Timepoint) + scale_fill_gradient2(low = "#2874A6", mid = "white", high = "#D97526") +
  theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("results/08_class_contribution.pdf", p, width = 12, height = 6)


