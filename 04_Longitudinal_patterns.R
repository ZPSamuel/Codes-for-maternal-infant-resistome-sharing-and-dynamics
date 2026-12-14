library(dplyr)
library(tidyr)
library(ggplot2)
dir.create("results", showWarnings = FALSE)

# Four-timepoint presence/absence calls, 63 complete dyads
x <- read.csv("data/A3b_four_timepoint_ARG_status_long.csv")
status <- x %>% mutate(
  Group = factor(ifelse(microbiome_group == "Shifted", "Dynamic", microbiome_group),
                 levels = c("Stable", "Dynamic")),
  Pattern = case_when(
    M16_presence == 1 & M34_presence == 1 & I1w_presence == 1 & I1m_presence == 1 ~ "M_persistent_I_persistent",
    M16_presence == 1 & M34_presence == 1 & I1w_presence == 1 & I1m_presence == 0 ~ "M_persistent_I_transient_1w",
    M16_presence == 1 & M34_presence == 1 & I1w_presence == 0 & I1m_presence == 1 ~ "M_persistent_I_delayed_1m",
    M16_presence == 0 & M34_presence == 1 & I1w_presence == 1 & I1m_presence == 1 ~ "M_late_gained_I_persistent",
    M16_presence == 0 & M34_presence == 1 & I1w_presence == 1 & I1m_presence == 0 ~ "M_late_gained_I_transient_1w",
    M16_presence == 0 & M34_presence == 1 & I1w_presence == 0 & I1m_presence == 1 ~ "M_late_gained_I_delayed_1m",
    M16_presence == 0 & M34_presence == 0 & (I1w_presence == 1 | I1m_presence == 1) ~ "infant_only_not_maternal",
    M16_presence == 1 & M34_presence == 0 & (I1w_presence == 1 | I1m_presence == 1) ~ "M_lost_detected_in_infant",
    TRUE ~ "not_detected"))
stopifnot(n_distinct(status$family) == 63, !anyDuplicated(status[c("family", "ARG_subtype")]),
          all(status$Pattern == status$maternal_to_infant_longitudinal_status))
write.csv(status, "results/06_longitudinal_patterns.csv", row.names = FALSE)

# Seven principal detection patterns
patterns <- c("M_persistent_I_persistent", "M_persistent_I_transient_1w",
              "M_persistent_I_delayed_1m", "M_late_gained_I_persistent",
              "M_late_gained_I_transient_1w", "M_late_gained_I_delayed_1m",
              "infant_only_not_maternal")
families <- status %>% distinct(family, Group, delivery_mode, antibiotics_in_labour, labour_onset)
feeding <- read.csv("data/family_feeding.csv")
families <- left_join(families, feeding, by = "family")
stopifnot(nrow(families) == 63, sum(families$Group == "Stable") == 35,
          sum(families$Group == "Dynamic") == 28)
counts <- crossing(families, Pattern = patterns) %>%
  left_join(
    status %>%
      filter(Pattern %in% patterns) %>%
      dplyr::count(family, Pattern, name = "n_ARGs"),
    by = c("family", "Pattern")
  ) %>%
  mutate(n_ARGs = replace_na(n_ARGs, 0L))
write.csv(counts, "results/06_family_pattern_counts.csv", row.names = FALSE)
prev <- counts %>% group_by(Pattern, Group) %>%
  dplyr::summarise(N = n(), n_families = sum(n_ARGs > 0),
                   Percent = 100 * n_families / N, .groups = "drop")
write.csv(prev, "results/06_pattern_prevalence.csv", row.names = FALSE)

# Fisher tests across all seven patterns (also retain raw P values)
prev_tests <- prev %>% select(Pattern, Group, n_families) %>%
  pivot_wider(names_from = Group, values_from = n_families) %>% rowwise() %>%
  mutate(P = fisher.test(matrix(c(Stable, 35 - Stable, Dynamic, 28 - Dynamic),
                                nrow = 2, byrow = TRUE))$p.value) %>%
  ungroup() %>% mutate(BH_P = p.adjust(P, "BH"))
write.csv(prev_tests, "results/06_pattern_prevalence_tests.csv", row.names = FALSE)

family_patterns <- counts %>% group_by(family, Group) %>%
  dplyr::summarise(n_patterns = sum(n_ARGs > 0), .groups = "drop")
write.csv(family_patterns, "results/06_number_of_patterns.csv", row.names = FALSE)

p <- ggplot(counts, aes(family, factor(Pattern, levels = rev(patterns)), fill = n_ARGs)) +
  geom_tile() + facet_grid(~Group, scales = "free_x", space = "free_x") +
  theme_classic() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(x = "Family", y = NULL)
ggsave("results/06_family_patterns.pdf", p, width = 10, height = 4)
