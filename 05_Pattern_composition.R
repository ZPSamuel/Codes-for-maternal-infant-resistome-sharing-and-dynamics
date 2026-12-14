library(dplyr)
library(tidyr)
library(ggplot2)

# Run 06 first
status <- read.csv("results/06_longitudinal_patterns.csv")
counts <- read.csv("results/06_family_pattern_counts.csv") %>%
  mutate(Group = factor(Group, levels = c("Stable", "Dynamic")))
patterns <- unique(counts$Pattern)
events <- status %>% filter(Pattern %in% patterns) %>%
  distinct(family, Group, Pattern, ARG_class, ARG_subtype)

# Class composition: family-subtype occurrences, not abundance
composition <- events %>%
  dplyr::count(Group, Pattern, ARG_class, name = "Occurrences") %>%
  group_by(Group, Pattern) %>%
  mutate(Percent = 100 * Occurrences / sum(Occurrences)) %>%
  ungroup()
write.csv(composition, "results/07_class_composition.csv", row.names = FALSE)
p <- ggplot(composition, aes(Pattern, Percent, fill = ARG_class)) + geom_col() +
  facet_wrap(~Group) + theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("results/07_class_composition.pdf", p, width = 10, height = 5)

# Family prevalence per class and pattern
class_counts <- crossing(
  Pattern = patterns,
  ARG_class = sort(unique(status$ARG_class)),
  Group = c("Stable", "Dynamic")
) %>%
  left_join(
    events %>%
      distinct(family, Group, Pattern, ARG_class) %>%
      dplyr::count(Pattern, ARG_class, Group, name = "N"),
    by = c("Pattern", "ARG_class", "Group")
  ) %>%
  mutate(N = replace_na(N, 0L)) %>%
  pivot_wider(names_from = Group, values_from = N)
class_tests <- class_counts %>% rowwise() %>%
  mutate(P = fisher.test(matrix(c(Stable, 35 - Stable, Dynamic, 28 - Dynamic),
                                nrow = 2, byrow = TRUE))$p.value) %>% ungroup() %>%
  mutate(Difference_pp = 100 * (Dynamic/28 - Stable/35), BH_P = p.adjust(P, "BH"))
write.csv(class_tests, "results/07_class_Fisher.csv", row.names = FALSE)

# Subtype occurrence: test observed subtype-pattern combinations
subtype <- events %>%
  dplyr::count(Pattern, ARG_class, ARG_subtype, Group, name = "N") %>%
  complete(
    nesting(Pattern, ARG_class, ARG_subtype),
    Group = c("Stable", "Dynamic"),
    fill = list(N = 0L)
  ) %>%
  pivot_wider(names_from = Group, values_from = N) %>%
  rowwise() %>%
  dplyr::mutate(
    P = fisher.test(
      matrix(c(Stable, 35 - Stable, Dynamic, 28 - Dynamic),
             nrow = 2, byrow = TRUE)
    )$p.value
  ) %>%
  ungroup() %>%
  dplyr::mutate(
    Difference_pp = 100 * (Dynamic/28 - Stable/35),
    BH_P = p.adjust(P, method = "BH")
  )
write.csv(subtype, "results/07_subtype_Fisher.csv", row.names = FALSE)

# Poisson models: only families with the corresponding pattern
# Delivery mode and intrapartum antibiotics are never in the same model.
fit_count <- function(d, exposure) {
  d <- d[!is.na(d[[exposure]]), ]
  fit <- glm(reformulate(c("Group", exposure), "n_ARGs"), data = d, family = poisson)
  co <- coef(summary(fit))["GroupDynamic", ]
  data.frame(Adjustment = exposure, N = nobs(fit), RR = exp(co[1]),
             CI_low = exp(co[1] - 1.96 * co[2]), CI_high = exp(co[1] + 1.96 * co[2]),
             P = co[4], row.names = NULL)
}
models <- counts %>% filter(n_ARGs > 0) %>% group_by(Pattern) %>%
  group_modify(~bind_rows(fit_count(.x, "delivery_mode"),
                          fit_count(.x, "antibiotics_in_labour"),
                          fit_count(.x, "labour_onset"),
                          fit_count(.x, "breastfeeding_1_month"))) %>%
  ungroup() %>% mutate(BH_P = p.adjust(P, "BH"))
write.csv(models, "results/07_Poisson_models.csv", row.names = FALSE)
