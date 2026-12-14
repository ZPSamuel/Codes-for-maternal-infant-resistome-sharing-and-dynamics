library(dplyr)
library(tidyr)
library(lme4)
library(glmmTMB)
library(emmeans)
library(DHARMa)
library(vegan)
library(ggplot2)
dir.create("results", showWarnings = FALSE)

# Original pair-level table (89 families, 152 maternal-infant comparisons)
x <- read.csv("data/A1_pair_34wks_analysis.csv") %>%
  mutate(Group = factor(ifelse(microbiome_group == "Shifted", "Dynamic", microbiome_group),
                        levels = c("Stable", "Dynamic")),
         infant_week = factor(infant_week, levels = c("1w", "1m")))
stopifnot(nrow(x) == 152, n_distinct(x$family) == 89)
# Existing binary presence calls; no re-thresholding
calls <- read.csv("data/clean_paired_ARG_presence_34wks_all.csv") %>%
  mutate(Group = factor(ifelse(microbiome_group == "Shifted", "Dynamic", microbiome_group),
                        levels = c("Stable", "Dynamic")))
counts <- calls %>% group_by(family, infant_week) %>%
  dplyr::summarise(shared = sum(maternal_presence == 1 & infant_presence == 1),
                   infant_only = sum(maternal_presence == 0 & infant_presence == 1),
                   .groups = "drop") %>%
  left_join(select(x, family, infant_week, shared_ARGs, infant_only_ARGs),
            by = c("family", "infant_week"))
stopifnot(all(counts$shared == counts$shared_ARGs),
          all(counts$infant_only == counts$infant_only_ARGs))

# PCoA of infant binary ARG profiles (Bray-Curtis on presence/absence)
wide <- calls %>% select(family, infant_week, Group, ARG_subtype, infant_presence) %>%
  pivot_wider(names_from = ARG_subtype, values_from = infant_presence, values_fill = 0)
mat <- as.matrix(select(wide, -family, -infant_week, -Group))
keep <- rowSums(mat) > 0
meta <- wide[keep, 1:3]
d <- vegdist(mat[keep, ], method = "bray", binary = TRUE)
ord <- cmdscale(d, k = 2, eig = TRUE, add = TRUE)
coords <- cbind(meta, PCo1 = ord$points[, 1], PCo2 = ord$points[, 2])
set.seed(123)
print(adonis2(d ~ Group, data = meta))
write.csv(coords, "results/05_infant_PCoA.csv", row.names = FALSE)

# Wilcoxon tests, BH across infant ages for each outcome
long <- x %>% pivot_longer(c(shared_ARGs, infant_only_ARGs),
                           names_to = "Outcome", values_to = "Count")
tests <- long %>% group_by(Outcome, infant_week) %>%
  dplyr::summarise(mean_Stable = mean(Count[Group == "Stable"]),
                   mean_Dynamic = mean(Count[Group == "Dynamic"]),
                   P = wilcox.test(Count ~ Group, exact = FALSE)$p.value,
                   .groups = "drop") %>%
  group_by(Outcome) %>% mutate(BH_P = p.adjust(P, "BH")) %>% ungroup()
write.csv(tests, "results/05_sharing_tests.csv", row.names = FALSE)
p <- ggplot(long, aes(Group, Count, fill = Group)) + geom_boxplot() +
  facet_grid(Outcome ~ infant_week, scales = "free_y") + theme_classic()
ggsave("results/05_sharing.pdf", p, width = 7, height = 6)

# Separate Poisson GLMMs for each perinatal factor
m1 <- glmer(shared_ARGs ~ Group * infant_week + delivery_mode + (1|family), x, poisson)
m2 <- glmer(shared_ARGs ~ Group * infant_week + antibiotics_in_labour + (1|family), x, poisson)
m3 <- glmer(shared_ARGs ~ Group * infant_week + labour_onset + (1|family), x, poisson)
m4 <- glmer(shared_ARGs ~ Group * infant_week + breastfeeding_1_month + (1|family), x, poisson)
m5 <- glmer(infant_only_ARGs ~ Group * infant_week + delivery_mode + (1|family), x, poisson)
m6 <- glmer(infant_only_ARGs ~ Group * infant_week + antibiotics_in_labour + (1|family), x, poisson)
m7 <- glmer(infant_only_ARGs ~ Group * infant_week + labour_onset + (1|family), x, poisson)
m8 <- glmer(infant_only_ARGs ~ Group * infant_week + breastfeeding_1_month + (1|family), x, poisson)

contrasts <- function(fit, outcome, adjustment) {
  g <- as.data.frame(summary(contrast(emmeans(fit, ~ Group | infant_week),
                       "revpairwise"), infer = TRUE, type = "response"))
  g$Outcome <- outcome; g$Adjustment <- adjustment; g$N <- nobs(fit)
  age <- as.data.frame(summary(contrast(emmeans(fit, ~ infant_week | Group),
                         "revpairwise"), infer = TRUE, type = "response"))
  age$Outcome <- outcome; age$Adjustment <- adjustment; age$N <- nobs(fit)
  list(group = g, age = age)
}
rr <- list(contrasts(m1, "Shared", "Delivery"), contrasts(m2, "Shared", "Labour antibiotics"),
           contrasts(m3, "Shared", "Labour onset"), contrasts(m4, "Shared", "Feeding"),
           contrasts(m5, "Infant-only", "Delivery"), contrasts(m6, "Infant-only", "Labour antibiotics"),
           contrasts(m7, "Infant-only", "Labour onset"), contrasts(m8, "Infant-only", "Feeding"))
write.csv(bind_rows(lapply(rr, "[[", "group")), "results/05_GLMM_group_contrasts.csv", row.names = FALSE)
write.csv(bind_rows(lapply(rr, "[[", "age")), "results/05_GLMM_age_contrasts.csv", row.names = FALSE)

# Richness-adjusted COM-Poisson GLMM
m9 <- glmmTMB(shared_ARGs ~ Group * infant_week + log1p(maternal_ARG_richness) +
                log1p(infant_ARG_richness) + (1|family), data = x, family = compois(link = "log"))
print(summary(m9))
write.csv(contrasts(m9, "Shared", "ARG richness")$group,
          "results/05_COMPoisson_contrasts.csv", row.names = FALSE)


