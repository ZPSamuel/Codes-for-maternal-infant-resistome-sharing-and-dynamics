library(dplyr)
library(irr)

dir.create("results", showWarnings = FALSE)

# Load matched CST and mgCST data
x <- read.csv(
  "data/CST_ARG_trajectory_matched.csv",
  na.strings = c("", "NA"),
  stringsAsFactors = FALSE
)

# Retain mothers with paired CST and mgCST assignments
x <- x %>%
  dplyr::filter(
    complete.cases(
      CST_16wks, CST_34wks,
      mgCST_16wks, mgCST_34wks
    )
  ) %>%
  dplyr::mutate(
    Group = factor(
      ifelse(microbiome_group == "Shifted",
             "Dynamic", microbiome_group),
      levels = c("Stable", "Dynamic")
    ),
    CST = factor(
      ifelse(CST_16wks == CST_34wks,
             "Stable", "Dynamic"),
      levels = c("Stable", "Dynamic")
    ),
    mgCST = factor(
      ifelse(mgCST_16wks == mgCST_34wks,
             "Stable", "Dynamic"),
      levels = c("Stable", "Dynamic")
    )
  )

# Sample size
nrow(x)
table(x$Group)

stopifnot(
  nrow(x) == 95,
  sum(x$Group == "Stable") == 56,
  sum(x$Group == "Dynamic") == 39
)

# Agreement between classifications
table(x$Group, x$CST)
table(x$Group, x$mgCST)

k1 <- irr::kappa2(x[, c("Group", "CST")])
k2 <- irr::kappa2(x[, c("Group", "mgCST")])

print(k1)
print(k2)

kappa_results <- data.frame(
  Classification = c("CST", "mgCST"),
  Kappa = c(k1$value, k2$value),
  P = c(k1$p.value, k2$p.value)
)

write.csv(
  kappa_results,
  "results/04_kappa.csv",
  row.names = FALSE
)

# Joint CST and mgCST transitions
transitions <- x %>%
  dplyr::count(Group, CST, mgCST,
               name = "N", .drop = FALSE) %>%
  dplyr::group_by(Group) %>%
  dplyr::mutate(Percent = 100 * N / sum(N)) %>%
  dplyr::ungroup()

print(transitions)

write.csv(
  transitions,
  "results/04_joint_transitions.csv",
  row.names = FALSE
)
