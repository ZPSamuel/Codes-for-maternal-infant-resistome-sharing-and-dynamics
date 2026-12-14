library(dplyr)
library(tidyr)
library(vegan)
library(ggplot2)

dir.create("results", showWarnings = FALSE)

# Paired ARG-associated species profiles
x <- read.csv("data/taxa_mat_median_stablity.csv", check.names = FALSE)
m16 <- as.matrix(x[, grep("_16wks$", names(x))])
m34 <- as.matrix(x[, sub("_16wks$", "_34wks", colnames(m16))])
colnames(m34) <- colnames(m16) <- sub("_16wks$", "", colnames(m16))
bc <- rowSums(abs(m16 - m34)) / rowSums(m16 + m34)
trajectory <- data.frame(family = x$family, Bray_Curtis = bc,
                         Group = ifelse(bc <= median(bc), "Stable", "Dynamic"))
trajectory$Group <- factor(trajectory$Group, levels = c("Stable", "Dynamic"))
stopifnot(nrow(trajectory) == 97, median(bc) == 0,
          sum(trajectory$Group == "Stable") == 56,
          sum(trajectory$Group == "Dynamic") == 41)
write.csv(trajectory, "results/03_trajectory_groups.csv", row.names = FALSE)

# Ordination of the resistance-associated microbiome
species <- rbind(m16, m34)
ord_meta <- data.frame(family = rep(x$family, 2),
                       Group = rep(trajectory$Group, 2),
                       Week = rep(c("16wks", "34wks"), each = nrow(x)))
d <- vegdist(species, method = "bray")
ord <- cmdscale(d, k = 2, eig = TRUE, add = TRUE)
coords <- cbind(ord_meta, PCo1 = ord$points[, 1], PCo2 = ord$points[, 2])
set.seed(123)
print(adonis2(d ~ Group, data = ord_meta))
write.csv(coords, "results/03_PCoA.csv", row.names = FALSE)
p <- ggplot(coords, aes(PCo1, PCo2, colour = Group)) +
  geom_line(aes(group = family), alpha = .3) + geom_point(aes(shape = Week)) +
  theme_classic()
ggsave("results/03_PCoA.pdf", p, width = 6, height = 5)



