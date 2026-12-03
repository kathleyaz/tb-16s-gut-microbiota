# =============================================================
# 04_beta_diversity.R
# Bray–Curtis (relative abundance) and Aitchison (rCLR), F1 vs F2
# betadisper -> PERMANOVA with permutations inside each patient
# =============================================================
library(phyloseq); library(tidyverse); library(vegan); library(caret); library(ape)
source("R/00_config.R")

ps_genus <- readRDS(file.path(out_dir, "ps_genus.rds"))
ps_genus <- subset_samples(ps_genus, Fase %in% phases)

otu_genus <- t(as(otu_table(ps_genus), "matrix"))          # samples x genera
meta <- data.frame(sample_data(ps_genus)) %>%
  rownames_to_column("sample_ID") %>%
  mutate(Fase = factor(Fase, levels = phases)) %>%
  arrange(match(sample_ID, rownames(otu_genus)))
stopifnot(all(meta$sample_ID == rownames(otu_genus)))

# --- Bray–Curtis ---
otu_rel   <- decostand(otu_genus, method = "total")
dist_bray <- vegdist(otu_rel, method = "bray")
print(anova(betadisper(dist_bray, meta$Fase)))
perm_bray <- adonis2(dist_bray ~ Fase, data = meta, strata = meta$Paciente, by = "terms")
print(perm_bray)

# --- Aitchison (rCLR + Euclidean), sensitivity analysis ---
otu_rclr <- decostand(otu_genus, method = "rclr")
otu_rclr <- otu_rclr[, -nearZeroVar(otu_rclr), drop = FALSE]
dist_ait <- vegdist(otu_rclr, method = "euclidean")
print(anova(betadisper(dist_ait, meta$Fase)))
print(adonis2(dist_ait ~ Fase, data = meta, strata = meta$Paciente, by = "terms"))

# --- PCoA (Bray–Curtis), lines link samples of the same patient ---
pc  <- pcoa(dist_bray)
var <- round(pc$values$Relative_eig[1:2] * 100, 1)
scores <- data.frame(pc$vectors[, 1:2]) %>%
  rownames_to_column("sample_ID") %>%
  left_join(meta, by = "sample_ID")

ggplot(scores, aes(Axis.1, Axis.2, colour = Fase)) +
  geom_path(aes(group = Paciente), colour = "grey70",
            arrow = arrow(length = unit(0.15, "cm"))) +
  geom_point(size = 3) +
  labs(x = paste0("PCoA1 (", var[1], "%)"), y = paste0("PCoA2 (", var[2], "%)"),
       subtitle = paste0("PERMANOVA: R² = ", round(perm_bray$R2[1], 3),
                         ", p = ", perm_bray$`Pr(>F)`[1])) +
  theme_bw() + coord_fixed()
ggsave(file.path(out_dir, "pcoa_bray.png"), width = 6, height = 5, dpi = 300)
