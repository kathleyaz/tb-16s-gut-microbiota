# =============================================================
# 03_alpha_diversity.R
# Shannon (rarefied data), F1 vs F2
# - linear mixed model, patient as random effect
# - paired Wilcoxon (patients with F1 and F2)
# =============================================================
library(phyloseq); library(tidyverse); library(vegan); library(nlme)
source("R/00_config.R")

ps <- readRDS(file.path(out_dir, "ps.rds"))
ps <- subset_samples(ps, Fase %in% phases)

# --- Rarefy to the smallest depth (check this matches your analysis) ---
ps_rare <- rarefy_even_depth(ps, sample.size = min(sample_sums(ps)),
                             rngseed = 123, replace = FALSE)

alpha <- data.frame(Shannon = diversity(t(as(otu_table(ps_rare), "matrix")), index = "shannon")) %>%
  rownames_to_column("sample_ID") %>%
  left_join(data.frame(sample_data(ps_rare)) %>% rownames_to_column("sample_ID"), by = "sample_ID") %>%
  mutate(Fase = factor(Fase, levels = phases))
write.csv(alpha, file.path(out_dir, "alpha_shannon.csv"), row.names = FALSE)

# --- Linear mixed model ---
lmm_shannon <- lme(Shannon ~ Fase, random = ~ 1 | Paciente, data = alpha, method = "REML")
print(anova(lmm_shannon))

# --- Paired Wilcoxon ---
paired <- alpha %>%
  select(Paciente, Fase, Shannon) %>%
  pivot_wider(names_from = Fase, values_from = Shannon) %>%
  filter(!is.na(F1), !is.na(F2))
cat("Paired patients:", nrow(paired), "\n")
print(wilcox.test(paired$F1, paired$F2, paired = TRUE, exact = FALSE))

# --- Plot ---
ggplot(alpha, aes(Fase, Shannon)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_line(aes(group = Paciente), colour = "grey60") +
  geom_point(size = 2) +
  theme_bw() + labs(x = NULL, y = "Shannon index")
ggsave(file.path(out_dir, "alpha_shannon.png"), width = 4, height = 4, dpi = 300)
