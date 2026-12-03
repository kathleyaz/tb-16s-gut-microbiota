# =============================================================
# 05_genera_simper_maaslin.R
# Which genera drive the F1 vs F2 difference?
# SIMPER (ranks genera) -> paired Wilcoxon + MaAsLin2 (test genera), BH-FDR
# =============================================================
library(phyloseq); library(tidyverse); library(vegan); library(Maaslin2)
source("R/00_config.R")

ps_genus <- readRDS(file.path(out_dir, "ps_genus.rds"))
ps_genus <- subset_samples(ps_genus, Fase %in% phases)

otu_genus <- t(as(otu_table(ps_genus), "matrix"))
meta <- data.frame(sample_data(ps_genus)) %>%
  rownames_to_column("sample_ID") %>%
  mutate(Fase = factor(Fase, levels = phases)) %>%
  arrange(match(sample_ID, rownames(otu_genus)))
otu_rel <- decostand(otu_genus, method = "total")

# --- SIMPER ---
simper_res <- simper(otu_rel, group = meta$Fase, permutations = 999)
simper_df <- summary(simper_res, ordered = TRUE)[[1]] %>%
  rownames_to_column("Genus") %>%
  arrange(desc(average)) %>%
  mutate(cum_contrib = cumsum(average) / sum(average))
simper_top <- filter(simper_df, cum_contrib <= 0.70)   # genera up to ~70% of the difference
write.csv(simper_df, file.path(out_dir, "simper_F1F2.csv"), row.names = FALSE)

# --- Paired Wilcoxon for the top 10 SIMPER genera ---
top10 <- head(simper_top$Genus, 10)
wilcox_res <- as.data.frame(otu_rel[, top10]) %>%
  rownames_to_column("sample_ID") %>%
  left_join(select(meta, sample_ID, Paciente, Fase), by = "sample_ID") %>%
  pivot_longer(all_of(top10), names_to = "Genus", values_to = "Abund") %>%
  select(-sample_ID) %>%
  pivot_wider(names_from = Fase, values_from = Abund) %>%
  group_by(Genus) %>%
  summarise(n_pairs   = sum(!is.na(F1) & !is.na(F2)),
            F1_median = median(F1, na.rm = TRUE),
            F2_median = median(F2, na.rm = TRUE),
            p_value   = wilcox.test(F1, F2, paired = TRUE, exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(p_FDR = p.adjust(p_value, method = "BH")) %>%
  arrange(p_FDR)
write.csv(wilcox_res, file.path(out_dir, "wilcoxon_paired_top10.csv"), row.names = FALSE)

# --- MaAsLin2 (all genera, patient as random effect) ---
meta_ma <- column_to_rownames(meta, "sample_ID")
fit <- Maaslin2(input_data = as.data.frame(otu_genus),
                input_metadata = meta_ma,
                output = file.path(out_dir, "maaslin2_F1F2"),
                fixed_effects = "Fase", random_effects = "Paciente",
                reference = "Fase,F1", normalization = "CLR", transform = "NONE",
                min_prevalence = 0.10, max_significance = 0.2)
maaslin_res <- fit$results %>% filter(metadata == "Fase") %>% arrange(qval)
cat("Genera with q < 0.05:", sum(maaslin_res$qval < 0.05, na.rm = TRUE), "\n")
