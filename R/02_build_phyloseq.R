# =============================================================
# 02_build_phyloseq.R
# Counts + taxonomy + metadata -> phyloseq object, genus level,
# sample filter by depth, rCLR table
# Output: results/ps.rds, results/ps_genus.rds
# =============================================================
library(phyloseq); library(tidyverse); library(readxl); library(vegan)
source("R/00_config.R")

counts   <- read.csv(file.path(out_dir, "ASVs_counts.csv"), row.names = 1, check.names = FALSE)
taxonomy <- read.csv(file.path(out_dir, "ASVs_taxonomy.csv"), row.names = 1)
metadata <- read_excel(metadata_file) %>%
  distinct(SampleID, .keep_all = TRUE) %>%
  column_to_rownames("SampleID")

ps <- phyloseq(otu_table(as.matrix(counts), taxa_are_rows = TRUE),
               tax_table(as.matrix(taxonomy)),
               sample_data(metadata))

# --- Remove samples with low depth ---
print(sort(sample_sums(ps)))
ps <- prune_samples(sample_sums(ps) >= min_reads, ps)

# --- Genus level ---
ps_genus <- tax_glom(ps, taxrank = "Genus", NArm = FALSE)

# Readable genus names (Family_Genus), unclassified kept as a label
tax_g <- as.data.frame(as(tax_table(ps_genus), "matrix"))
tax_g$Family[is.na(tax_g$Family)] <- "UnclassifiedFamily"
tax_g$Genus[is.na(tax_g$Genus)]   <- "UnclassifiedGenus"
taxa_names(ps_genus) <- make.unique(paste(tax_g$Family, tax_g$Genus, sep = "_"))

saveRDS(ps, file.path(out_dir, "ps.rds"))
saveRDS(ps_genus, file.path(out_dir, "ps_genus.rds"))
