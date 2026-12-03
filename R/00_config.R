# =============================================================
# 00_config.R – paths and parameters used by all scripts
# Edit this file only. The other scripts read from here.
# =============================================================

# Input files (local, not on GitHub)
path_fastq    <- "data/fastq"
silva_genus   <- "data/silva/silva_nr99_v138.2_toGenus_trainset.fa.gz"
silva_species <- "data/silva/silva_v138.2_assignSpecies.fa.gz"
metadata_file <- "data/metadata.xlsx"

# Output folder
out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)

# DADA2 filtering
trunc_len <- c(220, 220)   # >230 lost samples 15, 30, 34, 38; 210 failed the merge
max_ee    <- c(2, 2)

# Sample quality control
min_reads <- 65000         # samples with fewer reads are excluded

# Groups compared
phases <- c("F1", "F2")

set.seed(123)
