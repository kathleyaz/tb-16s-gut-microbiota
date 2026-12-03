# =============================================================
# 01_dada2_processing.R
# FASTQ -> quality filter -> ASVs -> chimera removal -> taxonomy
# Output: ASVs.fa, ASVs_counts.csv, ASVs_taxonomy.csv, track_reads.csv
# =============================================================
library(dada2)
source("R/00_config.R")

# --- Input files (forward and reverse in the same order) ---
fnFs <- sort(list.files(path_fastq, pattern = "_1.trim.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path_fastq, pattern = "_2.trim.fastq.gz", full.names = TRUE))
sampleNames <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)

# --- Quality profiles ---
plotQualityProfile(fnFs[1:6])
plotQualityProfile(fnRs[1:6])

# --- Filter and trim ---
filt_path <- file.path(path_fastq, "filtered")
filtFs <- file.path(filt_path, paste0(sampleNames, "_F_filt.fastq.gz"))
filtRs <- file.path(filt_path, paste0(sampleNames, "_R_filt.fastq.gz"))
names(filtFs) <- sampleNames
names(filtRs) <- sampleNames

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen = trunc_len, maxN = 0, maxEE = max_ee,
                     truncQ = 2, rm.phix = TRUE, compress = TRUE, multithread = FALSE)

# --- Error model ---
errF <- learnErrors(filtFs, multithread = TRUE)
errR <- learnErrors(filtRs, multithread = TRUE)
plotErrors(errF, nominalQ = TRUE)
plotErrors(errR, nominalQ = TRUE)

# --- Dereplication and ASV inference ---
derepFs <- derepFastq(filtFs); names(derepFs) <- sampleNames
derepRs <- derepFastq(filtRs); names(derepRs) <- sampleNames
dadaFs <- dada(derepFs, err = errF, multithread = FALSE)
dadaRs <- dada(derepRs, err = errR, multithread = FALSE)

# --- Merge pairs, sequence table, chimeras ---
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose = TRUE)
seqtab  <- makeSequenceTable(mergers)
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                    multithread = FALSE, verbose = TRUE)
cat("Reads kept after chimera removal:", round(sum(seqtab.nochim) / sum(seqtab), 3), "\n")

# --- Track reads through the pipeline ---
getN  <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN),
               sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sampleNames
write.csv(track, file.path(out_dir, "track_reads.csv"))

# --- Taxonomy (SILVA v138.2) ---
taxa <- assignTaxonomy(seqtab.nochim, silva_genus, multithread = FALSE)
taxa <- addSpecies(taxa, silva_species)

# --- Export with short ASV names (ASV_1, ASV_2, ...) ---
asv_ids <- paste0("ASV_", seq_len(ncol(seqtab.nochim)))
writeLines(c(rbind(paste0(">", asv_ids), colnames(seqtab.nochim))),
           file.path(out_dir, "ASVs.fa"))

asv_tab <- t(seqtab.nochim); rownames(asv_tab) <- asv_ids
write.csv(asv_tab, file.path(out_dir, "ASVs_counts.csv"))

asv_tax <- taxa; rownames(asv_tax) <- asv_ids
write.csv(asv_tax, file.path(out_dir, "ASVs_taxonomy.csv"))
