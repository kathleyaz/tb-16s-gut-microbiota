# install_packages.R - run once before the pipeline
cran <- c("tidyverse", "vegan", "readxl", "nlme", "caret", "ape")
bioc <- c("dada2", "phyloseq", "Maaslin2")

novos <- setdiff(cran, rownames(installed.packages()))
if (length(novos)) install.packages(novos)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
novos_bioc <- setdiff(bioc, rownames(installed.packages()))
if (length(novos_bioc)) BiocManager::install(novos_bioc)
