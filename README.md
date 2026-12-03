# tb-16s-gut-microbiota

16S rRNA (V3-V4) gut microbiota pipeline in R for tuberculosis patients during treatment
(DADA2, SILVA, phyloseq, vegan, MaAsLin2).

This repository holds the **analysis code only**. No sequencing reads, no sample-level
tables and no clinical data are included - see *Data availability* below.

## What the pipeline does

Paired-end 16S rRNA amplicon reads (V3-V4) from stool samples are processed into amplicon
sequence variants, assigned to genera and compared between two phases of anti-tuberculosis
treatment (F1 and F2), with repeated samples from the same patient handled explicitly.

| Script | Step |
|---|---|
| `R/00_config.R` | paths, DADA2 parameters, depth cut-off, phases compared, random seed. **The only file to edit.** |
| `R/01_dada2_processing.R` | quality filtering, error model, ASV inference, merging, chimera removal, SILVA 138.2 taxonomy. Writes `ASVs.fa`, `ASVs_counts.csv`, `ASVs_taxonomy.csv`, `track_reads.csv`. |
| `R/02_build_phyloseq.R` | builds the phyloseq object, drops samples below the depth cut-off, agglomerates to genus (`Family_Genus` labels, unclassified kept as a label). |
| `R/03_alpha_diversity.R` | Shannon index on rarefied counts; linear mixed model with patient as random effect, plus a paired Wilcoxon test on patients sampled in both phases. |
| `R/04_beta_diversity.R` | Bray-Curtis and Aitchison (rCLR + Euclidean) distances; `betadisper` before PERMANOVA; permutations restricted within patient (`strata`); PCoA with a line joining each patient's samples. |
| `R/05_genera_simper_maaslin.R` | SIMPER to rank the genera that drive the F1-F2 difference, then paired Wilcoxon on the top genera and MaAsLin2 (CLR, patient as random effect) on all genera, both with Benjamini-Hochberg FDR. |

Two points worth noting in the design: the dispersion test (`betadisper`) is run **before**
PERMANOVA, so a significant result is not read as a location shift when it could be
heterogeneity; and SIMPER is used only to **rank** candidate genera - the statistical
testing is done separately, by paired Wilcoxon and MaAsLin2.

## How to run

```r
# from the project root, in this order
source("R/01_dada2_processing.R")
source("R/02_build_phyloseq.R")
source("R/03_alpha_diversity.R")
source("R/04_beta_diversity.R")
source("R/05_genera_simper_maaslin.R")
```

Each script reads its parameters from `R/00_config.R` and writes to `results/`.
Expected input layout (none of it is tracked by git):

```
data/fastq/      *_1.trim.fastq.gz and *_2.trim.fastq.gz
data/silva/      silva_nr99_v138.2_toGenus_trainset.fa.gz
                 silva_v138.2_assignSpecies.fa.gz
data/metadata.xlsx
```

`data/metadata_example.csv` documents the columns the metadata file must have.

### Requirements

R >= 4.2 with CRAN packages `tidyverse`, `vegan`, `readxl`, `nlme`, `caret`, `ape` and
Bioconductor packages `dada2`, `phyloseq`, `Maaslin2`. `R/install_packages.R` installs them.

## Data availability

Raw reads, the ASV table with sample identifiers and the clinical metadata are **not**
deposited here. The study protocol approved by the Research Ethics Committee
(CAAE 80955424.2.0000.5403) does not authorise public release of participant-level data.
Requests for collaboration can be addressed to the author.

## Citation

If this code is useful to you, please cite this repository and the tools it builds on:
DADA2 (Callahan et al. 2016), SILVA 138.2 (Quast et al. 2013), phyloseq (McMurdie &
Holmes 2013), vegan (Oksanen et al.) and MaAsLin2 (Mallick et al. 2021).

## Author

Kathley Azevedo - Programa de Pos-graduacao em Biociencias e Biotecnologia Aplicadas a
Farmacia, FCFRP/USP.

## License

MIT - see `LICENSE`.
