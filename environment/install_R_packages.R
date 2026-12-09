# R packages used by the pipeline (tested with R 4.4.1 / Bioconductor 3.19; GO.db 3.19.1 = GO release 2024-01-17).
# Usage: Rscript environment/install_R_packages.R
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
BiocManager::install(c("DESeq2", "topGO", "GO.db", "AnnotationDbi", "AnnotationForge", "GOSemSim", "rrvgo", "Rsubread"), update = FALSE, ask = FALSE)
install.packages(c("dplyr", "tidyr", "readr", "stringr", "purrr", "ggplot2", "patchwork", "ggrepel"), repos = "https://cloud.r-project.org")
