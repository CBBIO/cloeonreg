#!/usr/bin/env Rscript
# COPIED from cloeon_codex/integrated_regeneration_analysis/scripts/04_reselect_figure2_ho_t5_orgdb.R
# (identical to fromDrive/extracted/.../New_F3_code and object/04_reselect_figure2_ho_t5_orgdb.R), 2026-12-04.
# Changes vs original, paths only:
#   * Working directory comes from the command line:
#       Rscript 04_reselect_figure2_ho_t5_orgdb.R <out_dir>
# No other logic changed (the Wang matrix cache is reused only if its row
# names equal the eligible terms, as in the original).
# Select shared Figure 2 GO representatives from HO-only and HO+ProtT5 BP counts.
suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(rrvgo)
  library(GO.db)
})

out <- normalizePath(commandArgs(trailingOnly = TRUE)[1])
source_file <- file.path(out, 'FIGURE2_HO_T5_ALL_BP_COUNTS.tsv')
counts <- read.delim(source_file, check.names = FALSE)

# Pre-specified display threshold: an exact HO+ProtT5 GO term must occur in at
# least 0.5% of genes in the fixed UniProt-negative cohort in either panel. The same GO terms
# and one semantic space are then used for both panels.
prevalence <- aggregate(percent_of_genes ~ go, counts, max)
eligible <- prevalence[prevalence$percent_of_genes >= 0.5, ]
eligible <- eligible[order(eligible$go), ]
# The retained mapping includes GO IDs now obsolete. They cannot be labelled
# as current BP processes, so retain an explicit exclusion audit.
obsolete <- names(as.list(GO.db::GOOBSOLETE))
excluded <- eligible[eligible$go %in% obsolete, ]
write.table(excluded, file.path(out, 'FIGURE2_HO_T5_OBSOLETE_ELIGIBLE_TERMS.tsv'),
            sep = '\t', row.names = FALSE, quote = FALSE)
eligible <- eligible[!eligible$go %in% obsolete, ]
scores <- setNames(eligible$percent_of_genes, eligible$go)

db_path <- file.path(out, 'orgdb_package', 'org.Cdipterum.eg.db',
                     'inst', 'extdata', 'org.Cdipterum.eg.sqlite')
orgdb <- AnnotationDbi::loadDb(db_path)
sim_path <- file.path(out, 'FIGURE2_HO_T5_WANG_SIM.rds')
if (file.exists(sim_path) &&
    identical(rownames(readRDS(sim_path)), eligible$go)) {
  sim <- readRDS(sim_path)
} else {
  sim <- rrvgo::calculateSimMatrix(eligible$go, orgdb = orgdb, keytype = 'GID',
                                   ont = 'BP', method = 'Wang')
  saveRDS(sim, sim_path)
}
stopifnot(identical(rownames(sim), eligible$go))
# Installed rrvgo cuts a tree built from distance (1 - similarity) at the
# supplied threshold. A 0.5 distance cut requires at least 0.5 similarity
# between terms in a complete-linkage cluster.
reduced <- rrvgo::reduceSimMatrix(sim, scores = scores, threshold = 0.5,
                                  orgdb = orgdb, keytype = 'GID')
# rrvgo also reports an OrgDb-derived GO-term size. It is not used for
# representative selection here and is removed to prevent misinterpretation
# as a gene count from the plotted HO+ProtT5 mapping.
reduced$size <- NULL
reduced$input_max_prevalence_percent <- scores[reduced$go]
reduced <- reduced[order(reduced$parent, reduced$go), ]
write.table(reduced,
            file.path(out, 'FIGURE2_HO_T5_RESELECTED_TERMS.tsv'),
            sep = '\t', row.names = FALSE, quote = FALSE)
cat('Eligible terms:', nrow(eligible), 'representatives:',
    sum(reduced$go == reduced$parent), '\n')
cat('Original headline terms retained as inputs:',
    paste(c('GO:0031640', 'GO:0046740') %in% eligible$go, collapse = ', '), '\n')
