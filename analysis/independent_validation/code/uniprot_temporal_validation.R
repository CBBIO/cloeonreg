#!/usr/bin/env Rscript
# Independent (temporal) test of GO predictions.
# Genes WITHOUT any C. dipterum UniProt GO annotation in July 2023 (data/supp_fig_s1_inputs/uniprot_2023_mappings; the predictions
# were made in June 2023) that HAVE GO annotations in the current UniProt release (downloaded 2026-12-03) form the test set: every
# method's predictions were made before UniProt annotated these genes.
# NB (corrected 2026-12-04): the earlier version took the baseline from predictions/uniprot/*_uniprot_collapsed_*, which is GO
# transferred from Drosophila BBH orthologs, not C. dipterum UniProt GO; 4,442 of its 'unannotated' genes had UniProt GO in 2023. Each predicted term is classified against the new UniProt terms of the same gene and
# aspect, as in Supplementary Fig. S1: hit (same term), close (direct parent/child), related (any ancestor/descendant), unrelated.
# Chance control: predicted term sets shuffled among the test genes (same method, aspect and set sizes).
# Usage: Rscript uniprot_temporal_validation.R      (paths are relative to this script)
suppressPackageStartupMessages({library(GO.db); library(AnnotationDbi)})
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
data_dir <- normalizePath(file.path(here, "../../../data"))
out_dir <- Sys.getenv("OUT_DIR", file.path(here, "../results")); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)   # OUT_DIR added 6 Dec 2026
set.seed(1)

read_map <- function(path) {            # gene (CD id) -> GO ids; accepts "|" or "," separators; skips symbol-keyed rows
  x <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
  x <- x[lengths(x) >= 2]
  ids <- regmatches(vapply(x, `[[`, "", 1), regexpr("CD[0-9]{5}", vapply(x, `[[`, "", 1)))
  keep <- grepl("CD[0-9]{5}", vapply(x, `[[`, "", 1))
  terms <- lapply(x[keep], function(r) unique(grep("^GO:[0-9]{7}$", strsplit(r[2], "[|,]")[[1]], value = TRUE)))
  m <- split(unlist(terms), rep(ids, lengths(terms)))
  m[lengths(m) > 0]
}
pred <- file.path(data_dir, Sys.getenv("PRED_DIR", "predictions_resolved_pruned"))   # FINAL (6 Dec 2026): ID-resolved, parent-pruned (is_a/part_of) predictions; PRED_DIR=predictions_resolved for unpruned
files <- function(o) list(
  `UniProt Drosophila-ortholog (BBH)` = sprintf("uniprot/MASTER_CD_UNIPROT_197152_uniprot_collapsed_%s.csv", o),
  ProtT5 = sprintf("prott5/MASTER_CD_UNIPROT_197152_prott5_collapsed_%s.csv", o),
  SeqVec = sprintf("seqvec/MASTER_CD_UNIPROT_197152_seqvec_collapsed_%s.csv", o),
  DeepGO = sprintf("deepgo/MASTER_CD_UNIPROT_197152_deepgo_collapsed_%s.csv", o),
  DeepGOPlus = sprintf("deepgoplus/MASTER_CD_UNIPROT_197152_deepgoplus_collapsed_%s.csv", o),
  HMMER = sprintf("hmmer/MASTER_CD_UNIPROT_197152_evaluefilter_PfamA_collapsed_%s.csv", o),
  OrthoFinder = sprintf("orthofinder/MASTER_CD_UNIPROT_197152_orthofinder_collapsed%s.csv", o),
  SwiftOrtho = sprintf("swiftortho/MASTER_CD_UNIPROT_197152_swiftortho_collapsed%s.csv", o),
  `Homology (HO aggregate)` = sprintf("aggregation_methods/MASTER_CD_UNIPROT_197152_homologybased%s_NOTDUP.csv", o),
  `Integrated (AGG)` = sprintf("aggregation_methods/MASTER_CD_UNIPROT_197152_aggregated_based_methods%s_NOTDUP.csv", o))

# genuine C. dipterum UniProt GO, July 2023 (any aspect) and reference gene set
snap <- unique(unlist(lapply(c("BP", "MF", "CC"), function(o) names(read_map(file.path(data_dir, sprintf("supp_fig_s1_inputs/uniprot_2023_mappings/uniprot_%s.tsv", o)))))))
ref <- unique(unlist(lapply(c("BP", "MF", "CC"), function(o) names(read_map(file.path(pred, sprintf("aggregation_methods/MASTER_CD_UNIPROT_197152_aggregated_based_methods%s_NOTDUP.csv", o)))))))
cohort_any <- setdiff(ref, snap)

# current UniProt terms per gene and aspect
cur <- read.delim(file.path(data_dir, "uniprot_current_2026-12-03/entries.tsv"), check.names = FALSE, colClasses = "character")
# One UniProt entry can list several CD gene models that encode an identical protein (121 entries, 151 extra genes):
# its GO terms are assigned to every listed gene model.
cds <- lapply(regmatches(paste(cur$`Gene Names`, cur$`Gene Names (ORF)`), gregexpr("CD[0-9]{5}", paste(cur$`Gene Names`, cur$`Gene Names (ORF)`))), unique)
col <- c(BP = "Gene Ontology (biological process)", MF = "Gene Ontology (molecular function)", CC = "Gene Ontology (cellular component)")
current <- lapply(col, function(cn) {
  t <- regmatches(cur[[cn]], gregexpr("GO:[0-9]{7}", cur[[cn]]))
  genes <- rep(cds, lengths(t)); terms <- rep(t, lengths(cds))
  pairs <- data.frame(gene = unlist(lapply(seq_along(t), function(i) rep(cds[[i]], each = length(t[[i]])))),
                      term = unlist(lapply(seq_along(t), function(i) rep(t[[i]], times = length(cds[[i]])))))
  lapply(split(pairs$term, pairs$gene), unique)
})

anc_env <- list(BP = GOBPANCESTOR, MF = GOMFANCESTOR, CC = GOCCANCESTOR)
par_env <- list(BP = GOBPPARENTS, MF = GOMFPARENTS, CC = GOCCPARENTS)
chi_env <- list(BP = GOBPCHILDREN, MF = GOMFCHILDREN, CC = GOCCCHILDREN)

classify <- function(P, R, o, A, PA, CH) {   # predicted terms P vs reference R -> category per predicted term
  vapply(P, function(p) {
    if (p %in% R) return("hit")
    if (any(R %in% c(PA[[p]], CH[[p]]))) return("close")
    if (any(R %in% A[[p]]) || any(vapply(R, function(r) p %in% A[[r]], TRUE))) return("related")
    "unrelated"
  }, "")
}
summ <- list(); per_gene <- list()
for (o in c("BP", "MF", "CC")) {
  valid <- keys(GO.db)[Ontology(keys(GO.db)) == o]
  R_all <- lapply(current[[o]], function(x) intersect(x, valid))
  R_all <- R_all[lengths(R_all) > 0]
  test <- intersect(cohort_any, names(R_all))
  fl <- files(o)
  maps <- lapply(fl, function(f) lapply(read_map(file.path(pred, f)), function(x) intersect(x, valid)))
  terms_needed <- unique(c(unlist(R_all[test]), unlist(lapply(maps, function(m) unlist(m[intersect(names(m), test)])))))
  terms_needed <- intersect(terms_needed, valid)
  A <- AnnotationDbi::mget(terms_needed, anc_env[[o]], ifnotfound = NA)
  PA <- AnnotationDbi::mget(terms_needed, par_env[[o]], ifnotfound = NA)
  CH <- AnnotationDbi::mget(terms_needed, chi_env[[o]], ifnotfound = NA)
  PA <- lapply(PA, names); PA <- lapply(AnnotationDbi::mget(terms_needed, par_env[[o]], ifnotfound = NA), function(v) if (all(is.na(v))) character(0) else unname(v))
  ho <- maps[["Homology (HO aggregate)"]]; no_ho <- setdiff(test, names(ho)[lengths(ho) > 0])
  for (subset in c("all test genes", "test genes without homology annotation")) for (meth in names(maps)) {
    gs <- if (subset == "all test genes") test else no_ho
    m <- maps[[meth]]; g <- intersect(gs, names(m)); g <- g[lengths(m[g]) > 0]
    if (!length(g)) next
    for (arm in c("observed", "shuffled")) {
      Pset <- if (arm == "observed") m[g] else setNames(m[g][sample(length(g))], g)
      cats <- lapply(g, function(x) classify(Pset[[x]], R_all[[x]], o, A, PA, CH))
      allc <- unlist(cats)
      gene_hit <- vapply(cats, function(cc) any(cc == "hit"), TRUE)
      gene_branch <- vapply(cats, function(cc) any(cc != "unrelated"), TRUE)
      summ[[length(summ) + 1]] <- data.frame(subset = subset, aspect = o, method = meth, arm = arm, test_genes = length(gs), genes_predicted = length(g),
        coverage_pct = round(100 * length(g) / length(gs), 1), predictions = length(allc),   # fixed 6 Dec 2026: denominator = genes in this subset (was length(test) for both subsets)
        hit_pct = round(100 * mean(allc == "hit"), 1), close_pct = round(100 * mean(allc == "close"), 1),
        related_pct = round(100 * mean(allc == "related"), 1), unrelated_pct = round(100 * mean(allc == "unrelated"), 1),
        branch_level_pct = round(100 * mean(allc != "unrelated"), 1),
        genes_with_hit_pct = round(100 * mean(gene_hit), 1), genes_with_branch_match_pct = round(100 * mean(gene_branch), 1),   # denominators: genes with a prediction (genes_predicted)
        genes_with_hit_pct_of_subset = round(100 * sum(gene_hit) / length(gs), 1), genes_with_branch_match_pct_of_subset = round(100 * sum(gene_branch) / length(gs), 1))   # denominators: all genes in the subset (test_genes)
    }
    message(o, " ", subset, " ", meth, " done (", length(g), " genes)")
  }
}
res <- do.call(rbind, summ)
write.table(res, file.path(out_dir, "TEMPORAL_VALIDATION_SUMMARY.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("cohort (no snapshot UniProt GO):", length(cohort_any), "genes\n")
