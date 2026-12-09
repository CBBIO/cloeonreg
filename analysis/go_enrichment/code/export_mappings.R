#!/usr/bin/env Rscript
# Export the three gene-level GO mappings used for the enrichment tests (as built in go_rerun_final.R, final parent-pruned version):
#   HO  = union of UniProt D. melanogaster ortholog-based, SwiftOrtho, OrthoFinder and HMMER annotations
#   T5  = ProtT5 > SeqVec > homology > DeepGO+   (first non-empty source per gene and aspect)
#   AGG = homology > ProtT5 > SeqVec > DeepGO+
# Output: <outdir>/<HO|T5|AGG>_<BP|MF|CC>.tsv  (gene, source_of_terms, GO terms separated by ",")
# Usage: Rscript export_mappings.R <outdir>      (PRED_BASE = data/predictions_resolved by default)
suppressPackageStartupMessages({library(dplyr); library(readr); library(stringr); library(purrr)})
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
outdir <- commandArgs(TRUE)[1]; dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
base <- normalizePath(Sys.getenv("PRED_BASE", file.path(here, "../../../data/predictions_resolved")))
source(file.path(here, "../../go_pruning/prune_go.R")); message(GO_PRUNE_VERSION)
rd <- function(path) read_tsv(path, col_names = c("gene", "go"), show_col_types = FALSE) %>%
  mutate(g = str_extract(gene, "CD\\d+")) %>% filter(!is.na(g)) %>% mutate(go = str_split(go, "[|,]")) %>%
  group_by(g) %>% summarise(go = list(unique(unlist(go))), .groups = "drop") %>% { setNames(.$go, .$g) }
homology <- c("uniprot", "swiftortho", "orthofinder", "hmmer")
for (o in c("BP", "MF", "CC")) {
  f <- c(prott5 = sprintf("prott5/MASTER_CD_UNIPROT_197152_prott5_collapsed_%s.csv", o), seqvec = sprintf("seqvec/MASTER_CD_UNIPROT_197152_seqvec_collapsed_%s.csv", o),
         swiftortho = sprintf("swiftortho/MASTER_CD_UNIPROT_197152_swiftortho_collapsed%s.csv", o), orthofinder = sprintf("orthofinder/MASTER_CD_UNIPROT_197152_orthofinder_collapsed%s.csv", o),
         hmmer = sprintf("hmmer/MASTER_CD_UNIPROT_197152_evaluefilter_PfamA_collapsed_%s.csv", o), deepgoplus = sprintf("deepgoplus/MASTER_CD_UNIPROT_197152_deepgoplus_collapsed_%s.csv", o),
         uniprot = sprintf("uniprot/MASTER_CD_UNIPROT_197152_uniprot_collapsed_%s.csv", o))
  m <- lapply(f, function(x) rd(file.path(base, x)))
  genes <- sort(unique(unlist(lapply(m, names))))
  terms_of <- function(g, src) { x <- unique(unlist(lapply(src, function(s) m[[s]][[g]]))); x[!is.na(x) & x != ""] }
  pri <- list(HO = list(homology), T5 = list("prott5", "seqvec", homology, "deepgoplus"), AGG = list(homology, "prott5", "seqvec", "deepgoplus"))
  for (lbl in names(pri)) {
    rows <- lapply(genes, function(g) { for (grp in pri[[lbl]]) { x <- terms_of(g, grp); if (length(x)) return(c(g, if (length(grp) > 1) "homology" else grp, paste(prune_terms(x, o), collapse = ","))) }; NULL })
    tab <- do.call(rbind, rows[lengths(rows) > 0]); colnames(tab) <- c("gene", "source", "GO")
    write.table(tab, file.path(outdir, sprintf("%s_%s.tsv", lbl, o)), sep = "\t", quote = FALSE, row.names = FALSE)
    message(lbl, " ", o, ": ", nrow(tab), " genes")
  }
}
