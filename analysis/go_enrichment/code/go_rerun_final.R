#!/usr/bin/env Rscript
# GO enrichment rerun for the manuscript (S4-S6), reproducing the published pipeline
# (aggregated_enrichment.R: topGO weight01 + Fisher, BH over all scored terms; mappings built per gene
# by priority from the method files) but with the background restricted to the 13,894 DESeq2-tested genes.
#   HO  = homology_only  : union of UniProt, OrthoFinder, SwiftOrtho, HMMER
#   T5  = t5_first       : ProtT5 > SeqVec > homology > DeepGOPlus
#   AGG = homology_first : homology > ProtT5 > SeqVec > DeepGOPlus
# Usage: Rscript go_rerun_final.R <outdir> <BP|MF> <set1,set2,...> [universe: tested|original]
suppressPackageStartupMessages({library(topGO); library(dplyr); library(readr); library(stringr); library(purrr)})
args <- commandArgs(TRUE)
outdir <- args[1]; ontology <- args[2]; sets_wanted <- strsplit(args[3], ",")[[1]]
universe_mode <- if (length(args) >= 4) args[4] else "tested"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
method_base <- normalizePath(Sys.getenv("PRED_BASE", file.path(here, "../../../data/predictions_resolved")))   # default changed 6 Dec 2026 (audit): resolved inputs; set PRED_BASE=.../data/predictions only to reproduce the pre-ID-fix results   # default revised_2026-12-02/data/predictions; PRED_BASE=.../data/predictions_resolved for the ID-resolved files (4 Dec 2026)
M <- read.delim(file.path(here, "../../differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv"), check.names = FALSE)   # from analysis/differential_expression
stopifnot(nrow(M) == 13894)

# Separator fix (6 Dec 2026): the HMMER files separate GO terms with "," (all other sources use "|"); splitting on "|" only read every
# multi-term HMMER gene as one invalid ID (BP 314, MF 1,228, CC 17 genes). GO_SEP_PIPE_ONLY=1 reproduces the earlier behaviour.
GO_SEP <- if (Sys.getenv("GO_SEP_PIPE_ONLY", "0") == "1") "\\|" else "[|,]"
read_method_go <- function(path) {               # as in aggregated_enrichment.R
  read_tsv(path, col_names = c("gene", "go"), show_col_types = FALSE) %>%
    mutate(short_gene = str_extract(gene, "CD\\d+")) %>% filter(!is.na(short_gene)) %>%
    mutate(go = str_split(go, GO_SEP)) %>% dplyr::select(short_gene, go) %>%
    group_split(short_gene) %>% map(~ list(gene = unique(.x$short_gene), go = unique(unlist(.x$go)))) %>%
    set_names(map_chr(., ~ .x$gene)) %>% map(~ .x$go)
}
o <- ontology
method_files <- c(
  prott5 = sprintf("prott5/MASTER_CD_UNIPROT_197152_prott5_collapsed_%s.csv", o),
  seqvec = sprintf("seqvec/MASTER_CD_UNIPROT_197152_seqvec_collapsed_%s.csv", o),
  swiftortho = sprintf("swiftortho/MASTER_CD_UNIPROT_197152_swiftortho_collapsed%s.csv", o),
  orthofinder = sprintf("orthofinder/MASTER_CD_UNIPROT_197152_orthofinder_collapsed%s.csv", o),
  hmmer = sprintf("hmmer/MASTER_CD_UNIPROT_197152_evaluefilter_PfamA_collapsed_%s.csv", o),
  deepgoplus = sprintf("deepgoplus/MASTER_CD_UNIPROT_197152_deepgoplus_collapsed_%s.csv", o),
  uniprot = sprintf("uniprot/MASTER_CD_UNIPROT_197152_uniprot_collapsed_%s.csv", o))
stopifnot(all(file.exists(file.path(method_base, method_files))))
method_go <- map(method_files, ~ read_method_go(file.path(method_base, .x)))
message(paste(names(method_go), lengths(method_go), sep = "=", collapse = " "))
homology <- c("uniprot", "swiftortho", "orthofinder", "hmmer")
priorities <- list(
  HO = list(homology),
  T5 = list("prott5", "seqvec", homology, "deepgoplus"),
  AGG = list(homology, "prott5", "seqvec", "deepgoplus"))
all_genes <- unique(unlist(map(method_go, names)))
get_go <- function(gene, methods) { g <- character(); for (m in methods) g <- union(g, method_go[[m]][[gene]]); g[!is.na(g) & g != ""] }
build <- function(ord) { out <- list(); for (gene in all_genes) { g <- character(); for (grp in ord) { g <- get_go(gene, grp); if (length(g) > 0) break }; if (length(g) > 0) out[[gene]] <- g }; out }
# Parent-term pruning (6 Dec 2026, authors' final choice): PRUNE=1 (default) keeps the most specific terms per gene AFTER the union/priority
# mapping, with the is_a/part_of-only rule of analysis/go_pruning/prune_go.R. PRUNE=0 reproduces the unpruned results.
PRUNE <- Sys.getenv("PRUNE", "1") == "1"
if (PRUNE) { source(file.path(here, "../../go_pruning/prune_go.R")); message(GO_PRUNE_VERSION)
  build_unpruned <- build; build <- function(ord) lapply(build_unpruned(ord), prune_terms, ont = ontology) }

nine <- c("CD04199","CD04200","CD09117","CD09814","CD12383","CD13311","CD13313","CD13390","CD13420")
sel <- function(name) {
  p <- function(c) M[[paste0(c, "_padj")]]; l <- function(c) M[[paste0(c, "_log2FoldChange")]]
  st <- c(stage1 = "stage_0_regeneration_vs_control", stage2 = "stage_1_regeneration_vs_control", stage3 = "stage_2_regeneration_vs_control")
  parts <- strsplit(name, "_")[[1]]
  if (parts[1] %in% names(st)) { c <- st[[parts[1]]]; ok <- !is.na(p(c)) & p(c) < 0.05
    return(M$gene[ok & if (parts[2] == "up") l(c) >= 1 else l(c) <= -1]) }
  code <- c(early = "time_0_1", late = "time_1_2")[[parts[1]]]
  kind <- c(temporal = "regeneration", interaction = "interactions")[[parts[2]]]
  c <- paste0(code, "_", kind); g <- M$gene[!is.na(p(c)) & p(c) < 0.05]
  if (length(parts) >= 3 && parts[3] == "minus9") g <- setdiff(g, nine)
  g
}
summ <- list()
for (lbl in names(priorities)) {
  gene2go <- build(priorities[[lbl]])
  universe <- if (universe_mode == "tested") intersect(names(gene2go), M$gene) else names(gene2go)
  for (s in sets_wanted) {
    genes <- intersect(sel(s), universe)
    if (length(genes) < 5) { message("skip ", lbl, " ", s, " (", length(genes), " annotated genes)"); next }
    gl <- factor(as.integer(universe %in% genes), levels = c(0, 1)); names(gl) <- universe
    go <- suppressMessages(new("topGOdata", ontology = ontology, allGenes = gl, annot = annFUN.gene2GO, gene2GO = gene2go))
    res <- suppressMessages(runTest(go, algorithm = "weight01", statistic = "fisher"))
    pv <- score(res)
    tab <- data.frame(GO.ID = names(pv), weight01_fisher = unname(pv))
    tab$padj <- p.adjust(tab$weight01_fisher, "BH")
    tab$Term <- Term(tab$GO.ID); st <- termStat(go, tab$GO.ID)
    tab$Annotated <- st$Annotated; tab$Significant <- st$Significant; tab$Expected <- round(st$Expected, 2)
    tab <- tab[order(tab$weight01_fisher), c("GO.ID", "Term", "Annotated", "Significant", "Expected", "weight01_fisher", "padj")]
    keep <- tab$GO.ID[tab$weight01_fisher < 0.01 | tab$padj < 0.05]
    members <- genesInTerm(go, keep)
    tab$significant_genes <- ""
    tab$significant_genes[match(keep, tab$GO.ID)] <- vapply(keep, function(id) paste(sort(intersect(members[[id]], genes)), collapse = ","), "")
    write_tsv(tab, file.path(outdir, paste0(s, "_", lbl, "_", ontology, ".tsv")))
    summ[[length(summ) + 1]] <- data.frame(set = s, method = lbl, ontology = ontology, universe = universe_mode, universe_n = length(universe),
      selected_n = length(genes), nominal_p01 = sum(tab$weight01_fisher < 0.01), fdr05 = sum(tab$padj < 0.05))
    message(lbl, " ", ontology, " ", s, " N=", length(universe), " k=", length(genes), " p<0.01=", sum(tab$weight01_fisher < 0.01), " FDR<0.05=", sum(tab$padj < 0.05))
  }
}
write_tsv(do.call(rbind, summ), file.path(outdir, paste0("SUMMARY_", ontology, ".tsv")))
