#!/usr/bin/env Rscript
# Does ProtT5 annotation replicate homology (HO) annotation, (1) gene by gene across the proteome and (2) in the GO enrichment of the
# regeneration gene sets? Inputs: final parent-pruned, ID-resolved predictions (data/predictions_resolved_pruned); HO = union of UniProt
# Drosophila-ortholog, SwiftOrtho, OrthoFinder and HMMER (mapping A, as in go_rerun_final.R; terms split on "|" and ","); T5 = ProtT5 only.
# Read-outs, for each HO term against the T5 term set: hierarchy class as in Supplementary Fig. 1 (exact; close = direct parent/child;
# related = other ancestor/descendant; unrelated) and Wang semantic similarity (best match; graph-based, independent of annotation corpora).
# Part 2 also compares the genes behind the enriched terms. Nulls: (1) T5 sets shuffled among genes; (2) random T5-tested term sets.
# Part 3: T5 enrichment in genes WITHOUT HO annotation, with the share of each term's significant genes from one SwiftOrtho APC group.
# Usage: Rscript t5_vs_ho_concordance.R [ncores]
suppressPackageStartupMessages({library(topGO); library(GO.db); library(GOSemSim); library(parallel)})
args <- commandArgs(TRUE); NC <- if (length(args)) as.integer(args[1]) else 4
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
REV <- normalizePath(file.path(here, "../..")); P <- file.path(REV, "data/predictions_resolved_pruned")
OUT <- file.path(here, "results"); dir.create(OUT, showWarnings = FALSE); set.seed(1)
M <- read.delim(file.path(REV, "analysis/differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv"), check.names = FALSE)
stopifnot(nrow(M) == 13894)

rd <- function(f) {                              # gene (CD) -> GO terms
  x <- strsplit(readLines(file.path(P, f), warn = FALSE), "\t", fixed = TRUE); x <- x[lengths(x) >= 2]
  g <- regmatches(vapply(x, `[[`, "", 1), regexpr("CD[0-9]{5}", vapply(x, `[[`, "", 1)))
  ok <- grepl("CD[0-9]{5}", vapply(x, `[[`, "", 1))
  t <- lapply(x[ok], function(r) grep("^GO:[0-9]{7}$", strsplit(r[2], "[|,]")[[1]], value = TRUE))
  m <- lapply(split(unlist(t), rep(g, lengths(t))), unique); m[lengths(m) > 0]
}
uni <- function(...) { l <- list(...); g <- unique(unlist(lapply(l, names))); setNames(lapply(g, function(k) unique(unlist(lapply(l, `[[`, k)))), g) }
source(file.path(REV, "analysis/go_pruning/prune_go.R"))
maps <- function(o) {
  ho <- uni(rd(sprintf("uniprot/MASTER_CD_UNIPROT_197152_uniprot_collapsed_%s.csv", o)), rd(sprintf("swiftortho/MASTER_CD_UNIPROT_197152_swiftortho_collapsed%s.csv", o)),
            rd(sprintf("orthofinder/MASTER_CD_UNIPROT_197152_orthofinder_collapsed%s.csv", o)), rd(sprintf("hmmer/MASTER_CD_UNIPROT_197152_evaluefilter_PfamA_collapsed_%s.csv", o)))
  ho <- lapply(ho, prune_terms, ont = o)         # union of pruned sources is re-pruned (as after mapping in go_rerun_final.R)
  valid <- keys(GO.db)[Ontology(keys(GO.db)) == o]
  f <- function(m) { m <- lapply(m, intersect, valid); m[lengths(m) > 0] }
  list(HO = f(ho), T5 = f(rd(sprintf("prott5/MASTER_CD_UNIPROT_197152_prott5_collapsed_%s.csv", o))))
}
PAR <- list(BP = as.list(GOBPPARENTS), MF = as.list(GOMFPARENTS), CC = as.list(GOCCPARENTS))
CHI <- list(BP = as.list(GOBPCHILDREN), MF = as.list(GOMFCHILDREN), CC = as.list(GOCCCHILDREN))
ANC <- list(BP = as.list(GOBPANCESTOR), MF = as.list(GOMFANCESTOR), CC = as.list(GOCCANCESTOR))
cls1 <- function(h, T, o) {                      # class of HO term h against T5 term set T
  if (h %in% T) return("exact")
  if (any(T %in% c(unname(PAR[[o]][[h]]), unname(CHI[[o]][[h]])))) return("close")
  if (any(T %in% ANC[[o]][[h]]) || any(vapply(T, function(t) h %in% ANC[[o]][[t]], TRUE))) return("related")
  "unrelated"
}
SD <- list(); simcache <- new.env()
wang_best <- function(H, T, o) {                 # for each HO term: max Wang similarity to any T5 term
  m <- termSim(H, T, SD[[o]], method = "Wang"); m[is.na(m)] <- 0; apply(m, 1, max)
}
lv <- c("exact", "close", "related", "unrelated")

# ---------------- Part 1: proteome, gene by gene ----------------
p1 <- list(); p1g <- list()
for (o in c("BP", "MF", "CC")) {
  SD[[o]] <- godata(ont = o, computeIC = FALSE); mp <- maps(o)
  g <- intersect(names(mp$HO), names(mp$T5)); message(o, ": genes with HO and T5 = ", length(g))
  sh <- setNames(mp$T5[g][sample(length(g))], g)
  for (arm in c("observed", "shuffled")) {
    T5 <- if (arm == "observed") mp$T5[g] else sh
    r <- mclapply(g, function(x) { H <- mp$HO[[x]]; T <- T5[[x]]
      c(classes = list(vapply(H, cls1, "", T = T, o = o)), wang = list(wang_best(H, T, o))) }, mc.cores = NC)
    cl <- unlist(lapply(r, `[[`, "classes")); wb <- unlist(lapply(r, `[[`, "wang"))
    p1[[length(p1) + 1]] <- data.frame(aspect = o, arm = arm, genes = length(g), HO_terms = length(cl),
      t(setNames(round(100 * as.numeric(table(factor(cl, lv))) / length(cl), 1), paste0(lv, "_pct"))),
      exact_or_close_pct = round(100 * mean(cl %in% c("exact", "close")), 1), same_branch_pct = round(100 * mean(cl != "unrelated"), 1),
      wang_best_mean = round(mean(wb), 3), wang_best_median = round(median(wb), 3),
      genes_mean_wang_bma = round(mean(vapply(r, function(z) mean(z$wang), 0)), 3))
    message("  ", arm, " done")
  }
}
write.table(do.call(rbind, p1), file.path(OUT, "PART1_PROTEOME_HO_vs_T5.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------- Part 2: enrichment on the same genes ----------------
nine <- c("CD04199","CD04200","CD09117","CD09814","CD12383","CD13311","CD13313","CD13390","CD13420")
sel <- function(name) {                          # as in go_rerun_final.R
  p <- function(c) M[[paste0(c, "_padj")]]; l <- function(c) M[[paste0(c, "_log2FoldChange")]]
  st <- c(stage1 = "stage_0_regeneration_vs_control", stage2 = "stage_1_regeneration_vs_control", stage3 = "stage_2_regeneration_vs_control")
  parts <- strsplit(name, "_")[[1]]
  if (parts[1] %in% names(st)) { c <- st[[parts[1]]]; ok <- !is.na(p(c)) & p(c) < 0.05; return(M$gene[ok & if (parts[2] == "up") l(c) >= 1 else l(c) <= -1]) }
  c <- paste0(c(early = "time_0_1", late = "time_1_2")[[parts[1]]], "_", c(temporal = "regeneration", interaction = "interactions")[[parts[2]]])
  M$gene[!is.na(p(c)) & p(c) < 0.05]
}
SETS <- c("stage1_up","stage1_down","stage2_up","stage2_down","stage3_up","stage3_down","early_temporal","late_temporal","early_interaction","late_interaction")
enrich <- function(g2g, univ, genes, o) {
  gl <- factor(as.integer(univ %in% genes), levels = 0:1); names(gl) <- univ
  go <- suppressMessages(new("topGOdata", ontology = o, allGenes = gl, annot = annFUN.gene2GO, gene2GO = g2g[univ]))
  pv <- score(suppressMessages(runTest(go, algorithm = "weight01", statistic = "fisher")))
  tab <- data.frame(GO.ID = names(pv), p = unname(pv)); tab$padj <- p.adjust(tab$p, "BH"); tab$Term <- Term(tab$GO.ID)
  st <- termStat(go, tab$GO.ID); tab$Annotated <- st$Annotated; tab$Significant <- st$Significant
  keep <- tab$GO.ID[tab$p < 0.01]; mem <- genesInTerm(go, keep)
  tab$genes <- ""; tab$genes[match(keep, tab$GO.ID)] <- vapply(keep, function(id) paste(sort(intersect(mem[[id]], genes)), collapse = ","), "")
  tab[order(tab$p), ]
}
o <- "BP"; mp <- maps(o); SD[[o]] <- godata(ont = o, computeIC = FALSE)
U2 <- intersect(intersect(names(mp$HO), names(mp$T5)), M$gene)
noho <- setdiff(intersect(names(mp$T5), M$gene), names(mp$HO))
message("Part 2 universe (tested, HO and T5 BP): ", length(U2), " | Part 3 universe (tested, T5 but no HO BP): ", length(noho))
# APC groups for Part 3
apc <- strsplit(readLines(file.path(REV, "data/orthology/MASTER_CD_UNIPROT_197152_23_APC_MASTER_GENES_60.apc.OG.tsv")), "\t")
g2apc <- list(); for (r in apc) for (v in r[-1]) if (startsWith(v, "Cloeon|")) { k <- sub("^CLODIP_2_", "", sub("^Cloeon\\|", "", v)); g2apc[[k]] <- c(g2apc[[k]], r[1]) }
p2 <- list(); p2terms <- list(); p3 <- list()
for (s in SETS) {
  genes <- intersect(sel(s), U2); if (length(genes) < 5) next
  eh <- enrich(mp$HO, U2, genes, o); et <- enrich(mp$T5, U2, genes, o)
  H <- eh$GO.ID[eh$p < 0.01]; T <- et$GO.ID[et$p < 0.01]
  Hf <- eh$GO.ID[eh$padj < 0.05]; Tf <- et$GO.ID[et$padj < 0.05]
  if (length(H) && length(T)) {
    cl <- vapply(H, cls1, "", T = T, o = o); wb <- wang_best(H, T, o)
    pool <- et$GO.ID[et$Annotated >= 2]                  # null: random T5-tested terms, same number as T
    nullw <- replicate(200, mean(wang_best(H, sample(pool, length(T)), o)))
    nullc <- replicate(200, mean(vapply(H, cls1, "", T = sample(pool, length(T)), o = o) != "unrelated"))
    gh <- unique(unlist(strsplit(eh$genes[eh$p < 0.01], ","))); gt <- unique(unlist(strsplit(et$genes[et$p < 0.01], ",")))
    p2[[length(p2) + 1]] <- data.frame(set = s, universe = length(U2), DE_genes = length(genes), HO_terms_p01 = length(H), T5_terms_p01 = length(T),
      HO_FDR05 = length(Hf), T5_FDR05 = length(Tf), t(setNames(as.numeric(table(factor(cl, lv))), paste0("HO_terms_", lv))),
      same_branch_pct = round(100 * mean(cl != "unrelated"), 1), same_branch_null_pct = round(100 * mean(nullc), 1),
      wang_bma = round(mean(wb), 3), wang_bma_null = round(mean(nullw), 3), wang_null_q95 = round(quantile(nullw, .95), 3),
      wang_empirical_p = mean(nullw >= mean(wb)), genes_HO_terms = length(gh), genes_T5_terms = length(gt), genes_shared = length(intersect(gh, gt)),
      genes_shared_pct_of_HO = round(100 * length(intersect(gh, gt)) / max(1, length(gh)), 1))
    p2terms[[length(p2terms) + 1]] <- data.frame(set = s, HO_term = H, HO_name = Term(H), class_vs_T5 = cl, best_wang = round(wb, 3),
      best_T5_term = vapply(H, function(h) { m <- termSim(h, T, SD[[o]], method = "Wang"); m[is.na(m)] <- 0; T[which.max(m)] }, ""),
      HO_FDR05 = H %in% Hf)
    p2terms[[length(p2terms)]]$best_T5_name <- Term(p2terms[[length(p2terms)]]$best_T5_term)
  }
  # Part 3
  g3 <- intersect(sel(s), noho)
  if (length(g3) >= 5) {
    e3 <- enrich(mp$T5, noho, g3, o); e3 <- e3[e3$p < 0.01, ]
    for (i in seq_len(nrow(e3))) { gg <- strsplit(e3$genes[i], ",")[[1]]
      fam <- unlist(lapply(gg, function(x) unique(g2apc[[x]]))); top <- if (length(fam)) sort(table(fam), decreasing = TRUE)[1] else NULL
      p3[[length(p3) + 1]] <- data.frame(set = s, universe = length(noho), DE_genes = length(g3), GO.ID = e3$GO.ID[i], Term = e3$Term[i], p = signif(e3$p[i], 3),
        padj = signif(e3$padj[i], 3), significant = e3$Significant[i], annotated = e3$Annotated[i],
        top_APC_group = if (is.null(top)) NA else names(top), top_group_genes = if (is.null(top)) 0 else as.integer(top),
        top_group_share_pct = if (is.null(top)) 0 else round(100 * as.integer(top) / length(gg), 1), genes = e3$genes[i]) }
  }
  message("set ", s, " done")
}
write.table(do.call(rbind, p2), file.path(OUT, "PART2_ENRICHMENT_SAME_GENES_SUMMARY.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, p2terms), file.path(OUT, "PART2_HO_TERMS_vs_T5.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, p3), file.path(OUT, "PART3_T5_ENRICHMENT_GENES_WITHOUT_HO.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("DONE")
