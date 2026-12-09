#!/usr/bin/env Rscript
# Are their themes also enriched among DE genes that have NO UniProt fly-ortholog BP annotation (invisible to their analysis), using our
# integrated (AGG: homology + ProtT5) or ProtT5-only annotations? Universe = tested genes without fly-ortholog BP annotation but with a BP
# annotation from the source. One-sided Fisher, up/down separately, BH within source. Contrasts: their 2-3 and 4-5 dpa (regen vs contralateral).
# Usage: Rscript 09_themes_in_newly_annotated.R
suppressPackageStartupMessages(library(GO.db))
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); H <- dirname(here); R <- dirname(dirname(H))
P <- file.path(R, "data/predictions_resolved_pruned"); rd <- file.path(H, "results_rsubread_exon")
read_ann <- function(f, sep) { l <- readLines(f); p <- strsplit(l, "\t"); g <- sub("^CLODIP_2_", "", sapply(p, `[`, 1))
  go <- lapply(p, function(x) if (length(x) > 1) unlist(strsplit(x[2], sep)) else character(0)); names(go) <- g; go[lengths(go) > 0] }
fly <- names(read_ann(file.path(P, "uniprot/MASTER_CD_UNIPROT_197152_uniprot_collapsed_BP.csv"), "\\|"))
ann <- list(AGG = read_ann(file.path(P, "aggregation_methods/MASTER_CD_UNIPROT_197152_aggregated_based_methodsBP_NOTDUP.csv"), ","),
            ProtT5 = read_ann(file.path(P, "prott5/MASTER_CD_UNIPROT_197152_prott5_collapsed_BP.csv"), "\\|"))
themes <- c("mitotic cell cycle" = "GO:0000278", "DNA replication" = "GO:0006260", "chromatin organization" = "GO:0006325", "nucleosome assembly" = "GO:0006334",
            "ribosome biogenesis" = "GO:0042254", "protein folding" = "GO:0006457", "proteasome-mediated ubiquitin-dependent catabolism" = "GO:0043161",
            "protein neddylation" = "GO:0045116", "ion transmembrane transport" = "GO:0034220", "neuropeptide signaling pathway" = "GO:0007218",
            "sensory perception" = "GO:0007600", "synapse organization" = "GO:0050808")
off <- as.list(GOBPOFFSPRING)
loadt <- function(f) { d <- read.delim(f); d$gene <- sub("^CLODIP_2_", "", d$gene); d }
con <- list(their_2_3dpa = loadt(file.path(rd, "DE_Reg1_vs_Con1_pairwise.tsv")), their_4_5dpa = loadt(file.path(rd, "DE_Reg2_vs_Con2_pairwise.tsv")))
rows <- list()
for (src in names(ann)) { A <- ann[[src]]; A <- A[setdiff(names(A), fly)]
  mem <- lapply(themes, function(id) { ids <- c(id, off[[id]]); names(A)[vapply(A, function(g) any(g %in% ids), logical(1))] })
  for (cn in names(con)) { d <- con[[cn]]; u <- intersect(d$gene[!is.na(d$padj)], names(A))
    for (dir in c("up", "down")) { s <- intersect(d$gene[!is.na(d$padj) & d$padj < 0.05 & abs(d$log2FoldChange) >= 1 & (if (dir == "up") d$log2FoldChange > 0 else d$log2FoldChange < 0)], u)
      for (th in names(themes)) { t <- intersect(mem[[th]], u); a <- length(intersect(s, t))
        ft <- fisher.test(matrix(c(a, length(s) - a, length(t) - a, length(u) - length(s) - length(t) + a), 2), alternative = "greater")
        rows[[length(rows) + 1]] <- data.frame(annotation = src, contrast = cn, direction = dir, theme = th, universe = length(u), theme_genes = length(t),
          DE_genes = length(s), in_theme = a, expected = round(length(s) * length(t) / length(u), 1), odds_ratio = round(unname(ft$estimate), 2), p = ft$p.value) } } } }
tt <- do.call(rbind, rows); tt$padj_BH <- ave(tt$p, tt$annotation, FUN = function(p) p.adjust(p, "BH"))
write.table(tt, file.path(H, "comparison/09_themes_in_genes_without_fly_ortholog.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
