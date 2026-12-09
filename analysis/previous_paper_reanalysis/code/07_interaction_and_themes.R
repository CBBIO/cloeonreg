#!/usr/bin/env Rscript
# (1) Condition x time interaction in the Martin-Blanco et al. 2024 data, with the model used for this study's interaction analysis
#     (analysis/differential_expression/code/01_reproduce_deseq2.R): Reg1, Con1, Reg2, Con2; design ~ condition + time + condition:time;
#     genes with >= 15 counts; Wald tests -> control time effect, regeneration time effect, interaction.
# (2) Their headline GO themes tested in every contrast of both studies: genes annotated with the theme term or any descendant
#     (GO.db), one-sided Fisher tests for up- and down-regulated genes separately; universe = tested genes with any BP annotation of that source.
#     DE: padj < 0.05 and |log2FC| >= 1 for stage-specific and temporal contrasts; padj < 0.05 for interactions (as in this study).
# Usage: Rscript 07_interaction_and_themes.R
suppressPackageStartupMessages({library(DESeq2); library(GO.db)})
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); H <- dirname(here); R <- dirname(dirname(H))
out <- file.path(H, "comparison"); rd <- file.path(H, "results_rsubread_exon")
m <- as.matrix(read.delim(file.path(rd, "counts_per_sample.tsv"), check.names = FALSE)); cd <- read.delim(file.path(rd, "samples.tsv"))
k <- cd$group %in% c("Reg1", "Con1", "Reg2", "Con2"); m <- m[, k]; cd <- cd[k, ]
cd$condition <- relevel(factor(ifelse(grepl("^Reg", cd$group), "regeneration", "control")), "control")
cd$time <- relevel(factor(ifelse(grepl("1$", cd$group), "early", "late")), "early")
dds <- DESeqDataSetFromMatrix(m, cd, ~ condition + time + condition:time); dds <- dds[rowSums(counts(dds)) >= 15, ]
dds <- DESeq(dds, test = "Wald", quiet = TRUE); print(resultsNames(dds))
res <- list(their_control_late_vs_early = results(dds, name = "time_late_vs_early"),
            their_regen_late_vs_early = results(dds, list(c("time_late_vs_early", "conditionregeneration.timelate"))),
            their_interaction = results(dds, name = "conditionregeneration.timelate"))
fix <- function(r) { d <- data.frame(gene = sub("^CLODIP_2_", "", rownames(r)), as.data.frame(r)); d }
for (n in names(res)) write.table(fix(res[[n]]), file.path(out, paste0("07_", n, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
summ <- do.call(rbind, lapply(names(res), function(n) { r <- res[[n]]; s <- !is.na(r$padj) & r$padj < 0.05; s1 <- s & abs(r$log2FoldChange) >= 1
  data.frame(contrast = n, padj05 = sum(s), up = sum(s & r$log2FoldChange > 0), down = sum(s & r$log2FoldChange < 0), padj05_fc1 = sum(s1)) }))
print(summ); write.table(summ, file.path(out, "07_interaction_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# --- (2) themes
themes <- c("mitotic cell cycle" = "GO:0000278", "DNA replication" = "GO:0006260", "DNA repair" = "GO:0006281", "chromatin organization" = "GO:0006325",
            "nucleosome assembly" = "GO:0006334", "ribosome biogenesis" = "GO:0042254", "protein folding" = "GO:0006457",
            "proteasome-mediated ubiquitin-dependent catabolism" = "GO:0043161", "protein neddylation" = "GO:0045116",
            "ion transmembrane transport" = "GO:0034220", "neuropeptide signaling pathway" = "GO:0007218", "synapse organization" = "GO:0050808",
            "sensory perception" = "GO:0007600")
off <- as.list(GOBPOFFSPRING)
P <- file.path(R, "data/predictions_resolved_pruned")   # FINAL (6 Dec 2026): parent-pruned (is_a/part_of)
read_ann <- function(f, sep) { l <- readLines(f); p <- strsplit(l, "\t"); g <- sub("^CLODIP_2_", "", sapply(p, `[`, 1))
  go <- lapply(p, function(x) if (length(x) > 1) unlist(strsplit(x[2], sep)) else character(0)); names(go) <- g; go[lengths(go) > 0] }
ann <- list(fly_ortholog = read_ann(file.path(P, "uniprot/MASTER_CD_UNIPROT_197152_uniprot_collapsed_BP.csv"), "\\|"),
            HO = read_ann(file.path(P, "aggregation_methods/MASTER_CD_UNIPROT_197152_homologybasedBP_NOTDUP.csv"), ","),
            AGG = read_ann(file.path(P, "aggregation_methods/MASTER_CD_UNIPROT_197152_aggregated_based_methodsBP_NOTDUP.csv"), ","))
loadt <- function(f) { d <- read.delim(f); d$gene <- sub("^CLODIP_2_", "", d$gene); d }
DEr <- file.path(R, "analysis/differential_expression/results")
con <- list(
  their_2_3dpa_reg_vs_con = list(loadt(file.path(rd, "DE_Reg1_vs_Con1_pairwise.tsv")), 1),
  their_4_5dpa_reg_vs_con = list(loadt(file.path(rd, "DE_Reg2_vs_Con2_pairwise.tsv")), 1),
  their_regen_late_vs_early = list(fix(res$their_regen_late_vs_early), 1),
  their_control_late_vs_early = list(fix(res$their_control_late_vs_early), 1),
  their_interaction = list(fix(res$their_interaction), 0),
  our_stage1_reg_vs_con = list(loadt(file.path(DEr, "stage_0_regeneration_vs_control.tsv")), 1),
  our_stage2_reg_vs_con = list(loadt(file.path(DEr, "stage_1_regeneration_vs_control.tsv")), 1),
  our_stage3_reg_vs_con = list(loadt(file.path(DEr, "stage_2_regeneration_vs_control.tsv")), 1),
  our_regen_stage1_to_2 = list(loadt(file.path(DEr, "time_0_1_regeneration.tsv")), 1),
  our_control_stage1_to_2 = list(loadt(file.path(DEr, "time_0_1_control.tsv")), 1),
  our_interaction_stage1_to_2 = list(loadt(file.path(DEr, "time_0_1_interactions.tsv")), 0))
rows <- list()
for (src in names(ann)) { A <- ann[[src]]
  mem <- lapply(themes, function(id) { ids <- c(id, off[[id]]); names(A)[vapply(A, function(g) any(g %in% ids), logical(1))] })
  for (cn in names(con)) { d <- con[[cn]][[1]]; fc <- con[[cn]][[2]]
    u <- intersect(d$gene[!is.na(d$padj)], names(A))
    for (dir in c("up", "down")) {
      s <- d$gene[!is.na(d$padj) & d$padj < 0.05 & abs(d$log2FoldChange) >= fc & (if (dir == "up") d$log2FoldChange > 0 else d$log2FoldChange < 0)]
      s <- intersect(s, u)
      for (th in names(themes)) { t <- intersect(mem[[th]], u); a <- length(intersect(s, t))
        ft <- fisher.test(matrix(c(a, length(s) - a, length(t) - a, length(u) - length(s) - length(t) + a), 2), alternative = "greater")
        rows[[length(rows) + 1]] <- data.frame(annotation = src, contrast = cn, direction = dir, theme = th, theme_genes = length(t), DE_genes = length(s),
                                               in_theme = a, expected = round(length(s) * length(t) / length(u), 1), odds_ratio = round(unname(ft$estimate), 2), p = ft$p.value) } } } }
tt <- do.call(rbind, rows); tt$padj_BH <- ave(tt$p, tt$annotation, FUN = function(p) p.adjust(p, "BH"))
write.table(tt, file.path(out, "08_theme_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
f <- tt[tt$annotation == "fly_ortholog", ]
f$cell <- ifelse(f$padj_BH < 0.05, sprintf("%d/%s*", f$in_theme, format(f$expected)), sprintf("%d/%s", f$in_theme, format(f$expected)))
w <- reshape(f[, c("theme", "contrast", "direction", "cell")], idvar = c("theme", "direction"), timevar = "contrast", direction = "wide")
names(w) <- sub("^cell\\.", "", names(w)); write.table(w, file.path(out, "08_theme_matrix_fly_ortholog.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
