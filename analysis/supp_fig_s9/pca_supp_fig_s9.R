#!/usr/bin/env Rscript
# Supplementary Fig. 10 (renumbered 6 Dec 2026; was 9): PCA of all 20 samples, with stages labelled 1-3 (the published plot used the code stages 0-2; Fer's comment).
# Same input handling as analysis/differential_expression/code/01_reproduce_deseq2.R (lanes collapsed per library, genes with >= 15 counts),
# variance-stabilising transformation, top 500 most variable genes (DESeq2::plotPCA default), ellipses per stage (as in the legend).
# Usage: Rscript pca_supp_fig_s9.R  -> Supplementary_Figure_S9.{pdf,png} here; prints the variance explained (published: PC1 68%, PC2 13%)
suppressPackageStartupMessages({library(DESeq2); library(ggplot2)})
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
repo <- normalizePath(file.path(here, "../../data/rnaseq_input"))
md <- do.call(rbind, lapply(0:2, function(i) read.csv(file.path(repo, paste0("colData_stage", i, ".csv")), stringsAsFactors = FALSE)))
md$sample <- factor(paste0("sample", sub(".*_(\\d{2,3})UDI.*", "_\\1", md$id)))
md$condition <- relevel(factor(md$condition), "control"); md$stage <- as.integer(md$stage); rownames(md) <- md$id
ct <- read.csv(file.path(repo, "counts_genes.csv"), row.names = 1, check.names = FALSE); ct <- as.matrix(ct[, rownames(md)])
rownames(ct) <- sub("^.*(CD[0-9]+)$", "\\1", rownames(ct))
dds <- collapseReplicates(DESeqDataSetFromMatrix(ct, md, design = ~ condition + stage), md$sample)
dds <- dds[rowSums(counts(dds)) >= 15, ]
vsd <- vst(dds, blind = TRUE)
pc <- plotPCA(vsd, intgroup = c("stage", "condition"), returnData = TRUE); pv <- round(100 * attr(pc, "percentVar"))
cat("variance explained: PC1", pv[1], "% | PC2", pv[2], "%\n")
pc$PC2 <- -pc$PC2                              # sign of a PC is arbitrary: same orientation as the published plot
pc$Stage <- factor(c("0" = "Stage 1 (6-8 hpa)", "1" = "Stage 2 (48-72 hpa)", "2" = "Stage 3 (7 dpa)")[as.character(pc$stage)])
pc$Condition <- factor(ifelse(pc$condition == "regeneration", "regenerating", "contralateral control"), levels = c("regenerating", "contralateral control"))
g <- ggplot(pc, aes(PC1, PC2, colour = Stage, shape = Condition)) +
  stat_ellipse(aes(group = Stage), type = "t", level = 0.95, show.legend = FALSE) +
  geom_point(size = 3) + scale_colour_manual(values = c("#7CAE00", "#00BFC4", "#F8766D")) +
  labs(x = paste0("PC1: ", pv[1], "% variance"), y = paste0("PC2: ", pv[2], "% variance"), title = "All samples") +
  theme_gray(base_size = 12) + theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(here, "Supplementary_Figure_S9.pdf"), g, width = 8, height = 5)
ggsave(file.path(here, "Supplementary_Figure_S9.png"), g, width = 8, height = 5, dpi = 300)
