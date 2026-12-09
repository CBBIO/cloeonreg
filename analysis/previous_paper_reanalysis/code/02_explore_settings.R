#!/usr/bin/env Rscript
# Which DESeq2 settings reproduce the published DE numbers of Martin-Blanco et al. 2024? (2-3 dpa: 2,232 = 338 up / 1,844 down;
# 4-5 dpa: 365 = 32 up / 333 down). Input: counts_per_sample.tsv + samples.tsv written by 01_deseq2_prjna1077402.R.
# Usage: Rscript 02_explore_settings.R <results dir>
suppressPackageStartupMessages({library(DESeq2)})
d <- commandArgs(TRUE)[1]
m <- as.matrix(read.delim(file.path(d, "counts_per_sample.tsv"), check.names = FALSE)); cd <- read.delim(file.path(d, "samples.tsv"))
cd$group <- factor(cd$group)
cnt <- function(r, thr = 0.05, fc = 0) { s <- !is.na(r$padj) & r$padj < thr & abs(r$log2FoldChange) >= fc
  c(n = sum(s), up = sum(s & r$log2FoldChange > 0), down = sum(s & r$log2FoldChange < 0)) }
out <- list()
run <- function(lab, grp, filt = NULL, design = ~ group, ...) {
  keep <- cd$group %in% grp; mm <- m[, keep]; cc <- droplevels(cd[keep, , drop = FALSE])
  if (!is.null(filt)) mm <- mm[filt(mm), ]
  dds <- DESeq(DESeqDataSetFromMatrix(mm, cc, design), quiet = TRUE)
  for (pr in list(c("Reg1", "Con1"), c("Reg2", "Con2"))) if (all(pr %in% grp)) {
    r <- results(dds, contrast = c("group", pr), alpha = 0.05)
    rl <- results(dds, contrast = c("group", pr), lfcThreshold = 1, altHypothesis = "greaterAbs", alpha = 0.05)
    out[[length(out) + 1]] <<- data.frame(setting = lab, contrast = paste(pr, collapse = "_vs_"),
      t(cnt(r)), fc1 = t(cnt(r, fc = 1)), lfcThr1 = t(cnt(rl)), padj01 = t(cnt(r, 0.01)), padj01_fc1 = t(cnt(r, 0.01, 1)))
  }
}
ALL <- levels(cd$group)
run("all15", ALL); run("pairwise", c("Reg1", "Con1")); run("pairwise", c("Reg2", "Con2"))
run("reg_con_only12", c("Reg1", "Con1", "Reg2", "Con2"))
run("all15_minCount10in3", ALL, filt = function(x) rowSums(x >= 10) >= 3)
run("all15_rowMean50", ALL, filt = function(x) rowMeans(x) >= 50)
res <- do.call(rbind, out); print(res, row.names = FALSE)
write.table(res, file.path(d, "SETTINGS_EXPLORATION.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
