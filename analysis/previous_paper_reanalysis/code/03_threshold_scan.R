#!/usr/bin/env Rscript
# Scan of DESeq2 lfcThreshold (altHypothesis greaterAbs) and padj cut-off, pairwise and all-sample models, vs published 2,232 (338/1,844)
# and 365 (32/333). Usage: Rscript 03_threshold_scan.R <results dir>
suppressPackageStartupMessages({library(DESeq2)})
d <- commandArgs(TRUE)[1]
m <- as.matrix(read.delim(file.path(d, "counts_per_sample.tsv"), check.names = FALSE)); cd <- read.delim(file.path(d, "samples.tsv")); cd$group <- factor(cd$group)
fit <- function(grp) { k <- cd$group %in% grp; DESeq(DESeqDataSetFromMatrix(m[, k], droplevels(cd[k, , drop = FALSE]), ~ group), quiet = TRUE) }
models <- list(all15 = fit(levels(cd$group)), pw1 = fit(c("Reg1", "Con1")), pw2 = fit(c("Reg2", "Con2")))
out <- list()
for (mod in c("all15", "pw")) for (pr in list(c("Reg1", "Con1"), c("Reg2", "Con2"))) {
  dds <- if (mod == "all15") models$all15 else if (pr[1] == "Reg1") models$pw1 else models$pw2
  for (thr in c(0, 0.5, 0.585, 0.75, 1)) for (alpha in c(0.05, 0.1)) {
    r <- results(dds, contrast = c("group", pr), lfcThreshold = thr, altHypothesis = "greaterAbs", alpha = alpha)
    s <- !is.na(r$padj) & r$padj < alpha
    out[[length(out) + 1]] <- data.frame(model = mod, contrast = paste(pr, collapse = "_vs_"), lfcThreshold = thr, padj = alpha,
                                          n = sum(s), up = sum(s & r$log2FoldChange > 0), down = sum(s & r$log2FoldChange < 0))
  }
}
res <- do.call(rbind, out); print(res, row.names = FALSE)
write.table(res, file.path(d, "THRESHOLD_SCAN.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
