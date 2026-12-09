#!/usr/bin/env Rscript
# DESeq2 results for their data under the setting closest to the published totals (all 15 samples, lfcThreshold = log2(1.5), greaterAbs)
# Usage: Rscript 05_lfc_threshold_tables.R <results dir>
suppressPackageStartupMessages({library(DESeq2)})
d <- commandArgs(TRUE)[1]
m <- as.matrix(read.delim(file.path(d, "counts_per_sample.tsv"), check.names = FALSE)); cd <- read.delim(file.path(d, "samples.tsv")); cd$group <- factor(cd$group)
dds <- DESeq(DESeqDataSetFromMatrix(m, cd, ~ group), quiet = TRUE)
for (pr in list(c("Reg1", "Con1"), c("Reg2", "Con2"))) {
  r <- results(dds, contrast = c("group", pr), lfcThreshold = log2(1.5), altHypothesis = "greaterAbs", alpha = 0.05)
  write.table(data.frame(gene = rownames(r), as.data.frame(r)), file.path(d, sprintf("DE_%s_vs_%s_all_lfcThr1.5.tsv", pr[1], pr[2])), sep = "\t", quote = FALSE, row.names = FALSE)
}
