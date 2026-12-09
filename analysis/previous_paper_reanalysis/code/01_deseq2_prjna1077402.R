#!/usr/bin/env Rscript
# Re-analysis of Martin-Blanco et al. 2024 (Open Biol 14:240118; BioProject PRJNA1077402): DESeq2 on featureCounts gene counts produced on
# Pegasus (STAR -> GCA_902829235.1 CLODIP2; see peg:~/cloeon_prjna1077402/pipeline.sh). Lanes (SRA runs) are summed per BioSample.
# Groups (sample_title): ST0 = gills removed at amputation; ST1_A / ST1_C = regenerating / contralateral gills at 2 dpa (paper: Reg1 / Con1);
# ST2_A / ST2_C = regenerating / contralateral at 4 dpa (Reg2 / Con2).
# Their Methods do not state the DESeq2 design, so two set-ups are run and compared with the published numbers
# (2-3 dpa: 2,232 DE genes, 338 up / 1,844 down; 4-5 dpa: 365, 32 up / 333 down; padj < 0.05 per their Dataset S5-S7 description):
#   "all"      : one model with all 15 samples, design ~ group, contrasts Reg1-Con1, Reg2-Con2, Reg2-Reg1
#   "pairwise" : separate models with only the two groups compared
# Also reported with this paper's thresholds (padj < 0.05 and |log2FC| >= 1).
# Usage: Rscript 01_deseq2_prjna1077402.R <counts_exon.txt> <runs.tsv> <outdir>
suppressPackageStartupMessages({library(DESeq2)})
a <- commandArgs(TRUE); fc <- a[1]; runs_f <- a[2]; out <- a[3]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
ct <- read.delim(fc, comment.char = "#", check.names = FALSE)
genes <- sub("^CLODIP_2_", "", ct$Geneid); m <- as.matrix(ct[, -(1:6)]); rownames(m) <- genes
colnames(m) <- sub("\\.Aligned\\.out\\.bam$", "", basename(colnames(m)))
runs <- read.delim(runs_f)
smp <- runs$sample_alias[match(colnames(m), runs$run_accession)]; stopifnot(!anyNA(smp))
m <- t(rowsum(t(m), smp))                                           # sum lanes per sample
title <- runs$sample_title[match(colnames(m), runs$sample_alias)]
grp <- ifelse(grepl("^Stage0", title), "ST0", ifelse(grepl("Stage1 regenerating", title), "Reg1", ifelse(grepl("Stage1 contralateral", title), "Con1",
       ifelse(grepl("Stage2 regenerating", title), "Reg2", ifelse(grepl("Stage2 contralateral", title), "Con2", NA)))))
stopifnot(!anyNA(grp)); cd <- data.frame(row.names = colnames(m), group = factor(grp), title = title)
print(table(cd$group))
write.table(m, file.path(out, "counts_per_sample.tsv"), sep = "\t", quote = FALSE)
write.table(cd, file.path(out, "samples.tsv"), sep = "\t", quote = FALSE)
contr <- list(Reg1_vs_Con1 = c("Reg1", "Con1"), Reg2_vs_Con2 = c("Reg2", "Con2"), Reg2_vs_Reg1 = c("Reg2", "Reg1"))
summ <- list()
dds_all <- DESeq(DESeqDataSetFromMatrix(m, cd, ~ group), quiet = TRUE)
for (n in names(contr)) {
  for (mode in c("all", "pairwise")) {
    if (mode == "all") { res <- results(dds_all, contrast = c("group", contr[[n]])) } else {
      keep <- cd$group %in% contr[[n]]; cd2 <- droplevels(cd[keep, , drop = FALSE])
      d2 <- DESeq(DESeqDataSetFromMatrix(m[, keep], cd2, ~ group), quiet = TRUE); res <- results(d2, contrast = c("group", contr[[n]])) }
    r <- as.data.frame(res); r$gene <- rownames(r)
    write.table(r[, c("gene", setdiff(names(r), "gene"))], file.path(out, sprintf("DE_%s_%s.tsv", n, mode)), sep = "\t", quote = FALSE, row.names = FALSE)
    s <- !is.na(r$padj) & r$padj < 0.05; s1 <- s & abs(r$log2FoldChange) >= 1
    summ[[length(summ) + 1]] <- data.frame(contrast = n, model = mode, padj05 = sum(s), up = sum(s & r$log2FoldChange > 0), down = sum(s & r$log2FoldChange < 0),
                                           padj05_fc1 = sum(s1), up_fc1 = sum(s1 & r$log2FoldChange > 0), down_fc1 = sum(s1 & r$log2FoldChange < 0))
  }
}
summ <- do.call(rbind, summ); print(summ, row.names = FALSE)
write.table(summ, file.path(out, "DE_SUMMARY.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pdf(file.path(out, "PCA.pdf"), 5, 4); print(plotPCA(vst(dds_all), intgroup = "group")); dev.off()
