#!/usr/bin/env Rscript
# Bundled copy for the revised manuscript (2026-12-03). Original: cloeon_codex/integrated_regeneration_analysis/scripts/.
# Only input/output paths were changed; the statistics are untouched.
# Reuses size factors from Phase 1; this does not refit differential-expression models.
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
data_dir <- normalizePath(file.path(here, "../../../data"))   # revised_2026-12-02/data
out <- normalizePath(file.path(here, ".."))   # analysis/differential_expression
source <- file.path(data_dir, "rnaseq_input/counts_genes.csv")
meta <- read.csv(file.path(out,"data_processed/collapsed_sample_metadata.csv"), row.names=1)
model <- readRDS(file.path(out,"data_processed/model_input_summary.rds"))
counts <- read.csv(source, row.names=1, check.names=FALSE)
rownames(counts) <- sub("^.*(CD[0-9]+)$", "\\1", rownames(counts))
counts <- as.matrix(counts[model$genes,])
sample_ids <- sub(".*_(\\d{2,3})UDI.*", "sample_\\1", colnames(counts))
collapsed <- vapply(rownames(meta),function(id) rowSums(counts[,sample_ids==id,drop=FALSE]),numeric(nrow(counts)))
stopifnot(identical(colnames(collapsed),rownames(meta)), all(colSums(collapsed)>0))
norm <- sweep(collapsed,2,model$sizeFactors[colnames(collapsed)],"/")
groups <- paste0("stage",meta$stage,"_",meta$condition)
means <- sapply(unique(groups),function(g) rowMeans(norm[,groups==g,drop=FALSE]))
full <- data.frame(gene=rownames(norm),norm,means,check.names=FALSE)
write.table(full,file.path(out,"data_processed/02_NORMALIZED_EXPRESSION.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("genes",nrow(full),"biological samples",ncol(norm),"groups",ncol(means),"\n")
