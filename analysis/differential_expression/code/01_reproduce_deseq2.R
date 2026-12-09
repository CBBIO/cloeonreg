#!/usr/bin/env Rscript
# Bundled copy for the revised manuscript (2026-12-03). Original: cloeon_codex/integrated_regeneration_analysis/scripts/.
# Only input/output paths were changed; the statistics are untouched.
suppressPackageStartupMessages(library(DESeq2))

here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
data_dir <- normalizePath(file.path(here, "../../../data"))   # revised_2026-12-02/data
repo <- file.path(data_dir, "rnaseq_input")   # counts_genes.csv + colData_stage*.csv
out <- normalizePath(file.path(here, ".."))   # analysis/differential_expression
dir.create(file.path(out, "results"), recursive=TRUE, showWarnings=FALSE)
dir.create(file.path(out, "data_processed"), recursive=TRUE, showWarnings=FALSE)
dir.create(file.path(out, "logs"), recursive=TRUE, showWarnings=FALSE)

md <- do.call(rbind, lapply(0:2, function(i) read.csv(file.path(repo, paste0("colData_stage",i,".csv")), stringsAsFactors=FALSE)))
stopifnot(!anyDuplicated(md$id), all(md$condition %in% c("control","regeneration")))
md$sample <- factor(paste0("sample", sub(".*_(\\d{2,3})UDI.*", "_\\1", md$id)))
md$condition <- relevel(factor(md$condition), "control")
md$stage <- as.integer(md$stage)
rownames(md) <- md$id
ct <- read.csv(file.path(repo,"counts_genes.csv"), row.names=1, check.names=FALSE)
stopifnot(all(rownames(md) %in% colnames(ct)))
ct <- as.matrix(ct[,rownames(md)])
rownames(ct) <- sub("^.*(CD[0-9]+)$", "\\1", rownames(ct))
stopifnot(!anyDuplicated(rownames(ct)), all(ct >= 0), all(ct == round(ct)))
dds <- DESeqDataSetFromMatrix(ct, md, design=~condition+stage)
dds <- collapseReplicates(dds, dds$sample)
keep <- rowSums(counts(dds)) >= 15
dds <- dds[keep,]
dds <- estimateSizeFactors(dds)
dds <- estimateDispersions(dds)
write.csv(as.data.frame(colData(dds))[,c("condition","stage","sample")], file.path(out,"data_processed/collapsed_sample_metadata.csv"))
saveRDS(list(genes=rownames(dds), sizeFactors=sizeFactors(dds), count_filter=15), file.path(out,"data_processed/model_input_summary.rds"))

export <- function(res, label, original=NULL) {
  tab <- data.frame(gene=rownames(res), as.data.frame(res), check.names=FALSE)
  write.table(tab, file.path(out,"results",paste0(label,".tsv")), sep="\t", quote=FALSE, row.names=FALSE, na="NA")
  fdr <- !is.na(tab$padj) & tab$padj < .05
  lfc <- !is.na(tab$log2FoldChange) & abs(tab$log2FoldChange)>1
  ans <- data.frame(contrast=label, genes=nrow(tab), tested=sum(!is.na(tab$pvalue)), padj_nonmissing=sum(!is.na(tab$padj)), fdr_005=sum(fdr), fdr_005_lfc1=sum(fdr & lfc), original_file=ifelse(is.null(original),"",original), original_rows=NA_integer_, max_abs_lfc_diff=NA_real_, same_gene_ids=NA)
  if (!is.null(original) && file.exists(original)) {
    old <- read.delim(original, check.names=FALSE)
    ans$original_rows <- nrow(old)
    ans$same_gene_ids <- setequal(tab$gene, old$gene)
    merged <- merge(tab[,c("gene","log2FoldChange")],old[,c("gene","log2FoldChange")],by="gene")
    ans$max_abs_lfc_diff <- max(abs(merged$log2FoldChange.x-merged$log2FoldChange.y),na.rm=TRUE)
  }
  ans
}
original <- file.path(data_dir, "archived_results/deseq2_FC1")   # archived DESeq2 output, for the reproduction check
summary <- list()

# Global LRT: original stage variable is numeric, giving a 1-df linear interaction test.
lrt <- nbinomLRT(dds, full=~condition*stage, reduced=~condition+stage)
summary[["global_lrt"]] <- export(results(lrt),"global_numeric_stage_lrt",file.path(original,"change_with_time.tsv"))

for (s in 0:2) {
  x <- dds[,dds$stage==s]
  design(x) <- ~condition
  x <- DESeq(x,test="Wald")
  label <- paste0("stage_",s,"_regeneration_vs_control")
  summary[[label]] <- export(results(x),label,file.path(original,paste0("time_",s,"_control_vs_regeneration.tsv")))
}

for (s in 0:1) {
  x <- dds[,dds$stage %in% c(s,s+1)]
  x$stage <- factor(x$stage)
  design(x) <- ~condition+stage+condition:stage
  x <- DESeq(x,test="Wald")
  coef_stage <- paste0("stage_",s+1,"_vs_",s)
  coef_int <- paste0("conditionregeneration.stage",s+1)
  stopifnot(all(c(coef_stage,coef_int) %in% resultsNames(x)))
  for (kind in c("control","regeneration","interactions")) {
    res <- switch(kind, control=results(x,name=coef_stage), regeneration=results(x,list(c(coef_stage,coef_int))), interactions=results(x,name=coef_int))
    label <- paste0("time_",s,"_",s+1,"_",kind)
    summary[[label]] <- export(res,label,file.path(original,paste0(label,".tsv")))
  }
}
summary <- do.call(rbind,summary)
write.table(summary,file.path(out,"results/01_DESEQ2_REPRODUCTION_SUMMARY.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
writeLines(c(capture.output(sessionInfo()),"",paste("Original repository:",repo),paste("Count filter: rowSums >= 15; FDR < 0.05; post-hoc abs(log2FC) > 1")),file.path(out,"logs/01_session_info.txt"))
print(summary[,c("contrast","genes","tested","padj_nonmissing","fdr_005","fdr_005_lfc1","original_rows","max_abs_lfc_diff","same_gene_ids")],row.names=FALSE)
