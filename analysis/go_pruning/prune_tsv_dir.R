#!/usr/bin/env Rscript
# Prune every <name>_<BP|MF|CC>.tsv (cols: gene, comma-separated GO) in <in_dir> with prune_go.R; write same names to <out_dir>.
# Usage: Rscript prune_tsv_dir.R <in_dir> <out_dir>
a <- commandArgs(TRUE); here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "prune_go.R")); message(GO_PRUNE_VERSION); dir.create(a[2], showWarnings = FALSE)
for (f in list.files(a[1], "_(BP|MF|CC)\\.tsv$")) {
  ont <- sub(".*_(BP|MF|CC)\\.tsv$", "\\1", f)
  x <- read.delim(file.path(a[1], f), header = FALSE, colClasses = "character", quote = "")
  y <- vapply(strsplit(x[[2]], ",", fixed = TRUE), function(t) paste(prune_terms(t, ont), collapse = ","), "")
  write.table(data.frame(x[[1]], y), file.path(a[2], f), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  message(f, ": ", sum(lengths(strsplit(x[[2]], ","))), " -> ", sum(lengths(strsplit(y, ","))), " gene-term pairs; genes ", nrow(x))
}
