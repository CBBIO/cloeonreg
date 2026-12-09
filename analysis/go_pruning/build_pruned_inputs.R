#!/usr/bin/env Rscript
# Build data/predictions_resolved_pruned/ from data/predictions_resolved/ (immutable) with prune_go.R. Every gene-level GO file is pruned per gene
# within its aspect (BP/MF/CC from the file name); duplicate gene rows are merged first (gene-level pooling). Files without an aspect
# (raw hit tables, logs) are copied unchanged. The pre-built aggregation files (mapping B) are pruned AFTER their mapping, as they are already
# mapped. Mapping A (GO enrichment) is pruned inside go_rerun_final.R after the union/priority mapping (PRUNE=1).
# Outputs: data/predictions_resolved_pruned/..., PRUNING_LOG.tsv (per file), OBSOLETE_OR_UNKNOWN_IDS.tsv, MANIFEST.sha256 (inputs and outputs).
# Usage: Rscript build_pruned_inputs.R
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(here, "prune_go.R"))
IN <- normalizePath(file.path(here, "../../data/predictions_resolved")); OUT <- file.path(dirname(IN), "predictions_resolved_pruned")
dir.create(OUT, showWarnings = FALSE)
files <- list.files(IN, recursive = TRUE)
aspect_of <- function(f) { m <- regmatches(f, regexpr("(BP|MF|CC)(_NOTDUP)?\\.csv$", f)); if (length(m)) substr(m, 1, 2) else NA }
log <- list(); unk <- list()
for (f in files) {
  src <- file.path(IN, f); dst <- file.path(OUT, f); dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  o <- aspect_of(f)
  if (is.na(o) || grepl("byorganism|DROME_|RESOLUTION_LOG|_uniprot\\.csv$", f)) { file.copy(src, dst, overwrite = TRUE)
    log[[f]] <- data.frame(file = f, aspect = NA, action = "copied unchanged", genes = NA, pairs_in = NA, pairs_out = NA, pairs_removed = NA, genes_changed = NA, unknown_ids = NA); next }
  L <- strsplit(readLines(src, warn = FALSE), "\t", fixed = TRUE); L <- L[lengths(L) >= 1]
  keys <- vapply(L, `[[`, "", 1); sepc <- if (any(grepl(",", vapply(L[lengths(L) >= 2], `[[`, "", 2)))) "," else "|"
  terms <- lapply(L, function(r) if (length(r) >= 2) unique(unlist(strsplit(r[2], "[|,]"))) else character(0))
  merged <- tapply(terms, factor(keys, levels = unique(keys)), function(v) unique(unlist(v)), simplify = FALSE)
  pr <- lapply(merged, prune_terms, ont = o)
  allids <- unique(unlist(merged)); bad <- allids[!known_in(allids, o)]
  if (length(bad)) unk[[f]] <- data.frame(file = f, aspect = o, go = bad)
  writeLines(paste(names(pr), vapply(pr, paste, "", collapse = sepc), sep = "\t"), dst)
  log[[f]] <- data.frame(file = f, aspect = o, action = sprintf("pruned (sep '%s'; %d duplicate rows merged)", sepc, length(keys) - length(merged)),
    genes = length(merged), pairs_in = sum(lengths(merged)), pairs_out = sum(lengths(pr)), pairs_removed = sum(lengths(merged)) - sum(lengths(pr)),
    genes_changed = sum(lengths(pr) < lengths(merged)), unknown_ids = length(bad))
}
log <- do.call(rbind, log); write.table(log, file.path(OUT, "PRUNING_LOG.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(if (length(unk)) do.call(rbind, unk) else data.frame(file = character(), aspect = character(), go = character()), file.path(OUT, "OBSOLETE_OR_UNKNOWN_IDS.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(paste("#", GO_PRUNE_VERSION), paste("# input", IN)), file.path(OUT, "README_PRUNED.txt"))
print(log[, c("file", "genes", "pairs_in", "pairs_out", "pairs_removed", "genes_changed", "unknown_ids")], row.names = FALSE)
