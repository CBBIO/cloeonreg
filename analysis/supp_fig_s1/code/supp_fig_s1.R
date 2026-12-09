#!/usr/bin/env Rscript
# Supplementary Fig. S1: coverage, information content and hit/close/related/unrelated agreement of each annotation method
# with the C. dipterum UniProt GO annotations.
#
# Re-implements the evaluation of Barrios-Nunez et al. 2024 (NAR Genom. Bioinform. 6, lqae078; code: github.com/CBBIO/func-lm,
# collect_data.R + report.Rmd) for this paper's gene-level predictions:
#   * every predicted term of a gene is compared with every gold-standard term of the same gene and ontology (GO.db graph):
#     HIT = same term; CLOSE = direct parent or child; RELATED = any other ancestor or descendant; UNRELATED = none of these.
#     Each prediction takes its best category over the gene's gold terms (as in report.Rmd 'summary_predictions_best').
#   * information content (IC) = GOSemSim::godata(OrgDb)@IC, OrgDb = C. dipterum UniProt GO annotations (2023); Inf -> max IC.
#   * root terms (biological_process, molecular_function, cellular_component) are removed from gold and predictions.
# Differences from the 2024 paper's run (raw outputs not retained): gene level (16,335 genes) instead of protein level, and the
# collapsed gene-level predictions used throughout this paper (all transferred terms; final parent-pruned assignments, data/predictions_resolved_pruned, built by analysis/go_pruning).
#
# Usage: Rscript supp_fig_s1.R [gold]      gold = uniprot2023 (default; July 2023 C. dipterum UniProt GO, as in the original S1)
#                                                 | uniprot2026 (current UniProt release, sensitivity check)
suppressPackageStartupMessages({
  here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
  lib <- file.path(here, "../R_lib"); dir.create(lib, showWarnings = FALSE); .libPaths(c(lib, .libPaths()))   # private OrgDb install (does not clash with Fig. 3 OrgDb)
  if (!requireNamespace("org.Cdipterum.eg.db", lib.loc = lib, quietly = TRUE))   # first run: install the July 2023 C. dipterum UniProt GO OrgDb shipped in data/
    install.packages(file.path(here, "../../../data/supp_fig_s1_inputs/org.Cdipterum.eg.db_uniprot2023"), repos = NULL, type = "source", lib = lib)
  library(GO.db); library(AnnotationDbi); library(GOSemSim); library(org.Cdipterum.eg.db)
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})
args <- commandArgs(TRUE); gold_set <- if (length(args)) args[1] else "uniprot2023"
data_dir <- normalizePath(file.path(here, "../../../data"))
out <- file.path(here, "../results", gold_set); dir.create(out, recursive = TRUE, showWarnings = FALSE)
ROOTS <- c("GO:0008150", "GO:0003674", "GO:0005575")
ONTS <- c(BP = "Biological Process", CC = "Cellular Component", MF = "Molecular Function")
cd <- function(x) regmatches(x, regexpr("CD[0-9]{5}", x))

read_map <- function(path) {                       # gene -> GO terms; keys normalised to CDnnnnn
  l <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
  l <- l[lengths(l) >= 2 & grepl("CD[0-9]{5}", vapply(l, `[[`, "", 1))]
  d <- data.frame(gene = cd(vapply(l, `[[`, "", 1)), go = vapply(l, `[[`, "", 2))
  d <- d %>% separate_rows(go, sep = "[|,;[:space:]]+") %>% filter(grepl("^GO:[0-9]{7}$", go)) %>% distinct()
  d
}
valid <- lapply(c(BP = "BP", MF = "MF", CC = "CC"), function(o) setdiff(keys(GO.db)[Ontology(keys(GO.db)) == o], ROOTS))
keep_valid <- function(d) bind_rows(lapply(names(valid), function(o) d[d$ont == o & d$go %in% valid[[o]], ]))   # right ontology, not root

# ---- gold standard ----
gold <- if (gold_set == "uniprot2023") {
  bind_rows(lapply(names(ONTS), function(o) read_map(file.path(data_dir, sprintf("supp_fig_s1_inputs/uniprot_2023_mappings/uniprot_%s.tsv", o))) %>% mutate(ont = o)))
} else {
  e <- read.delim(file.path(data_dir, "uniprot_current_2026-12-03/entries.tsv"), check.names = FALSE, colClasses = "character")
  cols <- c(BP = "Gene Ontology (biological process)", MF = "Gene Ontology (molecular function)", CC = "Gene Ontology (cellular component)")
  bind_rows(lapply(names(cols), function(o) {
    g <- regmatches(paste(e$`Gene Names`, e$`Gene Names (ORF)`), gregexpr("CD[0-9]{5}", paste(e$`Gene Names`, e$`Gene Names (ORF)`)))
    t <- regmatches(e[[cols[o]]], gregexpr("GO:[0-9]{7}", e[[cols[o]]]))
    data.frame(gene = unlist(mapply(function(a, b) rep(unique(a), each = length(b)), g, t)),
               go = unlist(mapply(function(a, b) rep(b, times = length(unique(a))), g, t)), ont = o)
  })) %>% distinct()
}
gold <- keep_valid(gold)

# ---- predictions (gene level, collapsed; as used in this paper) ----
pdir <- file.path(data_dir, Sys.getenv("PRED_DIR", "predictions_resolved_pruned"))   # FINAL (6 Dec 2026): parent-pruned (is_a/part_of); PRED_DIR=predictions_resolved for the unpruned version (results/uniprot2023_unpruned)   # ID-resolved prediction files (4 Dec 2026); PRED_DIR=predictions for the original keys
METHODS <- c(deepgo = "deepgo/MASTER_CD_UNIPROT_197152_deepgo_collapsed_%s.csv",
             deepgoplus = "deepgoplus/MASTER_CD_UNIPROT_197152_deepgoplus_collapsed_%s.csv",
             hmmer = "hmmer/MASTER_CD_UNIPROT_197152_evaluefilter_PfamA_collapsed_%s.csv",
             orthologs.fly = "uniprot/MASTER_CD_UNIPROT_197152_uniprot_collapsed_%s.csv",   # GO of Drosophila BBH orthologs (see README)
             prott5 = "prott5/MASTER_CD_UNIPROT_197152_prott5_collapsed_%s.csv",
             seqvec = "seqvec/MASTER_CD_UNIPROT_197152_seqvec_collapsed_%s.csv")
pred <- bind_rows(lapply(names(METHODS), function(m) bind_rows(lapply(names(ONTS), function(o)
  read_map(file.path(pdir, sprintf(METHODS[[m]], o))) %>% mutate(ont = o, method = m)))))
pred <- keep_valid(pred)
# labels and order as in main Figure 2B (homology-based first); Dme-orth = UniProt Drosophila-ortholog annotation
pred$method <- factor(pred$method, levels = c("hmmer", "orthologs.fly", "deepgo", "deepgoplus", "prott5", "seqvec"),
                      labels = c("HMMER", "Dme-orth", "DeepGO", "DeepGO+", "ProtT5", "SeqVec"))

# ---- panels A and B ----
A <- pred %>% distinct(method, ont, gene) %>% count(method, ont, name = "genes")
gold_genes <- unique(gold$gene)
B <- pred %>% filter(gene %in% gold_genes) %>% anti_join(distinct(gold, gene, ont), by = c("gene", "ont")) %>%
  distinct(method, ont, gene) %>% count(method, ont, name = "genes")                       # definition of report.Rmd
B_nogold <- pred %>% filter(!gene %in% gold_genes) %>% distinct(method, ont, gene) %>% count(method, ont, name = "genes")

# ---- classification (D, E) ----
rel <- function(o) list(P = as.list(get(paste0("GO", o, "PARENTS"))), C = as.list(get(paste0("GO", o, "CHILDREN"))),
                        A = as.list(get(paste0("GO", o, "ANCESTOR"))), O = as.list(get(paste0("GO", o, "OFFSPRING"))))
cls <- list()
for (o in names(ONTS)) {
  R <- rel(o); g <- gold %>% filter(ont == o); gl <- split(g$go, g$gene)
  # per gene: union of parents / children / ancestors / descendants of its gold terms
  nb <- lapply(gl, function(t) list(hit = t,
    close = unique(c(unlist(R$P[t], use.names = FALSE), unlist(R$C[t], use.names = FALSE))),
    related = unique(c(unlist(R$A[t], use.names = FALSE), unlist(R$O[t], use.names = FALSE)))))
  p <- pred %>% filter(ont == o, gene %in% names(gl))
  p$best <- mapply(function(gene, t) { n <- nb[[gene]]
    if (t %in% n$hit) "HIT" else if (t %in% n$close) "CLOSE" else if (t %in% n$related) "RELATED" else "UNRELATED" }, p$gene, p$go)
  cls[[o]] <- p
}
cls <- bind_rows(cls) %>% mutate(best = factor(best, levels = c("HIT", "CLOSE", "RELATED", "UNRELATED")))

# ---- information content (C) ----
ic <- bind_rows(lapply(names(ONTS), function(o) { s <- suppressMessages(godata(org.Cdipterum.eg.db, keytype = "GID", ont = o, computeIC = TRUE))@IC
  data.frame(go = names(s), IC = unname(s)) }))
mx <- max(ic$IC[is.finite(ic$IC)]); ic$IC[is.infinite(ic$IC)] <- mx
cls <- cls %>% left_join(ic, by = "go")

# ---- tables ----
summ <- cls %>% count(method, ont, best) %>% group_by(method, ont) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup()
write.table(A, file.path(out, "S1A_genes_annotated.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(B, file.path(out, "S1B_genes_annotated_not_by_uniprot_in_ontology.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(B_nogold, file.path(out, "S1B_alt_genes_without_any_uniprot_GO.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summ, file.path(out, "S1DE_prediction_types.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cls %>% group_by(method, ont) %>% summarise(predictions = n(), IC_median = median(IC, na.rm = TRUE), IC_missing = sum(is.na(IC)), .groups = "drop"),
            file.path(out, "S1C_information_content_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cls, file.path(out, "S1_all_classified_predictions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("gold:", gold_set, "| gold genes", length(gold_genes), "| gold gene-term pairs", nrow(gold), "\n")

# ---- figure ----
theme_s1 <- theme_bw(base_family = "Arial", base_size = 9) +
  theme(strip.background = element_rect(fill = "grey92", colour = NA), panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), plot.title = element_text(size = 9, face = "bold"))
lab <- function(d) mutate(d, ont = factor(ONTS[ont], levels = ONTS))
MCOL <- c(HMMER = "#a6980e", "Dme-orth" = "#a6980e",              # method colours of main Figure 2B (homology-based = olive)
          DeepGO = "#db7397", "DeepGO+" = "#c8305a", ProtT5 = "#6656a6", SeqVec = "#5979d8")
pa <- ggplot(lab(A), aes(method, genes, fill = method)) + geom_col(width = 0.7, show.legend = FALSE) + scale_fill_manual(values = MCOL) + facet_wrap(~ont) + labs(x = NULL, y = "Genes", title = "Genes annotated per method") + theme_s1
pb <- ggplot(lab(B), aes(method, genes, fill = method)) + geom_col(width = 0.7, show.legend = FALSE) + scale_fill_manual(values = MCOL) + facet_wrap(~ont) +
  labs(x = NULL, y = "Genes", title = "Genes annotated by the method, not by UniProt") + theme_s1
pc <- ggplot(lab(cls), aes(method, IC, fill = method)) + geom_boxplot(show.legend = FALSE, colour = "grey25", outlier.size = 0.3, outlier.colour = "grey60", linewidth = 0.3) +
  scale_fill_manual(values = MCOL) + facet_wrap(~ont, ncol = 3) + labs(x = NULL, y = "Information content", title = "Specificity of predicted terms") + theme_s1
CAT <- c(HIT = "#0f4a96", CLOSE = "#3f7cc4", RELATED = "#84b9f3", UNRELATED = "#dbe8f6")
pd <- ggplot(lab(summ), aes(method, n, fill = best)) + geom_col(width = 0.7, colour = "white", linewidth = 0.2) + facet_wrap(~ont) +
  scale_fill_manual(values = CAT, name = "Prediction") + scale_y_continuous(labels = scales::comma) +
  labs(x = NULL, y = "Predictions", title = "Predictions on UniProt-annotated genes") + theme_s1
pe <- ggplot(lab(summ), aes(method, n, fill = best)) + geom_col(position = "fill", width = 0.7, colour = "white", linewidth = 0.2) + facet_wrap(~ont) +
  scale_fill_manual(values = CAT, name = "Prediction") + scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Share of predictions", title = "Prediction types relative to UniProt") + theme_s1
fig <- ((pa / pb / pc) | (pd / pe)) + plot_annotation(tag_levels = list(c("A", "B", "C", "D", "E"))) + plot_layout(guides = "collect") &
  theme(plot.tag = element_text(family = "Arial", face = "bold", size = 12))
ggsave(file.path(out, "Supplementary_Figure_S1.pdf"), fig, width = 250, height = 220, units = "mm", device = cairo_pdf, bg = "white")
ggsave(file.path(out, "Supplementary_Figure_S1.png"), fig, width = 250, height = 220, units = "mm", dpi = 300, bg = "white")
cat("written:", out, "\n")
