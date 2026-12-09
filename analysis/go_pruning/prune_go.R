# Reusable GO parent-term pruning (6 Dec 2026; authors' decision: final direct assignments keep the most specific terms).
# Rule: within one gene, aspect and final source/mapping, an assigned term is removed only if it is reachable from ANOTHER assigned term
# of the same aspect exclusively through "isa" and/or "part of" edges (GO true-path rule: positive annotations propagate over is_a and part_of).
# Paths that use any regulates / positively regulates / negatively regulates edge never cause removal. A broad term with no qualifying more
# specific co-assigned term is kept. Unknown/obsolete IDs (absent from GO.db for the aspect) have no edges: they are kept and reported.
# GO release: GO.db 3.19.1 (go-basic.obo, 2024-01-17) - the same package used by topGO, GOSemSim and the validation scripts.
suppressPackageStartupMessages(library(GO.db))
GO_PRUNE_VERSION <- "prune_go.R v1 (2026-12-06); GO.db 3.19.1, go-basic 2024-01-17; relations: isa, part of"
.tp_parents <- list(BP = as.list(GOBPPARENTS), MF = as.list(GOMFPARENTS), CC = as.list(GOCCPARENTS))
.tp_memo <- list(BP = new.env(parent = emptyenv()), MF = new.env(parent = emptyenv()), CC = new.env(parent = emptyenv()))
tp_ancestors <- function(id, ont) {                 # is_a/part_of-only ancestors (transitive), memoised
  m <- .tp_memo[[ont]]
  if (exists(id, m, inherits = FALSE)) return(get(id, m))
  v <- .tp_parents[[ont]][[id]]
  q <- if (is.null(v)) character(0) else unique(unname(v[names(v) %in% c("isa", "part of")]))
  q <- setdiff(q, "all")
  out <- unique(c(q, unlist(lapply(q, tp_ancestors, ont = ont), use.names = FALSE)))
  assign(id, out, m); out
}
known_in <- function(ids, ont) ids %in% names(.tp_parents[[ont]]) | ids %in% c("GO:0008150", "GO:0003674", "GO:0005575")
prune_terms <- function(terms, ont) {             # returns the pruned set (order kept)
  terms <- unique(terms[!is.na(terms) & terms != ""])
  if (length(terms) < 2) return(terms)
  anc <- unique(unlist(lapply(terms, tp_ancestors, ont = ont), use.names = FALSE))
  terms[!terms %in% anc]
}
