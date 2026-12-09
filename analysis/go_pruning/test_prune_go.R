#!/usr/bin/env Rscript
# Unit checks for prune_go.R. Usage: Rscript test_prune_go.R
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(here, "prune_go.R"))
ok <- function(cond, msg) { cat(if (isTRUE(cond)) "PASS" else "FAIL", "-", msg, "\n"); if (!isTRUE(cond)) quit(status = 1) }
p <- as.list(GOBPPARENTS)
# pick real edges from GO.db
isa <- names(Filter(function(v) "isa" %in% names(v), p))[1];         isa_par <- unname(p[[isa]][names(p[[isa]]) == "isa"][1])
po  <- names(Filter(function(v) "part of" %in% names(v), p))[1];    po_par  <- unname(p[[po]][names(p[[po]]) == "part of"][1])
reg <- names(Filter(function(v) all(names(v) %in% c("regulates")) || ("regulates" %in% names(v)), p))
reg <- reg[vapply(reg, function(t) { r <- unname(p[[t]][names(p[[t]]) == "regulates"]); length(r) && !any(r %in% tp_ancestors(t, "BP")) }, TRUE)][1]
reg_tgt <- unname(p[[reg]][names(p[[reg]]) == "regulates"][1])
ok(identical(prune_terms(c(isa, isa_par), "BP"), isa), sprintf("(a) child %s + is_a parent %s -> parent dropped", isa, isa_par))
ok(identical(prune_terms(c(po, po_par), "BP"), po), sprintf("(b) child %s + part_of parent %s -> parent dropped", po, po_par))
ok(setequal(prune_terms(c(reg, reg_tgt), "BP"), c(reg, reg_tgt)), sprintf("(c) %s regulates %s (no is_a/part_of path) -> both kept", reg, reg_tgt))
ok(identical(prune_terms("GO:0006508", "BP"), "GO:0006508"), "(d) single broad term (proteolysis) kept")
# (e) multi-parent: a term with two is_a parents drops both; union of two isoforms' sets behaves as one set
mp <- names(Filter(function(v) sum(names(v) == "isa") >= 2, p))[1]; mpp <- unname(p[[mp]][names(p[[mp]]) == "isa"][1:2])
ok(identical(prune_terms(c(mpp, mp), "BP"), mp), sprintf("(e1) multi-parent %s drops both is_a parents", mp))
iso1 <- c(isa_par); iso2 <- c(isa, "GO:0006508"); u <- union(iso1, iso2)
ok(setequal(prune_terms(u, "BP"), c(isa, "GO:0006508")[c(isa, "GO:0006508") %in% prune_terms(u, "BP")]) && !(isa_par %in% prune_terms(u, "BP")), "(e2) isoform union: parent from isoform 1 removed by child from isoform 2")
ok(identical(prune_terms(c("GO:9999999", isa), "BP"), c("GO:9999999", isa)), "(f) unknown/obsolete ID kept, no error")
ok(identical(prune_terms(c("GO:0008150", "GO:0006508"), "BP"), "GO:0006508"), "(g) root term dropped when a specific term is present")
cat(GO_PRUNE_VERSION, "\n")
