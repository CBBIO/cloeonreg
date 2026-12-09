#!/usr/bin/env Rscript
# COPIED from cloeon_codex/integrated_regeneration_analysis/scripts/04_build_figure2_ho_t5_orgdb.R
# (identical to fromDrive/extracted/.../New_F3_code and object/04_build_figure2_ho_t5_orgdb.R), 2026-12-04.
# Changes vs original, paths only:
#   * Output/working directory comes from the command line:
#       Rscript 04_build_figure2_ho_t5_orgdb.R <out_dir>
#   * AnnotationForge/RCurl are loaded (read-only) from the original
#     cloeon_codex/.../experiments/figure2_ho_t5/R_lib library.
# No other logic changed.
# Build a separate, auditable OrgDb from the retained HO mapping, filling each
# GO aspect from original ProtT5 predictions only where HO has no terms.
out <- normalizePath(commandArgs(trailingOnly=TRUE)[1])
.libPaths(c(Sys.getenv('CLOEON_R_LIB', file.path(out, 'R_lib')), .libPaths()))
suppressPackageStartupMessages({library(AnnotationForge); library(GO.db); library(AnnotationDbi)})

gene_info <- read.delim(file.path(out, 'ORGDB_HO_THEN_T5_GENE_INFO.tsv'),
                        check.names=FALSE, stringsAsFactors=FALSE)
go <- read.delim(file.path(out, 'ORGDB_HO_THEN_T5_GO.tsv'),
                 check.names=FALSE, stringsAsFactors=FALSE)
active <- names(as.list(GO.db::GOTERM))
excluded <- go[!go$GO %in% active, ]
write.table(excluded, file.path(out, 'ORGDB_EXCLUDED_NONCURRENT_GO.tsv'),
            sep='\t', quote=FALSE, row.names=FALSE)
go <- unique(go[go$GO %in% active, ])
stopifnot(!anyDuplicated(gene_info$GID), !anyDuplicated(go[,c('GID','GO')]))

pkg_parent <- file.path(out, 'orgdb_package')
dir.create(pkg_parent, recursive=TRUE, showWarnings=FALSE)
pkg <- file.path(pkg_parent, 'org.Cdipterum.eg.db')
if (dir.exists(pkg)) stop('Refusing to overwrite existing OrgDb: ', pkg)
AnnotationForge::makeOrgPackage(gene_info=gene_info, go=go,
  version='0.1.0', maintainer='Cloeon manuscript analysis <cloeon@example.invalid>',
  author='Cloeon manuscript analysis', outputDir=pkg_parent,
  tax_id='197152', genus='Cloeon', species='dipterum', goTable='go')
sqlite <- file.path(pkg, 'inst', 'extdata', 'org.Cdipterum.eg.sqlite')
stopifnot(file.exists(sqlite))
orgdb <- AnnotationDbi::loadDb(sqlite)
keys_db <- AnnotationDbi::keys(orgdb, keytype='GID')
stopifnot(length(keys_db)==nrow(gene_info))
cat('OrgDb:', sqlite, '\nGenes:', length(keys_db),
    '\nDirect input pairs:', nrow(go), '\nExcluded noncurrent pairs:', nrow(excluded), '\n')
writeLines(c(capture.output(sessionInfo()), '',
             paste('OrgDb', sqlite), paste('Genes', length(keys_db)),
             paste('Direct input pairs', nrow(go)),
             paste('Excluded noncurrent pairs', nrow(excluded))),
           file.path(out, 'R_SESSION_ORGDB.txt'))
