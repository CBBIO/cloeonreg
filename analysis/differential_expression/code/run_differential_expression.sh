#!/usr/bin/env bash
# Differential expression for the manuscript: DESeq2 (stage-specific, temporal, interaction), normalized expression,
# and the integrated gene matrix used by the GO enrichment, family analysis and figures.
# Requires R with DESeq2; Python 3.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
Rscript "$HERE/01_reproduce_deseq2.R"          # -> results/<contrast>.tsv, results/01_DESEQ2_REPRODUCTION_SUMMARY.tsv
Rscript "$HERE/02_normalized_expression.R"     # -> data_processed/02_NORMALIZED_EXPRESSION.tsv
python3 "$HERE/02_integrate_gene_results.py"   # -> results/02_INTEGRATED_GENE_MATRIX.tsv, results/02_GENE_SET_SUMMARY.tsv
