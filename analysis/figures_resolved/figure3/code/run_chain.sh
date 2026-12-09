#!/bin/bash
# Figure 3 (BP annotations contributed by homology and ProtT5 in the 9,844 genes without fly-ortholog annotation), from the final
# parent-pruned predictions: OrgDb build, representative-term selection (rrvgo, Wang), plot, source data and six-label gene audit.
# Usage: bash run_chain.sh   -> analysis/figures_resolved/figure3/work/ and outputs/figures/Figure3.{pdf,png,svg} (+ _SOURCE_DATA.tsv)
set -euo pipefail
CODE="$(cd "$(dirname "$0")" && pwd)"; F3="$(dirname "$CODE")"; REPO="$(cd "$F3/../../.." && pwd)"
PRED="$REPO/data/predictions_resolved_pruned"; OUT="$F3/work"; STEM="$REPO/outputs/figures/Figure3"
mkdir -p "$OUT" "$REPO/outputs/figures"; rm -rf "$OUT/orgdb_package"
python3 "$CODE/04_prepare_figure2_ho_t5_orgdb.py" "$PRED" "$OUT" 16287 6443 9844
Rscript "$CODE/04_build_figure2_ho_t5_orgdb.R" "$OUT"
Rscript "$CODE/04_reselect_figure2_ho_t5_orgdb.R" "$OUT"
FIG3_PUBLICATION=1 Rscript "$CODE/04_plot_figure2_ho_t5_six_labels.R" "$OUT" "$STEM"
python3 "$CODE/derive_representative_tables.py" "${STEM}_SOURCE_DATA.tsv" "$OUT"
python3 "$CODE/04_audit_figure2_six_label_genes.py" "$PRED" "$OUT"
