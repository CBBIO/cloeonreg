#!/usr/bin/env bash
# GO enrichment (topGO weight01 + Fisher, BH) of the regeneration gene sets with the HO, T5 and AGG mappings, BP/MF/CC, on the final
# parent-pruned annotation (go_rerun_final.R: PRUNE=1 by default); then Supplementary Data 4 and Supplementary Fig. 3.
# Inputs: data/predictions_resolved (ID-resolved predictions; built by analysis/annotation_ids), analysis/differential_expression/results.
# Outputs: analysis/go_enrichment/results/{BP,MF,CC}; outputs/supplementary_data/Supplementary Data 4 ...xlsx; outputs/figures/Supplementary_Figure_S3.*
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"; GO="$(dirname "$HERE")"; REPO="$(dirname "$(dirname "$GO")")"
export PRED_BASE="${PRED_BASE:-$REPO/data/predictions_resolved}"
SETS=stage1_up,stage1_down,stage2_up,stage2_down,stage3_up,stage3_down,early_temporal,late_temporal,early_interaction,late_interaction,early_interaction_minus9
mkdir -p "$GO/results" "$REPO/outputs/supplementary_data" "$REPO/outputs/figures"
for ONT in BP MF CC; do Rscript "$HERE/go_rerun_final.R" "$GO/results/$ONT" "$ONT" "$SETS" tested & done
wait
python3 "$HERE/build_go_tables.py" "$GO/results" "$REPO/outputs/supplementary_data"
Rscript "$HERE/plot_go_volcano_stages.R" "$GO/results/BP" "$REPO/outputs/figures/Supplementary_Figure_S3" 0.05
