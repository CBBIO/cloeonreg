#!/usr/bin/env bash
# Runs the analysis of the paper from the inputs in data/ (count matrix, method predictions, orthology groups, UniProt snapshots).
# Read processing (raw reads -> data/rnaseq_input/counts_genes.csv) is separate: see read_processing/README.md.
# Usage: bash run_all.sh [step ...]     steps: de annotation coverage go families validation figures previous   (default: all)
# Logs: logs/<step>.log. Paper outputs: outputs/ (figures, Supplementary Data); intermediate results in each analysis/<module>/results.
set -euo pipefail
REPO="$(cd "$(dirname "$0")" && pwd)"; cd "$REPO"; A=analysis; mkdir -p logs outputs/figures outputs/supplementary_data
for d in analysis/*/; do mkdir -p "${d}results"; done   # every module writes to its own results/
STEPS=${*:-de annotation coverage go families validation figures previous}
run() { local s=$1; shift; echo "[$(date +%H:%M:%S)] $s"; ( set -x; "$@" ) >> "logs/$s.log" 2>&1 || { echo "FAILED: $s (see logs/$s.log)"; exit 1; }; }
for step in $STEPS; do case $step in
  de)          # DESeq2 (stage-specific, temporal, interaction), normalized expression, integrated gene matrix
               run de bash $A/differential_expression/code/run_differential_expression.sh ;;
  annotation)  # gene-ID resolution of the method predictions, then removal of redundant parent GO terms (is_a/part_of only)
               run annotation python3 $A/annotation_ids/resolve_prediction_ids.py
               run annotation Rscript $A/go_pruning/test_prune_go.R
               run annotation Rscript $A/go_pruning/build_pruned_inputs.R ;;
  coverage)    # annotation coverage (Tables 1-2, Supplementary Data 1 Table 1.3, Fig. 2 numbers, Fig. 4)
               for s in table13 table2_numbers coverage_numbers; do run coverage python3 $A/annotation_ids/$s.py data/predictions_resolved_pruned; done
               run coverage python3 $A/annotation_coverage/temporal_coverage.py
               run coverage python3 $A/figures_resolved/figure4/code/04_prepare_aspect_coverage_panels.py data/predictions_resolved_pruned $A/figures_resolved/figure4/results 16287
               run coverage Rscript $A/figures_resolved/figure4/code/04_plot_three_column_coverage.R $A/figures_resolved/figure4/results/04_MATCHED_ANNOTATION_COVERAGE_PANELS.tsv outputs/figures/Figure4 ;;
  go)          # GO enrichment BP/MF/CC (Supplementary Data 4, Supplementary Fig. 3)
               run go bash $A/go_enrichment/code/run_go_enrichment.sh ;;
  families)    # gene-family scan (Fig. 5A, Supplementary Data 5) and OrthoFinder sensitivity (Supplementary Note 1)
               run families python3 $A/gene_families/code/scan_all_swiftortho_families.py
               run families python3 $A/family_orthofinder_sensitivity/orthofinder_family_scan.py ;;
  validation)  # Supplementary Fig. 1, temporal UniProt test (Supplementary Data 1 Table 1.4), Table 1.7, Supplementary Note 2
               run validation Rscript $A/supp_fig_s1/code/supp_fig_s1.R
               run validation python3 $A/supp_fig_s1/code/s1_gene_level_summary.py
               run validation Rscript $A/independent_validation/code/uniprot_temporal_validation.R
               run validation Rscript $A/t5_vs_ho_concordance/t5_vs_ho_concordance.R 4 ;;
  figures)     # Fig. 3, Supplementary Figs. 2, 9 (Yellow/MRJP), 10 (PCA)
               run figures bash $A/figures_resolved/figure3/code/run_chain.sh
               run figures python3 $A/supp_fig_s2/make_supp_fig_s2.py
               run figures python3 $A/supp_fig_s7/code/01_identity_with_references.py
               run figures python3 $A/supp_fig_s7/code/02_plot_supp_fig_s7.py
               run figures Rscript $A/supp_fig_s9/pca_supp_fig_s9.R
               # copy into outputs/ with the final Supplementary Figure numbers (S2 schematic, S9 Yellow/MRJP, S10 PCA)
               for e in pdf png svg; do cp $A/supp_fig_s2/Supplementary_Figure_S2.$e outputs/figures/ 2>/dev/null || true
                 cp $A/supp_fig_s7/results/Supplementary_Figure_7.$e outputs/figures/Supplementary_Figure_S9.$e 2>/dev/null || true
                 cp $A/supp_fig_s9/Supplementary_Figure_S9.$e outputs/figures/Supplementary_Figure_S10.$e 2>/dev/null || true; done ;;
  previous)    # re-analysis of PRJNA1077402 (Results 3.7, Supplementary Data 7)
               P=$A/previous_paper_reanalysis; mkdir -p $P/comparison
               run previous Rscript $P/code/01_deseq2_prjna1077402.R $P/data/counts_rsubread_exon_fcformat.txt $P/data/runs.tsv $P/results_rsubread_exon
               for s in 02_explore_settings 03_threshold_scan 05_lfc_threshold_tables; do run previous Rscript $P/code/$s.R $P/results_rsubread_exon; done
               run previous python3 $P/code/04_compare_with_this_study.py
               run previous python3 $P/code/06_yellow_sensitivity.py
               run previous Rscript $P/code/07_interaction_and_themes.R
               run previous Rscript $P/code/09_themes_in_newly_annotated.R ;;
  *) echo "unknown step $step"; exit 1;;
esac; done
echo "[$(date +%H:%M:%S)] done"
