# Differential expression

These are the DESeq2 analyses behind every gene set in the manuscript. The integrated gene matrix produced here is the single input that the GO enrichment (`../go_enrichment`), the annotation coverage (`../annotation_coverage`) and the family analysis read.

## Run
```bash
bash code/run_differential_expression.sh      # about 5 min; needs R with DESeq2, plus Python 3
```
Inputs: `../../data/rnaseq_input/` (`counts_genes.csv` and `colData_stage0-2.csv`); for the reproduction check, `../../data/archived_results/`; for the gene-matrix annotation columns, `../../data/predictions/`.

| Step | Script | Output |
|---|---|---|
| 1 | `01_reproduce_deseq2.R` | `results/<contrast>.tsv` for all 10 contrasts; `results/01_DESEQ2_REPRODUCTION_SUMMARY.tsv` |
| 2 | `01_verify_archived_filters.py` | `results/01_ARCHIVED_FILTER_VERIFICATION.tsv`: shows that the old 418/99 lists = regenerating padj < 0.01 and control padj > 0.5 (provenance only; not used) |
| 3 | `02_normalized_expression.R` | `data_processed/02_NORMALIZED_EXPRESSION.tsv` |
| 4 | `02_integrate_gene_results.py` | `results/02_INTEGRATED_GENE_MATRIX.tsv` (13,894 genes × 107 columns), `results/02_GENE_SET_SUMMARY.tsv` |

## Model (as in the original `deg.R`, copied in `../go_enrichment/code/original_pipeline_reference/`)
- **Preprocessing:** the two lanes (technical replicates) are summed per biological sample (20 samples). Genes with fewer than 15 total counts are removed, leaving 13,894.
- **Stage-specific:** at each stage, `~ condition` (regenerating vs contralateral control); DE = padj < 0.05 and |log2FC| > 1. Result: **955, 185, 48** genes.
- **Temporal:** for each transition, `~ condition + stage + condition:stage`. The change within regenerating gills is the stage coefficient plus the interaction coefficient; significant at padj < 0.05. Result: **2,398 and 2,065** genes.
- **Interaction:** the `condition:stage` coefficient, padj < 0.05. Result: **219 and 5** genes.
- **Global trend:** an LRT of `~ condition * stage` vs `~ condition + stage`, with stage numeric. No significant genes.

## Validation
Running this code regenerates the archived DESeq2 outputs: the maximum |log2FC| difference is 2×10⁻¹⁵ and the gene IDs are identical (`results/01_DESEQ2_REPRODUCTION_SUMMARY.tsv`). The integrated matrix and all ten contrast tables are identical to the versions the downstream analyses used before this folder existed (zero numeric difference). The GO background change therefore does not touch the DE results; it only changes the enrichment statistics.
