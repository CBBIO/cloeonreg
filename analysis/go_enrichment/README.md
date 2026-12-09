# GO enrichment (Supplementary Data 4, Supplementary Figure S3)

Rerun of all GO enrichments, 2026-12-03, using the DESeq2-tested background (13,894 genes).

## Re-run everything
```bash
bash code/run_go_enrichment.sh
```
It produces:
- `results/{BP,MF,CC}`: complete outputs, all scored terms. These are for the code/data repository.
- Supplementary Data 4 in `../../supplementary_data/`: one workbook with the FDR and nominal terms for every gene set, method and ontology.
- Supplementary Figure S3 (the volcano plot)
- the validation files in `validation/`

Runtime is about 30 min. It needs R with topGO, GO.db, dplyr, readr, stringr and purrr, plus Python 3 with pandas and openpyxl. Inputs: GO predictions from `../../data/predictions/`, and DESeq2 results from `../differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv`.

## Method (identical to the published pipeline except the background)
| Item | Setting |
|---|---|
| Test | topGO `weight01` + Fisher; BH over all scored terms per gene set × method × ontology |
| Significant | adjusted p < 0.05 |
| Exploratory | weight01 p < 0.01 with adjusted p ≥ 0.05 (labelled "nominal p<0.01") |
| **Background** | **13,894 DESeq2-tested genes ∩ annotated genes** (BP: 8,749 HO / 13,880 T5 and AGG; MF: 8,604 / 13,386; CC: 9,270 / 13,874). The published tables used all annotated genes (~16,280). |
| HO | union of UniProt, OrthoFinder, SwiftOrtho and HMMER transfers |
| T5 | ProtT5-first: ProtT5 → SeqVec → homology → DeepGOPlus (first source that annotates the gene) |
| AGG | homology-first: homology → ProtT5 → SeqVec → DeepGOPlus |
| Stage-specific sets | padj < 0.05 and \|log2FC\| ≥ 1, split into up and down (817/138, 158/27, 42/6) |
| Temporal sets | regenerating padj < 0.05: 2,398 (stage 1→2) and 2,065 (stage 2→3) |
| Interaction sets | padj < 0.05: 219 and 5 |
| Yellow exclusion test (`early_interaction_minus9`) | the 219 interaction genes minus the nine Yellow/MRJP GO-driver genes; background unchanged |

The mappings are built exactly as in `code/original_pipeline_reference/aggregated_enrichment.R`, with one fix. That script requests `..._orthofinder_collapsed_BP.csv` and `..._swiftortho_collapsed_BP.csv`, but the files are named `..._collapsedBP.csv` (no underscore) and the script silently skipped missing files. With the names fixed, the published tables are reproduced exactly.

## Validation (`validation/`)
- `rerun_original_background_BP/`: the same code run with the original background. It reproduces the published tables for **27 of 28 comparable gene set × method tables, with identical FDR sets and identical annotation counts**.
  - The one exception is G protein-coupled receptor signalling in the stage 1→2 temporal set (T5): published q = 0.0499, rerun q = 0.0517. The old code applied BH to p-values rounded for display; this code uses exact p-values.
  - Details: `REPRODUCTION_original_background_vs_published.tsv`.
- `CHANGE_published_vs_13894_background.tsv`: FDR terms kept, lost and gained per gene set and method.

## FDR < 0.05 BP terms with the 13,894 background
| Gene set | HO | T5 | AGG | Genes (T5) |
|---|---|---|---|---|
| Stage 1 up | 2 | 9 | 7 | 816 |
| Stage 1 down | 3 | 2 | 3 | 138 |
| Stage 2 up | 2 | 1 | 0 | 158 |
| Stage 2 down | 0 | 1 | 1 | 27 |
| Stage 3 up | 0 | 0 | 0 | 41 |
| Stage 3 down | – | 0 | 0 | 6 |
| Temporal 1→2 | 1 | 21 | 23 | 2,398 |
| Temporal 2→3 | 1 | 17 | 12 | 2,063 |
| Interaction 1→2 | 1 | 5 | 4 | 219 |
| Interaction 2→3 | – | 0 | 0 | 5 |
| Interaction 1→2 without the nine Yellow genes | 1 | 0 | 1 | 210 |

"–" means fewer than 5 annotated genes, so the set was not tested. Gene counts are annotated genes. For example, 2 of the 2,065 stage 2→3 temporal genes have no BP annotation in T5.
