# cloeonreg

Code and input data for **"Protein language models and early sampling reveal lineage-specific gene families in mayfly gill
regeneration"** (*Cloeon dipterum*). The pipeline goes from the RNA-seq gene counts and the GO predictions of each annotation method to
the paper's results: differential expression, the integrated functional annotation, GO enrichment, gene-family enrichment, annotation
validation, and the re-analysis of a previous gill-regeneration dataset.

## Quick start

```bash
Rscript environment/install_R_packages.R          # R >= 4.4, Bioconductor 3.19
pip install -r environment/requirements.txt       # Python >= 3.10
bash run_all.sh                                   # all steps (about 45 min on 8 cores); or e.g. bash run_all.sh de annotation
```

Each step writes a log to `logs/<step>.log`. Results go to `analysis/<module>/results/`, and the paper's figures and Supplementary Data
tables go to `outputs/`.

## Steps (`run_all.sh`)

| Step | Module(s) | What it does | Paper |
|---|---|---|---|
| `de` | `analysis/differential_expression` | DESeq2 on the 13,894 genes passing the count filter: stage-specific (regenerating vs contralateral control), temporal and condition-by-stage interaction contrasts; integrated gene matrix | Results 1–3, Fig. 5, Supplementary Data 1 |
| `annotation` | `analysis/annotation_ids`, `analysis/go_pruning` | Gene-identifier resolution of the method predictions (`data/predictions` → `data/predictions_resolved`); removal of redundant parent GO terms, is_a/part_of only, GO.db 3.19.1 (`→ data/predictions_resolved_pruned`; unit tests in `test_prune_go.R`) | Methods 3.3 |
| `coverage` | `analysis/annotation_ids`, `analysis/annotation_coverage`, `analysis/figures_resolved/figure4` | Annotation coverage by method and gene set | Tables 1–2, Figs. 2 and 4 |
| `go` | `analysis/go_enrichment` | topGO weight01 enrichment, BP/MF/CC, with the homology (HO), ProtT5-first (T5) and integrated (AGG) mappings | Supplementary Data 4, Supplementary Fig. 3 |
| `families` | `analysis/gene_families`, `analysis/family_orthofinder_sensitivity` | Over-representation of DE genes in all 8,097 SwiftOrtho APC groups (7 comparisons); OrthoFinder sensitivity analysis | Fig. 5A, Supplementary Data 5, Supplementary Note 1 |
| `validation` | `analysis/supp_fig_s1`, `analysis/independent_validation`, `analysis/t5_vs_ho_concordance` | Agreement with July 2023 UniProt GO; test against GO added to UniProt later; homology vs ProtT5 agreement | Supplementary Fig. 1, Supplementary Data 1 (Tables 1.4, 1.7), Supplementary Note 2 |
| `figures` | `analysis/figures_resolved/figure3`, `analysis/supp_fig_s2`, `analysis/supp_fig_s7`, `analysis/supp_fig_s9` | Fig. 3 (homology vs homology + ProtT5 BP annotation); Supplementary Figs. 2, 9 (Yellow/MRJP-like group) and 10 (PCA) | Fig. 3, Supplementary Figs. 2, 9, 10 |
| `previous` | `analysis/previous_paper_reanalysis` | DESeq2 of PRJNA1077402 (Martín-Blanco et al. 2024) and comparison with this study | Results 3.7, Supplementary Data 7 |

**Not run by `run_all.sh`, because they need extra downloads or tools:**
- `read_processing/` (raw reads → counts; see below);
- `analysis/group16012` (Methuselah-like receptors; needs `data/download_external.sh` and remote BLAST, with the commands recorded);
- `analysis/pathway_check` (needs BLAST+).

## Data (`data/`)

| Folder | Content |
|---|---|
| `rnaseq_input/` | Gene count matrix (`counts_genes.csv`: 16,287 genes × 40 lane runs = 20 libraries × 2 lanes) and sample sheets |
| `predictions/` | GO predictions per method and aspect, gene level: UniProt *D. melanogaster* ortholog-based, SwiftOrtho, OrthoFinder, HMMER/Pfam, ProtT5, SeqVec, DeepGO, DeepGO+, and the aggregated mappings |
| `orthology/` | SwiftOrtho APC groups (23 proteomes) and OrthoFinder orthogroups (21 proteomes) |
| `sequences/` | *C. dipterum* reference proteome (UP000494165), *D. melanogaster* proteome, reciprocal best hits |
| `uniprot_current_2026-12-03/`, `supp_fig_s1_inputs/` | UniProt GO of *C. dipterum*, current release and July 2023 (the latter including an OrgDb package, installed automatically) |
| `genome/` | CLODIP2 GFF (GCA_902829235.1). The FASTA is downloaded by `download_external.sh` |
| `archived_results/`, `gene_families/`, `go_enrichment/`, `pfam2go/` | Small auxiliary tables (documented in the scripts that read them) |

## Raw reads

ENA PRJEB69285: 40 paired-end lane runs. `read_processing/fetch.sh` downloads them and `read_processing/align_and_count.sh` produces
the count matrix (Rsubread: `align` + `featureCounts` on GFF genes, read pairs, no multi-mapping reads). A re-run reproduces
`data/rnaseq_input/counts_genes.csv` within 0.1–0.4% per sample (with Rsubread 2.24.0 and with the published 2.4.0),
and DESeq2 recovers 93–100% of the DE genes (`analysis/count_reproduction/README.md`).

## Reproducibility

The pipeline was run from a clean copy of this repository and compared with the results reported in the paper.
- **Byte-identical:**
  - the DE results;
  - the resolved and pruned annotation files;
  - the gene-family scan (56,679 tests) and the OrthoFinder comparison;
  - the Fig. 3 source data;
  - the coverage tables;
  - the cross-study comparison tables.
- **Also byte-identical:** all 96 GO enrichment result files (BP, MF, CC), the Supplementary Fig. 1 tables, the temporal UniProt test
  (Table 1.4) and the homology vs ProtT5 comparison.
- **PCA:** the variance explained reproduces (PC1 68%, PC2 13%).

## Licence and citation

- **Code:** MIT licence (`LICENSE`).
- **Data** (`data/`): CC BY 4.0 (`data/LICENSE.md`; third-party data keep their own terms).

**Data DOI:** [10.5281/zenodo.25016610](https://doi.org/10.5281/zenodo.25016610). The record contains the annotation files, counts,
DE results, orthology data and sequences.

Please cite the paper (reference to be added on publication) and the Zenodo data record.
