# Reproduction of the count matrix from the raw reads (PRJEB69285)

**Question.** Does `read_processing/align_and_count.sh` run on the raw reads reproduce `data/rnaseq_input/counts_genes.csv`, and with it
the differential-expression results?

## Run
- **Reads:** the 40 lane runs (20 libraries × 2 lanes) of PRJEB69285, MD5-verified.
- **Alignment:** Rsubread 2.24.0, `buildindex` on CLODIP2 (GCA_902829235.1) and `align(type = "rna")`, paired-end, one BAM per lane run.
- **Counting:** `featureCounts` on the GFF `gene` features (`ID`), with meta-features, read pairs, no multi-mapping reads, unstranded.
  These are the settings of the published matrix.

## Counts against the published matrix
- Same 16,287 genes and 40 columns.
- Per-sample totals within +0.1–0.4%; per-sample Pearson correlation (log counts) ≥ 0.9977; 51% of cells identical.
- 71% of expressed genes are within 1% of the published totals. Most of the remaining differences are in multi-copy genes, where the
  aligner places reads differently.
- Changing the annotation (GTF exons instead of GFF genes) or counting multi-mapping reads does not change the agreement.
- **Control with Rsubread 2.4.0**, the version used for the published matrix (`read_processing/control_rsubread240.sh`;
  `data/counts_gff_gene_pe_nomulti_rsubread240.tsv`): the same agreement (51% identical cells, totals +0.09–0.39%). The two re-runs
  agree with each other (93% identical cells, totals within 0.02%), and the GFF gene records match an independent copy of the
  annotation. The residual differences therefore lie upstream of counting and are not due to the aligner version or the
  annotation. They are most likely in the exact read files or genome index used for the published BAMs, which were not recorded.

## DESeq2 on the reproduced counts (`analysis/differential_expression/code/01_reproduce_deseq2.R`, unchanged)

| Comparison | DE genes, published | DE genes, reproduced | Shared | % of published recovered | log2FC correlation |
|---|---|---|---|---|---|
| Stage 1 regeneration vs control | 955 | 943 | 925 | 96.9 | 0.974 |
| Stage 2 | 185 | 182 | 180 | 97.3 | 0.923 |
| Stage 3 | 48 | 47 | 45 | 93.8 | 0.884 |
| Stage 1→2, regenerating gills | 2,398 | 2,385 | 2,337 | 97.5 | 0.975 |
| Stage 2→3, regenerating gills | 2,065 | 2,055 | 2,016 | 97.6 | 0.971 |
| Early interaction | 219 | 214 | 204 | 93.2 | 0.943 |
| Late interaction | 5 | 6 | 5 | 100 | 0.903 |
| Stage 1→2, controls | 1,048 | 1,045 | 1,018 | 97.1 | 0.970 |
| Stage 2→3, controls | 818 | 830 | 797 | 97.4 | 0.964 |

**Key genes:**
- Yellow/MRJP-like group 16172: all 24 stage-1 DE genes and all 13 early-interaction genes are reproduced.
- Methuselah-like group 16012: all 3 genes at stage 1 and in the early interaction.
- Group 7843: all 9 stage-1 genes. Its single early-interaction gene (CD00224, adjusted p 0.038) falls just above 0.05.

The tables used here are in `data/`: `counts_gff_gene_pe*.tsv`, `counts_gtf_exon_pe.tsv` and their `summary_*.tsv`, with DESeq2 output in
`deseq2_on_reproduced_counts/`.
