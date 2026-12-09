# OrthoFinder sensitivity of the gene-family scan (6 Dec 2026)

**Question.** Fig. 5A and Supplementary Data 5 use SwiftOrtho APC groups. Do the results hold with the OrthoFinder orthogroups
that are used for annotation?

**Method.** `orthofinder_family_scan.py` runs the same test as the APC scan. The logic is copied unchanged:
- universe: the 13,894 DESeq2-tested genes;
- the same seven comparisons and gene-level criteria;
- a one-sided hypergeometric test, with BH correction within each comparison.

The groups are OrthoFinder orthogroups (`extracted/input_checked_files2026/Orthogroups.tsv`). Unassigned genes are treated as
single-gene groups, which gives 9,091 orthogroups with at least one tested gene (the APC scan has 8,097).

## Result: 10 of the 12 enriched APC group–comparisons, in 7 of the 8 groups, have an orthogroup at FDR < 0.05

| APC group | Comparison | APC (sig./tested, adj. p) | OrthoFinder groups spanned | Best orthogroup (sig./tested, adj. p) |
|---|---|---|---|---|
| 16172 Yellow/MRJP-like | early interaction | 13/73, 7.9e-7 | 8 | OG0001337 10/31, 2.3e-7 |
| 16172 | stage 1 | 24/73, 3.5e-7 | 8 | OG0000417 19/57, 1.3e-5 |
| 16012 Mth-like, mayfly-specific | early interaction | 3/3, 0.016 | 1 (identical) | OG0015045 3/3, 0.012 |
| 7843 Mth-like, conserved | stage 1 | 9/14, 1.3e-4 | 6 | OG0009364 5/6, 0.011 (*C. dipterum*-only) |
| 1920 | stage 1 / late temporal | 8/10 each | 1 | OG0003238 9/11, 1.3e-5 / 0.013 |
| 16494 | stage 1 / stage 2 | 6/6, 5/6 | 1 | OG0013681, same counts |
| 17379 | stage 1 | 4/4, 0.030 | 1 | OG0016844 4/4, 0.020 |
| 8002 | stage 1 / late temporal | 5/6 / 6/6 | 2 | OG0015216 5/5: 0.0028 / 0.22 (not significant) |
| 3365 proteolysis | late temporal | 14/23, 0.0043 | 5 | OG0000053 9/17, 0.49 (not significant) |

**Group 7843.** All nine of its stage-1 genes fall in five *C. dipterum*-only orthogroups. Its two genes in the orthogroup with the
*D. melanogaster* Methuselah receptors (OG0000153: CD08138, CD09952) are not differentially expressed at stage 1.

**Orthogroups found only with OrthoFinder** (FDR < 0.05, outside the eight APC groups):
- serpins (OG0000104; stages 1 and 2);
- protein-tyrosine phosphatases (OG0010386; early interaction and stage 1);
- S1/CLIP serine proteases (OG0007868, OG0000512; stage 1);
- an NFX1-like helicase group (OG0015231);
- sulfotransferases (OG0000050; late temporal).

These match themes already reported from GO and pathway analyses: serpins and endopeptidase regulation, protein dephosphorylation
in the early interaction, and CLIP proteases in melanisation.

**Conclusion.**
- The two lineage-restricted findings (Yellow/MRJP-like and the Methuselah-like receptors) are robust to the grouping method.
- Finer orthogroups lose power only where an enriched APC family is spread over several orthogroups (3365, and 8002 late temporal).

**Outputs:**
- `results/OF_ALL_ORTHOGROUP_ENRICHMENT_SCAN.tsv`
- `results/APC_vs_OF_enriched_groups.tsv`
- `results/OF_enriched_not_in_APC_enriched_groups.tsv`
- Supplementary Data 5, new sheets 5c and 5d (`add_to_data5.py`)
