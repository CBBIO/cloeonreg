# Independent (temporal) test of the GO predictions

**Question:** when UniProt later annotated genes that had no GO terms at the time of our analyses, how often had each method already predicted those terms?

```bash
Rscript code/uniprot_temporal_validation.R      # about 2 min → results/TEMPORAL_VALIDATION_SUMMARY.tsv (also Supplementary Data 1, Table 1.4)
```

**Inputs** (all in `../../data/`):
- `uniprot_current_2026-12-03/entries.tsv`: the current UniProt release of UP000494165, downloaded 2026-12-03 via the REST API. All its GO annotations are IEA (electronic); checked with UniProt queries, where 21,646 entries have IEA GO and 0 have any experimental or curated code.
- `predictions/`: the predictions of every method, and the UniProt snapshot used for the analyses.

**Test set (corrected 2026-12-04):**
- **Definition:** genes with no *C. dipterum* UniProt GO in any aspect in July 2023, when the predictions were made (6,365 genes; baseline `data/supp_fig_s1_inputs/uniprot_2023_mappings/`), that now have GO terms in the given aspect: 776 genes for BP, 851 for MF and 1,243 for CC (996 genes overall).
- **Without homology annotation:** 164, 229 and 305 of them have no homology-based annotation, so only the predictors could annotate them.
- **Earlier version:** it took the baseline from `predictions/uniprot/*_uniprot_collapsed_*`. That file is GO transferred from *Drosophila* orthologs, not UniProt, so 4,442 of its 'unannotated' genes already had UniProt GO in 2023.

**Merged UniProt entries:** 121 entries list several CD gene models that encode an identical protein. Their GO terms are assigned to every listed gene model, so all 16,287 analysis genes are found in the current release; none has disappeared.

**Scoring:** as in Supplementary Fig. S1. Each predicted term is a hit (same term), close (direct parent/child), related (ancestor/descendant) or unrelated, using GO.db (GO release 2024-01-17; 22 of 5,087 current UniProt terms are missing from it and are ignored). **Chance control:** each method's predicted term sets are shuffled among the test genes.

**Key result (genes without homology annotation; % of genes):**

| Aspect | ProtT5: exact term | ProtT5: same branch | Shuffled: exact / branch | SeqVec: exact |
|---|---|---|---|---|
| BP | 22% | 35% | 2% / 12% | 23% |
| MF | 29% | 52% | 4% / 12% | 19% |
| CC | 48% | 63% | 28% / 37% | 50% |

DeepGO and DeepGOPlus perform close to the shuffled level, for exact and branch-level matches alike, because they predict very general terms, which also explains their "related"-heavy profile in Supplementary Fig. S1E. Homology methods agree best where they apply, partly because UniProt's automatic pipelines (TreeGrafter, InterPro) draw on related homology sources.

**Caveat:** UniProt's new annotations are themselves electronic, so this measures agreement with independent later annotation, not experimental accuracy.
