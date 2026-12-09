# Does ProtT5 replicate homology annotation? (6 Dec 2026)

**Code:** `t5_vs_ho_concordance.R`.
- **Inputs:** final parent-pruned, ID-resolved predictions.
- **HO:** union of the UniProt fly-ortholog, SwiftOrtho, OrthoFinder and HMMER sources. Terms are split on both "|" and ",", so the
  HMMER separator problem does not occur here.
- **T5:** ProtT5 only.
- **Classes:** exact / close / related / unrelated, as in Supplementary Fig. 1.
- **Similarity:** Wang best match.

## Part 1: proteome, genes with both annotations (HO terms against the same gene's ProtT5 terms)

| Aspect | Genes | Exact | Same branch (exact + close + related) | Shuffled same branch | Wang best match: observed / shuffled |
|---|---|---|---|---|---|
| BP | 9,294 | 35.8% | 49.6% | 3.4% | 0.57 / 0.17 |
| MF | 8,666 | 47.6% | 58.8% | 6.3% | 0.66 / 0.19 |
| CC | 8,437 | 35.3% | 54.8% | 18.3% | 0.64 / 0.36 |

## Part 2: enrichment on the same 8,726 tested genes (BP; terms with nominal p < 0.01)

- **HO terms with a T5 term in the same branch:** 12.5–76.7% per gene set, against 2.8–25.2% for random T5-tested term sets of the same
  size.
- **Wang best-match average:** above the 95th percentile of the null in all 8 sets (0 of 200 random draws were as high).
- **Shared genes:** 44–100% (median ~67%) of the genes behind the HO terms are also behind T5 terms.
- **FDR-significant HO terms (10):**
  - 8 are recovered exactly by T5: GPCR and neuropeptide signalling, two histidine catabolism terms, protein dephosphorylation (×2),
    leading strand elongation and chitin-based cuticle development.
  - 1 is recovered as a close relative: negative regulation of cysteine-type endopeptidase activity, matched by negative regulation of
    endopeptidase activity.
  - 1 is unrelated: positive regulation of nematode male tail tip morphogenesis.
- stage3_down and late_interaction were skipped (fewer than 5 annotated DE genes).

## Part 3: T5 enrichment in the 4,879 tested genes without HO BP annotation

**Totals:** 167 terms at p < 0.01, 38 of them at FDR < 0.05. 51 of the 167 have at least half of their significant genes in one APC group.

**FDR-significant single-family terms:**
- Yellow/MRJP-like group 16172:
  - early interaction (75–90%): peptidyl-tyrosine autophosphorylation, positive regulation of axon regeneration, kinase activity, MAPK,
    RTK signalling;
  - early temporal and stage 1 (52–86%): the same terms;
- two small terms: cuticle molting (3 genes) and potassium transport (9 genes, 56%).

**FDR-significant multi-family terms** (largest group ≤15%):
- tracheal development and morphogenesis (lumen formation, dorsal trunk growth, liquid clearance);
- chorion and vitelline membrane;
- chitin-based cuticle;
- CNS formation, motor neuron axon guidance, neurotrophin synaptic plasticity;
- regulation of Toll signalling, innate immune response, Wnt signalling;
- neuropeptide signalling at stage 1.

## Conclusion

- **Annotation:** ProtT5 agrees with homology far above chance, gene by gene across the proteome.
- **Enrichment:** on the same genes it reproduces the homology results. 9 of 10 FDR-significant HO terms are exact or close, and the
  overall term sets are semantically much closer than random. ProtT5 also adds terms.
- **Genes without homology annotation:** most of the new ProtT5 enrichment rests on many families (the tracheal, cuticle, immune and
  neural terms). The kinase/axon signal is single-family, driven by Yellow/MRJP, as the manuscript already states.
