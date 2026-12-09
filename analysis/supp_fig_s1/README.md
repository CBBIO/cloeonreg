# Supplementary Fig. S1: replication of the method comparison against UniProt

```bash
Rscript code/supp_fig_s1.R uniprot2023   # as the original S1: gold = July 2023 C. dipterum UniProt GO   (~40 s)
Rscript code/supp_fig_s1.R uniprot2026   # sensitivity: gold = current UniProt (release 2026_04)
```

**Method:** a re-implementation of the evaluation in Barrios-Núñez et al. 2024 (*NAR Genom. Bioinform.* 6, lqae078). The code is in github.com/CBBIO/func-lm (`collect_data.R` `check_terms()`, `report.Rmd`).
- **Classification:** each predicted term is compared with the gold terms of the same gene and ontology (GO.db graph). Its best category is HIT (same term), CLOSE (parent or child), RELATED (other ancestor or descendant) or UNRELATED.
- **Information content:** IC = `GOSemSim::godata(OrgDb)@IC`, using the 2023 *C. dipterum* UniProt OrgDb. Infinite IC values are set to the maximum.
- **Panel B:** follows `report.Rmd`: genes that UniProt annotates in another ontology but not in this one. An alternative count, genes with no UniProt GO at all, is in `S1B_alt_*`.

**Inputs (`../../data/`):**
- `supp_fig_s1_inputs/uniprot_2023_mappings/`: *C. dipterum* UniProt GO, 14 July 2023; 9,934 genes.
- `supp_fig_s1_inputs/org.Cdipterum.eg.db_uniprot2023/`: the OrgDb built from those mappings, installed privately in `R_lib/` so it cannot clash with the Fig. 3 OrgDb.
  - Both copied from `~/myRprojects/Cloeon_collapse_GO_terms/` (`mappings/`, `uniprot_db/`).
- `predictions/*_collapsed_*.csv`: the gene-level predictions used throughout this paper.
- **"orthologs.fly":** `predictions/uniprot/*_uniprot_collapsed_*`. Despite the file name, these are GO terms of *Drosophila* reciprocal-best-hit orthologs (source file `MASTER_CD_UNIPROT_197152_uniprot.csv`, columns `drome_protein`, `source = ISS:FlyBase`).

**Differences from the original figure:**
- It is computed at gene level (16,335 genes) instead of protein level (~30,000 proteins).
- It uses the collapsed predictions, i.e. the most specific terms per gene.
- The original protein-level inputs were not found: not in `~/myRprojects`, the paper folders or the NARGAB Zenodo record, which covers only model organisms.

## Result: Supplementary Fig. S1 still stands

Branch-level agreement (HIT + CLOSE + RELATED, % of predictions on UniProt-annotated genes), 2023 gold standard. The colleague's reading of the original panel E is in brackets.

| | DeepGO | DeepGOPlus | HMMER | Fly orthologs | ProtT5 | SeqVec |
|---|---|---|---|---|---|---|
| BP | 46.3 (~46) | 41.8 (~41) | 98.6 (~99) | 39.6 (~43) | 31.5 (~32) | 26.2 (~28) |
| MF | 61.0 (~62) | 66.2 (~69) | 97.7 | 76.7 (~81) | 61.0 (~63) | 52.6 |
| CC | 59.3 (~59) | 38.8 (~38) | 99.0 | 69.3 (~69) | 60.1 (~62) | 54.1 |

- **Exact term (HIT):** BP ProtT5 11.7%, SeqVec 8.7%, DeepGO 3.4%, DeepGOPlus 1.7%.
- **Information content (median, BP):** DeepGO 2.8 and DeepGOPlus 1.8, against ProtT5 and SeqVec 9.7. Language models predict much more specific terms.
- **HMMER's ~98% HIT is largely circular:** UniProt's 2023 automatic GO for these proteins came mostly from InterPro/Pfam. Against the current UniProt, whose pipelines have diversified, HMMER's HIT share drops to 52–70%.
- **All conclusions hold with the 2026 gold standard.**

Outputs: `results/<gold>/Supplementary_Figure_S1.{pdf,png}` and `S1*.tsv` (all values).
