# Gene-level check of regeneration signalling pathways

**Question:** which signalling pathways classically linked to regeneration respond transcriptionally in regenerating *C. dipterum* gills?
The pathways checked are those commonly associated with regeneration in other animals (JNK, JAK/STAT, Wnt, Hedgehog, TNF/Egr, NF-κB and others).

```bash
python3 code/pathway_gene_check.py      # ~15 min the first time (BLAST); seconds afterwards (cached in work/)
```

**Method:**
- **Genes checked:** 169 Drosophila core components and transcriptional targets across 13 pathways (list in the script).
- **Assignment:**
  - two-step BLASTP: Drosophila → *C. dipterum* (e < 1e-5), then each candidate → Drosophila-only proteome;
  - a gene is assigned when that Drosophila gene is its best hit;
  - `BBH` marks reciprocal best hits (data/sequences/MASTER_vs_DROME.BBH).
- **Expression:** DE calls from the 13,894-gene DESeq2 results:
  - stage-specific: padj < 0.05 and |log2FC| ≥ 1;
  - temporal and interaction: padj < 0.05.
- **Note:** `MASTER_CD_UNIPROT_197152_MASTER_DROME_PROTEOME.fasta` also contains the *C. dipterum* proteins, so only `_DROME` entries are used as targets.

**In the paper:** Supplementary Data 1 (Table 1.5), with a Results sentence, a Discussion paragraph and a Methods paragraph (edit_colleague_version.py §7).

**Outputs:** `results/PATHWAY_GENES_DE.tsv` (every assignment with log2FC/padj per contrast), `results/PATHWAY_SUMMARY.tsv`.

## Findings (log2FC regenerating vs control)

**Early (6 hpa), regeneration-specific responses**

| Pathway | Genes induced at 6 hpa (log2FC) |
|---|---|
| JNK | *puc*-like 1.46 (one-way best hit, 51% id), *Mmp1* 1.68 (BBH), *kay*/Fos-like 1.89 (bZIP region only). *bsk*, *hep* and *Jra* are not induced, as expected for kinases regulated by phosphorylation. |
| PDGF/VEGF (Pvf–Pvr) | *Pvr*-like CD15505 5.00 (and 2.25 at 48–72 hpa), *Pvf1*-like CD04403 4.22, 2.80 and 1.57 at all three stages; *Pvf1* (BBH) CD04400 1.12. Also *aos* 1.06 and *drk* 1.07. *Egfr* (BBH) is unchanged. |
| Toll/Imd (NF-κB) | *Relish* 1.99 (BBH), *cactus* 2.14 (BBH), *spätzle*-like 1.36. In the condition × stage interaction, *Rel* and *cact* go back down from 6 hpa to 48–72 hpa. |
| Insulin | *InR* 1.16 (BBH), *Lnk* 1.25 (BBH), *ImpL2* 1.66, 0.98 and 0.67 at all stages (BBH). |
| IAP (BIR domain) | 8 of 31 genes whose best hit is *Diap1* are induced, up to 5.49 (CD03025). This is an expanded BIR family with no reciprocal best hits, so the genes are IAP-like, not 1:1 *Diap1* orthologs. |
| FGF receptor-like | 2 RTKs with best hit *htl* (no BBH): 3.21 and 1.20. Assignment within RTKs is uncertain. |

**Not induced at any stage, although the genes are expressed and detected**

- **JAK/STAT:** *Stat92E* (BBH), *dome*, *hop* and the readout *Socs36E* (70% id) are all unchanged. *upd1/2/3* were not detected, which is expected given how fast these cytokines evolve.
- **Wingless/Wnt:** *wg* (BBH) unchanged, no stage-specific change in any Wnt gene.
- **Hedgehog:** *hh* (BBH), *ptc* unchanged.
- **Dpp/BMP:** *dpp* (BBH) unchanged.
- **Notch:** *N* (BBH) unchanged.
- **Hippo:** *yki*, *ex* unchanged at each stage.
- **Ecdysone checkpoint:** *Ilp8* and *Lgr3* not detected.

**Later changes that are shared with control gills**

Several genes change between stages in regenerating gills, but by similar amounts in the contralateral controls, and the condition × stage interaction is not significant. These look like developmental or moult-cycle changes, not regeneration-specific ones:
- *Wnt2* (BBH): +2.15 regenerating vs +1.62 control, 48–72 hpa → 7 dpa.
- *Wnt5* (BBH): +1.47 vs +1.07.
- *Delta*-like: −4.1/+5.1 vs −2.6/+3.7.
- Ecdysone-response genes *Hr3* (BBH): −4.0/+4.5 vs −3.6/+3.7; *Eip75B*: −1.4/+1.7 vs −1.0/+1.1. This is consistent with an ecdysone pulse during the moult cycle.

**Caveats:**
- An unchanged transcript does not mean an inactive pathway: JAK/STAT, Wnt, Hh and Dpp may act post-transcriptionally or in few cells, which whole-gill RNA-seq would miss.
- One-way best hits without BBH (*puc*, *kay*, *Pvr*-like, *htl*-like, IAP-like) should be called "-like".
- Fast-evolving ligands (*upd*, *Ilp8*, antimicrobial peptides) are not detectable by BLASTP.
