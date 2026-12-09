"""Build Supplementary Data 4 (all GO enrichment results in one workbook) from the rerun (13,894-gene background).

One long-format sheet per ontology lists every term that is FDR-significant or nominally significant (weight01 p < 0.01),
for every gene set and annotation method, with its contributing genes and their homology annotation.
Complete outputs (all scored terms) stay in analysis/go_enrichment/results/ and are meant for the code/data repository.

Usage: python3 build_go_tables.py <results_dir> <supplementary_data_dir>
"""
import glob
import re
import sys
from pathlib import Path

import pandas as pd

RES, OUT = Path(sys.argv[1]), Path(sys.argv[2])
DATA = Path(__file__).resolve().parents[3] / "data"   # revised_2026-12-02/data
METHODS = ["HO", "T5", "AGG"]
SETS = {  # file stem -> (gene set label, family)
    "stage1_up": ("Stage 1 (6 hpa) up", "stage-specific"), "stage1_down": ("Stage 1 (6 hpa) down", "stage-specific"),
    "stage2_up": ("Stage 2 (48-72 hpa) up", "stage-specific"), "stage2_down": ("Stage 2 (48-72 hpa) down", "stage-specific"),
    "stage3_up": ("Stage 3 (7 dpa) up", "stage-specific"), "stage3_down": ("Stage 3 (7 dpa) down", "stage-specific"),
    "early_temporal": ("Stage 1->2 temporal (regenerating gills)", "temporal"),
    "late_temporal": ("Stage 2->3 temporal (regenerating gills)", "temporal"),
    "early_interaction": ("Stage 1->2 condition-by-stage interaction", "interaction"),
    "late_interaction": ("Stage 2->3 condition-by-stage interaction", "interaction"),
    "early_interaction_minus9": ("Stage 1->2 interaction without the nine Yellow/MRJP GO-driver genes", "Yellow exclusion test"),
}

# per-gene homology annotation (Drosophila orthologs / Pfam domains), harvested once from the previous enrichment tables into
# data/go_enrichment/homology_annotation_by_gene.tsv (3,665 genes)
annot = {r.gene: set(str(r.homology_annotation).split(",")) for r in pd.read_csv(DATA / "go_enrichment/homology_annotation_by_gene.tsv", sep="\t").itertuples()}
annotate = lambda genes: "; ".join(f"{g}: {', '.join(sorted(annot[g]))}" for g in str(genes).split(",") if g in annot)

sheets, index = {}, []
for ont in ("BP", "MF", "CC"):
    rows = []
    for stem, (label, fam) in SETS.items():
        for m in METHODS:
            f = RES / ont / f"{stem}_{m}_{ont}.tsv"
            if not f.exists():
                index.append((label, fam, m, ont, "not tested (<5 annotated genes)", "", ""))
                continue
            d = pd.read_csv(f, sep="\t")
            index.append((label, fam, m, ont, "", int((d.padj < 0.05).sum()), int(((d.weight01_fisher < 0.01) & (d.padj >= 0.05)).sum())))
            k = d[(d.padj < 0.05) | (d.weight01_fisher < 0.01)].copy()
            k.insert(0, "method", m); k.insert(0, "analysis", fam); k.insert(0, "gene_set", label)
            k["tier"] = k.padj.map(lambda q: "FDR<0.05" if q < 0.05 else "nominal p<0.01 (exploratory)")
            k["homology_annotation"] = k.significant_genes.map(annotate)
            rows.append(k)
    sheets[ont] = pd.concat(rows)[["gene_set", "analysis", "method", "GO.ID", "Term", "Annotated", "Significant", "Expected",
                                   "weight01_fisher", "padj", "tier", "significant_genes", "homology_annotation"]]

legend = pd.DataFrame([
    ("Table", "Supplementary Data 4. GO enrichment of the stage-specific, temporal and condition-by-stage interaction gene sets, by annotation source and ontology."),
    ("Sheets", "BP, MF, CC: one row per enriched term x gene set x annotation method (terms with FDR < 0.05 or nominal weight01 p < 0.01). "
               "Index: number of terms per tier for every gene set, method and ontology. Complete results (all scored terms) and code: analysis repository."),
    ("Background", "The 13,894 genes tested by DESeq2 with at least one annotation in the corresponding mapping."),
    ("Test", "topGO weight01 algorithm with Fisher's exact test; Benjamini-Hochberg correction over all scored terms per gene set, method and ontology."),
    ("Tiers", "FDR<0.05: significant. 'nominal p<0.01 (exploratory)': weight01 p < 0.01 but FDR >= 0.05."),
    ("Methods", "HO = homology only (union of UniProt, OrthoFinder, SwiftOrtho and HMMER transfers). T5 = ProtT5-first (ProtT5; if none, SeqVec; then homology; then DeepGOPlus). "
                "AGG = homology-first aggregate (homology; then ProtT5; SeqVec; DeepGOPlus). Each gene takes its GO terms from the first source in its chain that annotates it."),
    ("Gene sets", "Stage-specific: DESeq2 adjusted p < 0.05 and |log2FC| >= 1 (regenerating vs contralateral control), split into up- and down-regulated genes. "
                  "Temporal: adjusted p < 0.05 for the change within regenerating gills (2,398 and 2,065 genes). Interaction: adjusted p < 0.05 for the condition-by-stage term (219 and 5 genes). "
                  "Yellow exclusion test: the 219 early-interaction genes minus CD04199, CD04200, CD09117, CD09814, CD12383, CD13311, CD13313, CD13390 and CD13420; background unchanged."),
    ("Columns", "Annotated: background genes annotated to the term; Significant: selected genes annotated to the term; Expected: expected under the null; "
                "significant_genes: contributing genes; homology_annotation: Drosophila orthologs / Pfam domains of those genes where available."),
], columns=["item", "definition"])
idx = pd.DataFrame(index, columns=["gene_set", "analysis", "method", "ontology", "note", "terms_FDR<0.05", "terms_nominal_only"])

for old in list(OUT.glob("Supplementary Table S[456]. *GO*.xlsx")) + list(OUT.glob("Supplementary Data 4.*.xlsx")):
    old.unlink()                      # previous GO workbooks (older names included)
path = OUT / "Supplementary Data 4. GO enrichment of stage-specific, temporal and interaction gene sets.xlsx"
with pd.ExcelWriter(path, engine="openpyxl") as xw:
    legend.to_excel(xw, sheet_name="Legend", index=False)
    idx.to_excel(xw, sheet_name="Index", index=False)
    for ont, df in sheets.items():
        df.to_excel(xw, sheet_name=ont, index=False)
print(path.name, {k: len(v) for k, v in sheets.items()}, f"annotation dictionary: {len(annot)} genes")
