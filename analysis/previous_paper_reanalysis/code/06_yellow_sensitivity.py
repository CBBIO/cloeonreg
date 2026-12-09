"""Sensitivity of the Yellow/MRJP-like group 16172 result to the DE criterion, applied identically to both datasets where possible.
Criteria: padj<0.05; padj<0.05 & |log2FC|>=0.585 (1.5-fold); padj<0.05 & |log2FC|>=1 (2-fold, this study's stage criterion);
their data also with the all-sample lfcThreshold=log2(1.5) test that best reproduces their published totals.
Usage: python3 06_yellow_sensitivity.py -> comparison/05_yellow_sensitivity.tsv"""
import glob
from pathlib import Path
import pandas as pd
from scipy.stats import fisher_exact
H = Path(__file__).resolve().parents[1]; R = H.parents[1]
def load(p):
    d = pd.read_csv(p, sep="\t"); d["gene"] = d.gene.str.replace("CLODIP_2_", "", regex=False); return d.set_index("gene")
# members of the eight enriched SwiftOrtho groups (Supplementary Data 6) with their stage-1 and early-interaction DE results
fam = pd.read_csv(R / "data/gene_families/eight_enriched_families_members.tsv", sep="\t", dtype={"gene": str})   # as the workbook: integer group ids
_M = pd.read_csv(R / "analysis/differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv", sep="\t", low_memory=False).set_index("gene")
for _c, _m in (("stage1_DE_significant", "stage0_DE_FDR05_absLFC1"), ("early_interaction_significant", "time0_1_interactions_FDR05"),
               ("stage1_DE_log2FC", "stage_0_regeneration_vs_control_log2FoldChange")):
    fam[_c] = fam.gene.map(_M[_m]).astype(float)   # 1/0, NaN for untested genes (as in the workbook)
Y = set(fam[fam.orthogroup_number.astype(str) == "16172"].gene.astype(str))
sets = {"ours Stage 1 (6-8 hpa)": load(R / "analysis/differential_expression/results/stage_0_regeneration_vs_control.tsv"),
        "ours Stage 2 (48-72 hpa)": load(R / "analysis/differential_expression/results/stage_1_regeneration_vs_control.tsv"),
        "ours Stage 3 (7 dpa)": load(R / "analysis/differential_expression/results/stage_2_regeneration_vs_control.tsv"),
        "theirs 2-3 dpa (pairwise)": load(H / "results_rsubread_exon/DE_Reg1_vs_Con1_pairwise.tsv"),
        "theirs 4-5 dpa (pairwise)": load(H / "results_rsubread_exon/DE_Reg2_vs_Con2_pairwise.tsv"),
        "theirs 2-3 dpa (all samples)": load(H / "results_rsubread_exon/DE_Reg1_vs_Con1_all.tsv"),
        "theirs 4-5 dpa (all samples)": load(H / "results_rsubread_exon/DE_Reg2_vs_Con2_all.tsv")}
crit = {"padj<0.05": 0, "padj<0.05 & FC>=1.5": 0.585, "padj<0.05 & FC>=2": 1}
rows = []
def add(name, d, label, s):
    tested = set(d.index[d.padj.notna()]); m = Y & tested; S = set(s) & tested; k = len(m & S)
    orr, p = fisher_exact([[k, len(m) - k], [len(S - m), len(tested) - len(m) - len(S - m)]], alternative="greater")
    up = int((d.loc[list(m & S), "log2FoldChange"] > 0).sum())
    rows.append(dict(dataset=name, criterion=label, Yellow_tested=len(m), Yellow_DE=k, up=up, down=k - up, all_DE=len(S),
                     pct_Yellow=round(100 * k / max(len(m), 1), 1), pct_all=round(100 * len(S) / len(tested), 1), odds_ratio=round(orr, 2), fisher_p=f"{p:.2e}"))
for name, d in sets.items():
    for label, fc in crit.items(): add(name, d, label, d.index[(d.padj < 0.05) & (d.log2FoldChange.abs() >= fc)])
for name, f in (("theirs 2-3 dpa (all samples)", "DE_Reg1_vs_Con1_all_lfcThr1.5.tsv"), ("theirs 4-5 dpa (all samples)", "DE_Reg2_vs_Con2_all_lfcThr1.5.tsv")):
    d = load(H / "results_rsubread_exon" / f); add(name, d, "lfcThreshold test 1.5-fold (≈ published totals)", d.index[d.padj < 0.05])
t = pd.DataFrame(rows); t.to_csv(H / "comparison/05_yellow_sensitivity.tsv", sep="\t", index=False); print(t.to_string(index=False))
