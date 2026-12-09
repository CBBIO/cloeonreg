"""Comparison of the re-processed Martin-Blanco et al. 2024 data (PRJNA1077402; Rsubread counts, DESeq2 per pair as in this study's
stage-specific contrasts) with this study. DE = padj < 0.05 and |log2FC| >= 1 in both datasets.
  1. overlap of DE genes (our Stages 1-3 x their 2-3 dpa / 4-5 dpa): Fisher test on genes tested in both, direction agreement, Spearman of log2FC
  2. gene families: Yellow/MRJP-like group 16172 and the other enriched groups (Supplementary Data 6) in their contrasts
  3. GO annotation coverage of their DE genes: UniProt fly-ortholog, homology (HO), ProtT5, integrated (AGG)
Usage: python3 04_compare_with_this_study.py -> comparison/*.tsv"""
import csv, glob, collections
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, spearmanr
H = Path(__file__).resolve().parents[1]; R = H.parents[1]; OUT = H / "comparison"
def de_table(p):
    d = pd.read_csv(p, sep="\t"); d["gene"] = d["gene"].str.replace("CLODIP_2_", "", regex=False); return d.set_index("gene")
ours = {f"our_Stage{i + 1}": de_table(R / f"analysis/differential_expression/results/stage_{i}_regeneration_vs_control.tsv") for i in range(3)}
theirs = {"their_2-3dpa": de_table(H / "results_rsubread_exon/DE_Reg1_vs_Con1_pairwise.tsv"),
          "their_4-5dpa": de_table(H / "results_rsubread_exon/DE_Reg2_vs_Con2_pairwise.tsv"),
          "their_4-5_vs_2-3dpa_regen": de_table(H / "results_rsubread_exon/DE_Reg2_vs_Reg1_pairwise.tsv")}
def sig(d): return d.index[(d.padj < 0.05) & (d.log2FoldChange.abs() >= 1)]
rows = []
for a, da in ours.items():
    for b, db in theirs.items():
        if "regen" in b: continue
        bg = da.index[da.padj.notna()].intersection(db.index[db.padj.notna()])
        A = set(sig(da)) & set(bg); B = set(sig(db)) & set(bg); both = A & B
        tab = [[len(both), len(A - B)], [len(B - A), len(bg) - len(A | B)]]; orr, p = fisher_exact(tab, alternative="greater")
        same = sum(np.sign(da.loc[g, "log2FoldChange"]) == np.sign(db.loc[g, "log2FoldChange"]) for g in both)
        rho = spearmanr(da.loc[list(bg), "log2FoldChange"], db.loc[list(bg), "log2FoldChange"]).correlation
        up_both = sum(da.loc[g, "log2FoldChange"] > 0 and db.loc[g, "log2FoldChange"] > 0 for g in both)
        rows.append(dict(ours=a, theirs=b, genes_tested_both=len(bg), our_DE=len(A), their_DE=len(B), shared_DE=len(both),
                         pct_of_ours=round(100 * len(both) / max(len(A), 1), 1), odds_ratio=round(orr, 2), fisher_p=f"{p:.2e}",
                         same_direction=f"{same}/{len(both)}", shared_up=up_both, shared_down=same - up_both, spearman_log2FC_all_genes=round(rho, 3)))
ov = pd.DataFrame(rows); ov.to_csv(OUT / "01_DE_overlap.tsv", sep="\t", index=False); print(ov.to_string(index=False))
# 2. families
# members of the eight enriched SwiftOrtho groups (Supplementary Data 6) with their stage-1 and early-interaction DE results
fam = pd.read_csv(R / "data/gene_families/eight_enriched_families_members.tsv", sep="\t", dtype={"gene": str})   # as the workbook: integer group ids
_M = pd.read_csv(R / "analysis/differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv", sep="\t", low_memory=False).set_index("gene")
for _c, _m in (("stage1_DE_significant", "stage0_DE_FDR05_absLFC1"), ("early_interaction_significant", "time0_1_interactions_FDR05"),
               ("stage1_DE_log2FC", "stage_0_regeneration_vs_control_log2FoldChange")):
    fam[_c] = fam.gene.map(_M[_m]).astype(float)   # 1/0, NaN for untested genes (as in the workbook)
fam["gene"] = fam["gene"].astype(str); rows = []
for (og, lab), g in fam.groupby(["orthogroup_number", "family_label"]):
    members = set(g.gene)
    for b, db in theirs.items():
        tested = db.index[db.padj.notna()]; m = members & set(tested); S = set(sig(db))
        k = len(m & S); tab = [[k, len(m) - k], [len(S - m), len(tested) - len(m) - len(S - m)]]; orr, p = fisher_exact(tab, alternative="greater")
        up = sum(db.loc[x, "log2FoldChange"] > 0 for x in m & S)
        rows.append(dict(group=og, family=lab, members=len(members), contrast=b, tested=len(m), DE=k, up=up, down=k - up, odds_ratio=round(orr, 2), fisher_p=p))
fr = pd.DataFrame(rows)
fr["padj_BH_within_contrast"] = fr.groupby("contrast").fisher_p.transform(lambda p: np.minimum.accumulate((p.values * len(p) / (np.argsort(np.argsort(p.values)) + 1))[np.argsort(p.values)[::-1]])[::-1][np.argsort(np.argsort(p.values))])
fr["fisher_p"] = fr.fisher_p.map(lambda v: f"{v:.2e}"); fr["padj_BH_within_contrast"] = fr.padj_BH_within_contrast.map(lambda v: f"{min(v, 1):.2e}")
fr.to_csv(OUT / "02_family_tests.tsv", sep="\t", index=False); print(fr.to_string(index=False))
# Yellow members gene-level in their data
y = fam[fam.orthogroup_number.astype(str) == "16172"][["gene", "stage1_DE_significant", "early_interaction_significant", "stage1_DE_log2FC"]].copy()
for b, db in theirs.items():
    y[b + "_log2FC"] = y.gene.map(db.log2FoldChange).round(2); y[b + "_padj"] = y.gene.map(db.padj)
y.to_csv(OUT / "03_yellow_members_in_their_data.tsv", sep="\t", index=False)
# 3. annotation coverage
P = R / "data/predictions_resolved_pruned"   # FINAL (6 Dec 2026): parent-pruned (is_a/part_of)
def genes(files, sep="\t"):
    s = set()
    for f in files:
        for line in open(f):
            parts = line.rstrip("\n").split("\t")
            if len(parts) > 1 and parts[1].strip(): s.add(parts[0].replace("CLODIP_2_", ""))
    return s
src = {"UniProt_fly_ortholog": genes(glob.glob(str(P / "uniprot/*collapsed_*.csv"))),
       "HO": genes(glob.glob(str(P / "aggregation_methods/*homologybased*_NOTDUP.csv"))),
       "ProtT5": genes(glob.glob(str(P / "prott5/*collapsed_*.csv"))),
       "AGG": genes(glob.glob(str(P / "aggregation_methods/*aggregated_based_methods*_NOTDUP.csv")))}
rows = []
for name, d in list(theirs.items()) + list(ours.items()):
    S = set(sig(d)); r = dict(gene_set=name, DE_genes=len(S))
    for k, v in src.items(): r[k] = f"{len(S & v)} ({100 * len(S & v) / max(len(S), 1):.0f}%)"
    no_fly = S - src["UniProt_fly_ortholog"]; r["without_fly_ortholog"] = len(no_fly)
    r["of_those_HO"] = len(no_fly & src["HO"]); r["of_those_ProtT5"] = len(no_fly & src["ProtT5"]); rows.append(r)
cv = pd.DataFrame(rows); cv.to_csv(OUT / "04_annotation_coverage.tsv", sep="\t", index=False); print(cv.to_string(index=False))
