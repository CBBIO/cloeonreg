#!/usr/bin/env python3
"""Sensitivity analysis: the gene-family over-representation scan of Fig. 5A / Supplementary Data 5, repeated with OrthoFinder
orthogroups instead of SwiftOrtho APC groups. Same universe (13,894 DESeq2-tested genes), same seven comparisons and gene-level
criteria, same one-sided hypergeometric test and BH correction within each comparison as
cloeon_codex/integrated_regeneration_analysis/scripts/03_scan_all_swiftortho_families.py (logic copied unchanged).
OrthoFinder: extracted/input_checked_files2026/Orthogroups.tsv (+ Orthogroups_UnassignedGenes.tsv as single-gene groups, as APC singletons);
UniProt accessions mapped to CD genes through data/sequences/MASTER_CD_UNIPROT_197152.fasta; a gene whose isoforms fall in several
orthogroups is counted in each (as for APC).
Usage: python3 orthofinder_family_scan.py"""
import re, csv
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import hypergeom

REV = Path(__file__).resolve().parents[2]; FD = REV.parent; OUT = Path(__file__).resolve().parent / "results"; OUT.mkdir(exist_ok=True)
OF = REV / "data/orthology/orthofinder"
APC_SCAN = REV / "analysis/gene_families/results/03_ALL_SWIFTORTHO_ENRICHMENT_SCAN.tsv"


def bh_adjust(p):
    p = np.asarray(p, dtype=float); order = np.argsort(p, kind="stable")
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]; out = np.empty_like(adj); out[order] = np.clip(adj, 0, 1); return out


acc2cd = {}
for l in open(REV / "data/sequences/MASTER_CD_UNIPROT_197152.fasta"):
    if l.startswith(">"):
        m = re.search(r"CD\d{5}", l)
        if m: acc2cd[l.split("|")[1]] = m.group(0)
M = pd.read_csv(REV / "analysis/differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv", sep="\t", low_memory=False).set_index("gene")
assert len(M) == 13894


def members(cell):
    return {acc2cd[x.split("|")[-1]] for x in cell.split(", ") if x and x.split("|")[-1] in acc2cd}


allmembers = {}
og = pd.read_csv(OF / "Orthogroups.tsv", sep="\t", dtype=str).fillna("")
for o, cell in zip(og.Orthogroup, og.MASTER_CD_UNIPROT_197152):
    g = members(cell)
    if g: allmembers[o] = g
un = pd.read_csv(OF / "Orthogroups_UnassignedGenes.tsv", sep="\t", dtype=str).fillna("")
for o, cell in zip(un.Orthogroup, un.MASTER_CD_UNIPROT_197152):
    g = members(cell)
    if g: allmembers[o] = g
groups = {g: s & set(M.index) for g, s in allmembers.items()}; groups = {g: s for g, s in groups.items() if s}

defs = [("stage1_DE", "stage0_DE_FDR05_absLFC1", "stage_0_regeneration_vs_control_log2FoldChange"),
        ("stage2_DE", "stage1_DE_FDR05_absLFC1", "stage_1_regeneration_vs_control_log2FoldChange"),
        ("stage3_DE", "stage2_DE_FDR05_absLFC1", "stage_2_regeneration_vs_control_log2FoldChange"),
        ("early_temporal", "time0_1_regeneration_FDR05", "time_0_1_regeneration_log2FoldChange"),
        ("late_temporal", "time1_2_regeneration_FDR05", "time_1_2_regeneration_log2FoldChange"),
        ("early_interaction", "time0_1_interactions_FDR05", "time_0_1_interactions_log2FoldChange"),
        ("late_interaction", "time1_2_interactions_FDR05", "time_1_2_interactions_log2FoldChange")]
hitsets = {lab: set(M.index[M[flag].astype(str) == "True"]) for lab, flag, _ in defs}
N = len(M); rec = []
for g, genes in groups.items():
    n = len(genes)
    for lab, _, lfc in defs:
        hits = hitsets[lab]; a = len(genes & hits)
        p = float(hypergeom.sf(a - 1, N, n, len(hits)))
        sv = M.loc[sorted(genes & hits), lfc].dropna().to_numpy(dtype=float) if a else np.array([])
        rec.append({"orthogroup": g, "contrast": lab, "group_genes_n": len(allmembers[g]), "group_tested_n": n, "family_significant_n": a,
                    "expected_n": n * len(hits) / N, "p_one_sided": p, "significant_genes": ",".join(sorted(genes & hits)),
                    "positive_effect_n": int((sv > 0).sum()), "negative_effect_n": int((sv < 0).sum())})
scan = pd.DataFrame(rec); scan["padj_BH_within_contrast"] = np.nan
for lab, _, _ in defs:
    ix = scan.contrast == lab; scan.loc[ix, "padj_BH_within_contrast"] = bh_adjust(scan.loc[ix, "p_one_sided"])
scan["padj_BH_all_7_scans"] = bh_adjust(scan.p_one_sided)
scan.to_csv(OUT / "OF_ALL_ORTHOGROUP_ENRICHMENT_SCAN.tsv", sep="\t", index=False)

# --- comparison with the eight APC groups enriched in the paper
apc = pd.read_csv(APC_SCAN, sep="\t", dtype={"orthogroup_number": str})
apc_sig = apc[apc.padj_BH_within_contrast < 0.05]
from collections import defaultdict
gene2of = defaultdict(set)
for g, s in allmembers.items():
    for x in s: gene2of[x].add(g)
apc_members = {}
for row in csv.reader(open(REV / "data/orthology/MASTER_CD_UNIPROT_197152_23_APC_MASTER_GENES_60.apc.OG.tsv"), delimiter="\t"):
    if row and row[0] in set(apc_sig.orthogroup_number):
        apc_members[row[0]] = {v.split("|", 1)[1].removeprefix("CLODIP_2_") for v in row[1:] if v.startswith("Cloeon|")}
sig = scan[scan.padj_BH_within_contrast < 0.05]
rows = []
for _, r in apc_sig.sort_values(["orthogroup_number", "contrast"]).iterrows():
    hits = set(r.significant_genes.split(",")) if isinstance(r.significant_genes, str) else set()
    ofs = sorted({o for x in apc_members[r.orthogroup_number] for o in gene2of.get(x, ())},
                 key=lambda o: -len(apc_members[r.orthogroup_number] & allmembers[o]))
    best = None
    for o in ofs:
        ss = scan[(scan.orthogroup == o) & (scan.contrast == r.contrast)]
        if ss.empty: continue          # orthogroup without DESeq2-tested genes
        s = ss.iloc[0]
        if len(hits & set(str(s.significant_genes).split(","))) and (best is None or s.padj_BH_within_contrast < best.padj_BH_within_contrast): best = s
    rows.append({"APC_group": r.orthogroup_number, "contrast": r.contrast, "APC_sig/tested": f"{r.family_significant_n}/{r.group_tested_n}",
                 "APC_padj": r.padj_BH_within_contrast, "OF_orthogroups_spanned": len(ofs),
                 "best_OF_orthogroup": None if best is None else best.orthogroup,
                 "OF_sig/tested": None if best is None else f"{best.family_significant_n}/{best.group_tested_n}",
                 "OF_padj": None if best is None else best.padj_BH_within_contrast,
                 "OF_FDR05": False if best is None else bool(best.padj_BH_within_contrast < 0.05)})
cmp = pd.DataFrame(rows); cmp.to_csv(OUT / "APC_vs_OF_enriched_groups.tsv", sep="\t", index=False)
# OF-significant orthogroups not inside an APC-enriched group
in_apc = {o for s in apc_members.values() for x in s for o in gene2of.get(x, ())}
extra = sig[~sig.orthogroup.isin(in_apc)].sort_values("padj_BH_within_contrast")
extra.to_csv(OUT / "OF_enriched_not_in_APC_enriched_groups.tsv", sep="\t", index=False)
print(f"OF groups with >=1 tested gene: {len(groups):,} (APC: 8,097); OF FDR<0.05 rows: {len(sig)} in {sig.orthogroup.nunique()} orthogroups")
pd.set_option("display.width", 250); print(cmp.to_string(index=False))
print("\nOF-enriched orthogroups outside the APC-enriched groups:"); print(extra[["orthogroup", "contrast", "family_significant_n", "group_tested_n", "padj_BH_within_contrast", "significant_genes"]].to_string(index=False))
