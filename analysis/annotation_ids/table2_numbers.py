"""Table 2 (coverage by method family for all genes and DE sets) + ProtT5 and HMMER gene totals, from a prediction base.
Usage: python3 table2_numbers.py data/predictions | data/predictions_resolved
Keys: genes are counted by CD identifier; with the original base the 'All genes' row counts keys as in the published table (CD + symbol keys)."""
import csv, glob, re, sys
from pathlib import Path
REV = Path(__file__).resolve().parents[2]; B = REV / sys.argv[1]
def keys(pats, cd_only):
    s = set()
    for pat in pats:
        for f in glob.glob(str(B / pat)):
            for l in open(f):
                a = l.split("\t")
                if len(a) > 1 and "GO:" in a[1]:
                    m = re.search(r"CD\d+", a[0])
                    s.add(m.group() if m else (None if cd_only else a[0]))
    s.discard(None); return s
HO = lambda c: keys(["aggregation_methods/*homologybased??_NOTDUP.csv"], c)
PLM = lambda c: keys(["prott5/*_collapsed_??.csv", "seqvec/*_collapsed_??.csv"], c)
DG = lambda c: keys(["deepgo/*_collapsed_??.csv", "deepgoplus/*_collapsed_??.csv"], c)
M = list(csv.DictReader(open(REV / "analysis/differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv"), delimiter="\t"))
def de(col, fc=True):
    out = set()
    for r in M:
        p = r.get(f"{col}_padj"); l = r.get(f"{col}_log2FoldChange")
        if p not in (None, "", "NA") and float(p) < 0.05 and (not fc or abs(float(l)) >= 1): out.add(r["gene"])
    return out
sets = {"Stage 1 DE": de("stage_0_regeneration_vs_control"), "Stage 2 DE": de("stage_1_regeneration_vs_control"), "Stage 3 DE": de("stage_2_regeneration_vs_control"),
        "Stage 1 to 2 interaction": de("time_0_1_interactions", False), "Stage 2 to 3 interaction": de("time_1_2_interactions", False)}
for cd_only, label in ((False, "All genes (keys as in files)"), (True, "All genes (CD genes)")):
    ho, plm, dg = HO(cd_only), PLM(cd_only), DG(cd_only); allg = ho | plm | dg
    print(f"{label}: total {len(allg)} | HO {len(ho)} | pLM {len(plm)} ({len(plm - ho)}) | DeepGO {len(dg)} ({len(dg - ho - plm)}) | any {len(allg)}")
ho, plm, dg = HO(True), PLM(True), DG(True)
for n, s in sets.items():
    print(f"{n}: total {len(s)} | HO {len(s & ho)} | pLM {len(s & plm)} ({len(s & plm - ho)}) | DeepGO {len(s & dg)} ({len(s & dg - ho - plm)}) | any {len(s & (ho | plm | dg))}")
print("ProtT5 genes:", len(keys(["prott5/*_collapsed_??.csv"], True)), "| HMMER genes any:", len(keys(["hmmer/*_collapsed_??.csv"], True)))
