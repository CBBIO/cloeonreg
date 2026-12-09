"""Coverage numbers of the manuscript (Results 2.1-2.3, Table 1, Fig. 2, Fig. 3 cohort), computed from a prediction base.
Usage: python3 coverage_numbers.py data/predictions            (reproduces the published numbers; keys counted as in the original files)
       python3 coverage_numbers.py data/predictions_resolved   (after gene-ID resolution)
Output: JSON on stdout and analysis/annotation_ids/coverage_<base>.json
"""
import json, re, sys
from pathlib import Path
REV = Path(__file__).resolve().parents[2]
BASE = REV / sys.argv[1]
O = ("BP", "MF", "CC")
def read(path):
    d = {}
    for l in open(path):
        a = l.rstrip("\n").split("\t")
        if len(a) > 1 and "GO:" in a[1]:
            d[a[0]] = set(x for x in re.split(r"[|,]", a[1]) if x.startswith("GO:"))
    return d
F = {"uniprot": "uniprot/MASTER_CD_UNIPROT_197152_uniprot_collapsed_{o}.csv",
     "HO": "aggregation_methods/MASTER_CD_UNIPROT_197152_homologybased{o}_NOTDUP.csv",
     "AGG": "aggregation_methods/MASTER_CD_UNIPROT_197152_aggregated_based_methods{o}_NOTDUP.csv",
     "deepgo": "deepgo/MASTER_CD_UNIPROT_197152_deepgo_collapsed_{o}.csv",
     "deepgoplus": "deepgoplus/MASTER_CD_UNIPROT_197152_deepgoplus_collapsed_{o}.csv",
     "prott5": "prott5/MASTER_CD_UNIPROT_197152_prott5_collapsed_{o}.csv",
     "seqvec": "seqvec/MASTER_CD_UNIPROT_197152_seqvec_collapsed_{o}.csv"}
D = {m: {o: read(BASE / p.format(o=o)) for o in O} for m, p in F.items()}
genes = lambda m, o: set(D[m][o])
allg = lambda m: set().union(*(genes(m, o) for o in O))
universe = allg("AGG") | allg("HO") | allg("uniprot")
r = {"universe_genes(AGG keys)": len(universe)}
up = allg("uniprot"); ho = allg("HO")
r["uniprot_any"] = len(up); r["uniprot_pct"] = round(100 * len(up) / len(universe), 1)
r.update({f"uniprot_{o}": len(genes("uniprot", o)) for o in O})
r["HO_any"] = len(ho); r["HO_pct"] = round(100 * len(ho) / len(universe), 1); r["HO_beyond_uniprot"] = len(ho - up)
r.update({f"HO_{o}": len(genes("HO", o)) for o in O})
r.update({f"HO_additional_{o}": len(genes("HO", o) - genes("uniprot", o)) for o in O})
coh = universe - up
r["cohort_no_uniprot"] = len(coh); r["cohort_no_HO_any"] = len(coh - ho); r["cohort_no_HO_pct"] = round(100 * len(coh - ho) / len(universe), 1)
r["cohort_HO_any"] = len(coh & ho)
for o in O:
    for m in ("HO", "deepgo", "deepgoplus", "prott5", "seqvec"):
        r[f"fig2B_{o}_{m}_pct"] = round(100 * len(coh & genes(m, o)) / len(coh), 1)
# Fig. 3: BP in the cohort, HO then ProtT5 where HO lacks BP
hb = coh & genes("HO", "BP"); t5 = coh & genes("prott5", "BP")
r["fig3_HO_BP"] = len(hb); r["fig3_HO_BP_pct"] = round(100 * len(hb) / len(coh), 1)
two = hb | t5; r["fig3_HO_plus_T5_BP"] = len(two); r["fig3_pct"] = round(100 * len(two) / len(coh), 1); r["fig3_gain"] = len(two - hb)
r["fig3_remaining_no_BP"] = len(coh - two)
r["fig3_terms_HO"] = len(set().union(*(D["HO"]["BP"][g] for g in hb)))
r["fig3_terms_two_source"] = len(set().union(*(D["HO"]["BP"][g] for g in hb), *(D["prott5"]["BP"][g] for g in t5 - hb)))
out = Path(__file__).parent / f"coverage_{BASE.name}.json"
out.write_text(json.dumps(r, indent=1)); print(json.dumps(r, indent=1))
