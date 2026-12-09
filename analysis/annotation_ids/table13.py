"""Supplementary Data 1, Table 1.3a-c (genes with GO by method), computed from a prediction base.
compute(base) -> dict; run as a script to print (python3 table13.py data/predictions | data/predictions_resolved)."""
import glob, re, sys
from pathlib import Path
REV = Path(__file__).resolve().parents[2]
O = ("BP", "MF", "CC")
PAT = {"seqvec": "seqvec/*_seqvec_collapsed_{o}.csv", "prott5": "prott5/*_prott5_collapsed_{o}.csv", "deepgoplus": "deepgoplus/*_deepgoplus_collapsed_{o}.csv",
       "deepgo": "deepgo/*_deepgo_collapsed_{o}.csv", "HO": "aggregation_methods/*_homologybased{o}_NOTDUP.csv", "hmmer": "hmmer/*_collapsed_{o}.csv",
       "uniprot": "uniprot/*_uniprot_collapsed_{o}.csv", "swiftortho": "swiftortho/*_swiftortho_collapsed{o}.csv", "orthofinder": "orthofinder/*_orthofinder_collapsed{o}.csv"}
def keys(base, m, o):
    s = set()
    for f in glob.glob(str(base / PAT[m].format(o=o))):
        for l in open(f):
            a = l.split("\t")
            if len(a) > 1 and "GO:" in a[1]: s.add(a[0])
    return s
def compute(base):
    base = Path(base) if Path(base).is_absolute() else REV / base
    K = {m: {o: keys(base, m, o) for o in O} for m in PAT}
    anyk = lambda ms, o=None: set().union(*(K[m][x] for m in ms for x in ((o,) if o else O)))
    cols = [("All sets, HO + DL/pLM", ["HO", "deepgo", "deepgoplus", "prott5", "seqvec"]), ("DL/pLM union", ["deepgo", "deepgoplus", "prott5", "seqvec"]),
            ("SeqVec", ["seqvec"]), ("ProtT5", ["prott5"]), ("DeepGOPlus", ["deepgoplus"]), ("DeepGO", ["deepgo"]), ("HO aggregate used for GO", ["HO"]),
            ("Four-method direct union", ["uniprot", "swiftortho", "orthofinder", "hmmer"])]
    a = {"Annotated genes total": [len(anyk(ms)) for _, ms in cols]}
    for o in O: a[o] = [len(anyk(ms, o)) for _, ms in cols]
    b = {o: [len(K[m][o] - K["uniprot"][o]) for m in ("deepgo", "deepgoplus", "hmmer", "prott5", "seqvec")] for o in O}
    N = len(anyk(["HO", "deepgo", "deepgoplus", "prott5", "seqvec"]))
    up_any, ho_any = anyk(["uniprot"]), anyk(["HO"])
    c = {"any": [len(up_any), len(ho_any), len(ho_any - up_any), round(100 * len(up_any) / N, 2), round(100 * len(ho_any) / N, 2)]}
    for o in O: c[o] = [len(K["uniprot"][o]), len(K["HO"][o]), len(K["HO"][o] - K["uniprot"][o]), round(100 * len(K["uniprot"][o]) / N, 2), round(100 * len(K["HO"][o]) / N, 2)]
    return {"cols_a": [n for n, _ in cols], "a": a, "b": b, "c": c, "N": N}
if __name__ == "__main__":
    r = compute(sys.argv[1]); print(r["N"]); [print(k, v) for k, v in r["a"].items()]; [print("b", k, v) for k, v in r["b"].items()]; [print("c", k, v) for k, v in r["c"].items()]
