"""Reproduce S1.2b/c BP method-family coverage and compute it for the 2,398/2,065 temporal sets."""
import json
from pathlib import Path
import pandas as pd

PRED = Path(__file__).resolve().parents[2] / "data/predictions_resolved"   # ID-resolved prediction files (4 Dec 2026)
STEMS = {"UniProt": ("uniprot", "uniprot_collapsed_"), "OrthoFinder": ("orthofinder", "orthofinder_collapsed"),
         "SwiftOrtho": ("swiftortho", "swiftortho_collapsed"), "HMMER": ("hmmer", "evaluefilter_PfamA_collapsed_"),
         "ProtT5": ("prott5", "prott5_collapsed_"), "SeqVec": ("seqvec", "seqvec_collapsed_"),
         "DeepGOPlus": ("deepgoplus", "deepgoplus_collapsed_")}

def genes(path):
    out = set()
    for line in path.open():
        name, sep, terms = line.partition("\t")
        if sep and terms.strip() and name not in ("NaN", "cloeon_gene"):
            out.add(name.removeprefix("CLODIP_2_"))
    return out

src = {}
for m, (d, stem) in STEMS.items():
    hits = [p for p in (PRED / d).glob("*.csv") if p.name.endswith(stem + "BP.csv")]
    assert len(hits) == 1, (m, hits)
    src[m] = genes(hits[0])
HOM = src["UniProt"] | src["OrthoFinder"] | src["SwiftOrtho"] | src["HMMER"]
PLM = src["ProtT5"] | src["SeqVec"]
DL = src["DeepGOPlus"]

M = pd.read_csv(Path(__file__).resolve().parents[1] / "differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv", sep="\t", low_memory=False).set_index("gene")

def row(label, gs):
    gs = set(gs)
    ann = {g for g in gs if g in HOM or g in PLM or g in DL}
    n = len(ann)
    pct = lambda x: round(100 * x / n, 1) if n else 0.0
    t11 = [label, len(gs), n, pct(len(ann & DL)), pct(len(ann & HOM)), pct(len(ann & PLM))]
    cats = {"DL only": (1, 0, 0), "Hom only": (0, 1, 0), "pLM only": (0, 0, 1), "DL ∩ Hom": (1, 1, 0),
            "DL ∩ pLM": (1, 0, 1), "Hom ∩ pLM": (0, 1, 1), "DL ∩ Hom ∩ pLM": (1, 1, 1)}
    t12 = [label, n]
    for k, (a, b, c) in cats.items():
        cnt = sum(1 for g in ann if (g in DL) == a and (g in HOM) == b and (g in PLM) == c)
        t12.append(f"{cnt} ({pct(cnt)})")
    return t11, t12

sets = {}
for st, code in [("Stage 1 (6 hpa)", "stage_0"), ("Stage 2 (48-72 hpa)", "stage_1"), ("Stage 3 (7 dpa)", "stage_2")]:
    p = M[f"{code}_regeneration_vs_control_padj"]; l = M[f"{code}_regeneration_vs_control_log2FoldChange"]
    sets[f"{st} up"] = M.index[(p < 0.05) & (l > 1)]
    sets[f"{st} down"] = M.index[(p < 0.05) & (l < -1)]
for lab, code in [("Stage 1 (6 hpa) -> Stage 2 (48-72 hpa)", "time_0_1"), ("Stage 2 (48-72 hpa) -> Stage 3 (7 dpa)", "time_1_2")]:
    sets[f"{lab} interaction"] = M.index[M[f"{code}_interactions_padj"] < 0.05]
    sets[f"{lab} temporal (regeneration)"] = M.index[M[f"{code}_regeneration_padj"] < 0.05]
out = {k: row(k, v) for k, v in sets.items()}
for k, (a, b) in out.items():
    print(a); print("   ", b)
json.dump({k: [a, b] for k, (a, b) in out.items()}, open(Path(__file__).with_name("temporal_coverage.json"), "w"))
