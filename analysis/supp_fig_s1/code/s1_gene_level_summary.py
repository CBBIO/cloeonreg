"""Gene-level summary of Supplementary Fig. 1D,E: for each method and aspect, the share of annotated genes with at least one exact hit
and with at least one prediction in the same branch (hit, close or related) as a UniProt term, plus the share of unrelated predictions.
Input: results/uniprot2023/S1_all_classified_predictions.tsv (the exact plotted set). Usage: python3 s1_gene_level_summary.py"""
import pandas as pd
from pathlib import Path
R = Path(__file__).resolve().parents[1] / "results/uniprot2023"
d = pd.read_csv(R / "S1_all_classified_predictions.tsv", sep="\t")
g = d.groupby(["ont", "method", "gene"]).best.agg(hit=lambda s: (s == "HIT").any(), branch=lambda s: (s != "UNRELATED").any(), n="size").reset_index()
out = g.groupby(["ont", "method"]).agg(genes=("gene", "size"), genes_with_exact_hit_pct=("hit", "mean"), genes_with_same_branch_pct=("branch", "mean"),
                                       median_predictions_per_gene=("n", "median")).reset_index()
p = d.groupby(["ont", "method"]).best.apply(lambda s: (s == "UNRELATED").mean()).rename("unrelated_predictions_pct").reset_index()
out = out.merge(p, on=["ont", "method"])
for c in ("genes_with_exact_hit_pct", "genes_with_same_branch_pct", "unrelated_predictions_pct"): out[c] = (100 * out[c]).round(1)
out.to_csv(R / "S1DE_gene_level_summary.tsv", sep="\t", index=False); print(out.to_string(index=False))
