"""Supplementary Fig. 7 with known Yellow/MRJP proteins in panel B (Fer's comment #32, 5 Dec 2026).
Panels A and C: same data and drawing as the published figure (cloeon_codex .../06_plot_supplementary_rstyle.py, 'Sy' block; tables in
cloeon_codex/integrated_regeneration_analysis/tables). Panel B: global amino-acid identity of the nine group-16172 proteins and C. dipterum
yellow-h-like CD10516 against each other, the 14 D. melanogaster yellow-family proteins and Apis mellifera MRJP1-9 (results/identity_matrix_33.tsv,
from 01_identity_with_references.py). Title typo fixed (MJRP -> MRJP).  Usage: python3 02_plot_supp_fig_s7.py -> results/Supplementary_Figure_7.{pdf,png,svg}
"""
import os
from pathlib import Path
HERE = Path(__file__).resolve().parents[1]; T = HERE / "data/upstream_tables"   # gene loci and cross-assembly review of group 16172 (from the upstream family analysis)
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplcache")
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#555555", "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white"})
BLUE = "#00A6B0"; VERM = "#E45C54"; DARK = "#202020"
allold = pd.read_csv(T / "03_YELLOW_G2_ALL_GROUP_GENOMIC_LOCI.tsv", sep="\t"); nine = pd.read_csv(T / "03_YELLOW_G2_NINE_GENOMIC_LOCI.tsv", sep="\t")
review = pd.read_csv(T / "03_YELLOW_G2_NINE_CROSS_ASSEMBLY_REVIEW.tsv", sep="\t")
ident = pd.read_csv(HERE / "results/identity_matrix_33.tsv", sep="\t").set_index("protein")
scaffolds = sorted(nine.scaffold_name.unique(), key=lambda s: int(s.split("s")[-1]))
fig = plt.figure(figsize=(17.5, 16.5))
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1.05, 0.95], width_ratios=[1.25, 1], hspace=.55, wspace=.30)
# A
ax = fig.add_subplot(gs[0, :]); ax.set_title("A   Nine GO-annotated identified genes on original CLODIP2 scaffolds", loc="left", weight="bold", fontsize=15)
for i, scaf in enumerate(scaffolds):
    group = allold[allold.scaffold_name == scaf]; focus = nine[nine.scaffold_name == scaf]
    lo = max(0, group.start_1based.min() - max(5000, group.gene_span_bp.max() * 2)); hi = group.end_1based.max() + max(5000, group.gene_span_bp.max() * 2)
    y = len(scaffolds) - i
    ax.plot([.08, .88], [y, y], color="#BFC7CC", lw=2, transform=ax.get_yaxis_transform())
    focus_order = {g: j for j, g in enumerate(sorted(focus.gene))}
    for _, r in group.iterrows():
        x = .08 + .8 * (r.start_1based - lo) / (hi - lo); x2 = .08 + .8 * (r.end_1based - lo) / (hi - lo); f = r.gene in set(focus.gene)
        ax.plot([x, x2], [y, y], transform=ax.get_yaxis_transform(), color=VERM if f else "#9AA6AD", lw=5 if f else 2, solid_capstyle="round")
        if f:
            ax.scatter([x2 if r.strand == "+" else x], [y], transform=ax.get_yaxis_transform(), marker=">" if r.strand == "+" else "<", s=26, color=VERM, zorder=4)
            ax.text((x + x2) / 2, y + .16 + (.17 if focus_order[r.gene] % 2 else 0), r.gene, transform=ax.get_yaxis_transform(), fontsize=9, ha="center", color=DARK)
    ax.text(.08, y - .25, f"{int(lo):,} bp", transform=ax.get_yaxis_transform(), fontsize=9, ha="left")
    ax.text(.88, y - .25, f"{int(hi):,} bp", transform=ax.get_yaxis_transform(), fontsize=9, ha="right")
    ax.text(.01, y, scaf, transform=ax.get_yaxis_transform(), fontsize=11, ha="left", va="center")
ax.set_ylim(.35, len(scaffolds) + .75); ax.set_xlim(0, 1); ax.axis("off")
ax.text(.01, -.02, "Coral: nine GO-driving models and strand arrow; gray: other group-16172 models. Each scaffold uses its own labeled coordinate ruler.", transform=ax.transAxes, fontsize=10)
# B
ax = fig.add_subplot(gs[1, :]); ax.set_title("B   Pairwise amino-acid identity with known Yellow/MRJP proteins", loc="left", weight="bold", fontsize=14, pad=12)
rows = list(ident.index[:10]); cols = list(ident.columns)
v = ident.loc[rows, cols].to_numpy(float)
im = ax.imshow(v, cmap="YlOrRd", vmin=15, vmax=100, aspect="auto")   # same colour scale as Supplementary Fig. 7D
ax.set_yticks(range(len(rows)), rows, fontsize=9); ax.set_xticks(range(len(cols)), cols, rotation=60, ha="right", fontsize=8.5)
for i in range(len(rows)):
    for j in range(len(cols)): ax.text(j, i, f"{v[i, j]:.0f}", ha="center", va="center", fontsize=6.8, color="white" if v[i, j] > 60 else "#202020")   # as Supplementary Fig. 7D
for xb in (8.5, 9.5, 23.5): ax.axvline(xb, color="white", lw=2.2)
ax.axhline(8.5, color="white", lw=2.2)
for x0, x1, lab in ((0, 8, "C. dipterum group 16172"), (9, 9, "C. dipterum\nyellow-h-like"), (10, 23, "D. melanogaster yellow family"), (24, 32, "Apis mellifera MRJP1–9")):
    ax.text((x0 + x1) / 2, -0.9, lab, ha="center", va="bottom", fontsize=9.5, style="italic", weight="bold")
ax.set_ylim(len(rows) - .5, -1.6)
for s in ax.spines.values(): s.set_visible(False)
cb = fig.colorbar(im, ax=ax, fraction=.025, pad=.01); cb.set_label("% global identity")
# C
ax = fig.add_subplot(gs[2, 0]); ax.set_title("C   Newer assembly: best protein matches", loc="left", weight="bold", fontsize=14, pad=12)
rev = review.sort_values("top_new_start")
for i, r in enumerate(rev.itertuples()):
    y = 8 - i; ax.scatter(r.top_new_start / 1e6, y, s=55, color=BLUE)
    ax.text(r.top_new_start / 1e6 + .035, y, f"{r.old_gene} → {r.top_new_gene}", va="center", fontsize=9)
ax.set_xlim(2.5, 5.5); ax.set_ylim(-.6, 8.7); ax.set_xlabel("Chromosome 2 position (Mb), top protein BLASTP hit"); ax.set_yticks([]); ax.grid(axis="x", color="#E1E5E8", lw=.6)
fig.suptitle("Yellow/MRJP-like (SwiftOrtho group 16172) genomic and sequence evidence", x=.5, ha="center", fontsize=18, weight="bold")
fig.subplots_adjust(left=.09, right=.97, top=.94, bottom=.06)
for ext in ("pdf", "svg", "png"):
    fig.savefig(HERE / f"results/Supplementary_Figure_7.{ext}", dpi=260, bbox_inches="tight", pad_inches=.15)
print("written", HERE / "results/Supplementary_Figure_7.png")
