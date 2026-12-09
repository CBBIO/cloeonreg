"""Supplementary Figure 7 (renumbered 6 Dec 2026; was 10, then 9): the two Methuselah-like groups (conserved group 7843, divergent C. dipterum-only group 16012), in the style of Fig. 5B,C.
A  expression heatmap (group means of within-gene standardised log2(normalised count + 1)), stage 1 log2FC and early interaction (ΔΔ, q)
B  trajectories (biological replicates + condition means) for the three group-16012 genes and the three most induced group-7843 genes
C  provisional positions in the chromosome-level assembly (GCF_949628265.1; best blastp hit per gene, ../results/new_assembly_best_hits.tsv),
   plus the additional group-16012 copy LOC135945372.
Inputs: analysis/differential_expression/data_processed/02_NORMALIZED_EXPRESSION.tsv, collapsed_sample_metadata.csv; Supplementary Data 6.
Usage: python3 plot_methuselah_figure.py -> ../results/Supplementary_Figure_Methuselah.{pdf,svg,png}
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
H = Path(__file__).resolve().parents[1]; R = H.parents[1]
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#555555",
                     "axes.linewidth": .6, "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white"})
TEAL, RED, DARK, PALE, G16, G78 = "#00A6B0", "#E45C54", "#202020", "#E2E8EB", "#B03A7A", "#5A6B7B"
ev = pd.read_excel(glob.glob(str(R / "supplementary_data/Supplementary Data 6*.xlsx"))[0], sheet_name="6_gene_evidence")
ev = ev[ev.orthogroup_number.astype(str).isin(["7843", "16012"])].copy(); ev["grp"] = ev.orthogroup_number.astype(str)
ev = ev.sort_values(["grp", "stage1_DE_log2FC"], ascending=[False, False])   # 7843 first, then 16012
ev = pd.concat([ev[ev.grp == "7843"], ev[ev.grp == "16012"]])
genes = ev.gene.tolist(); E = ev.set_index("gene")
expr = pd.read_csv(R / "analysis/differential_expression/data_processed/02_NORMALIZED_EXPRESSION.tsv", sep="\t").set_index("gene")
meta = pd.read_csv(R / "analysis/differential_expression/data_processed/collapsed_sample_metadata.csv")
meta["stage"] = meta.stage + 1
samples = meta["sample"].tolist(); L = np.log2(expr.loc[genes, samples].astype(float) + 1)
Z = (L.sub(L.mean(1), axis=0)).div(L.std(1, ddof=1) + 1e-9, axis=0)
cols = [(s, c) for s in (1, 2, 3) for c in ("regeneration", "control")]
gz = np.column_stack([Z[meta[(meta.stage == s) & (meta.condition == c)]["sample"]].mean(1) for s, c in cols])
fig = plt.figure(figsize=(183 / 25.4, 247 / 25.4))
gs = GridSpec(3, 1, height_ratios=[1.25, 1.2, 1.15], hspace=0.5, left=0.11, right=0.97, top=0.93, bottom=0.115)
# ---- A
axA = fig.add_subplot(gs[0]); n = len(genes)
axA.imshow(gz, aspect="auto", cmap="RdBu_r", vmin=-1.8, vmax=1.8, extent=(0, 6, n, 0))
axA.set_xticks(np.arange(6) + .5); axA.set_xticklabels([f"{'R' if c == 'regeneration' else 'C'} S{s}" for s, c in cols]); axA.xaxis.tick_top()
axA.set_yticks(np.arange(n) + .5); axA.set_yticklabels(genes, fontsize=6.5); axA.tick_params(length=0)
k = (ev.grp == "7843").sum(); axA.axhline(k, color=DARK, lw=1)
for s in axA.spines.values(): s.set_visible(False)
axA.set_xlim(0, 11.2)
for i, g in enumerate(genes):
    lf, sig = E.loc[g, "stage1_DE_log2FC"], E.loc[g, "stage1_DE_significant"] == 1
    axA.text(6.9, i + .62, f"{lf:+.1f}", ha="right", fontsize=6.5, fontweight="bold" if sig else "normal", color=DARK if sig else "#8A949C")
    ei = E.loc[g, "early_interaction_significant"] == 1
    axA.add_patch(plt.Rectangle((7.3, i + .1), .55, .8, color=TEAL if ei else PALE))
    axA.text(9.3, i + .62, f"{E.loc[g, 'early_interaction_log2FC']:.2f}", ha="right", fontsize=6.5, fontweight="bold" if ei else "normal", color=DARK if ei else "#8A949C")
    q = E.loc[g, "early_interaction_padj"]; axA.text(11.1, i + .62, f"{q:.2g}", ha="right", fontsize=6.5, fontweight="bold" if ei else "normal", color=DARK if ei else "#8A949C")
for x, lab in ((6.9, "S1 log2FC"), (7.57, "I1"), (9.3, "ΔΔ"), (11.1, "q")): axA.text(x, -.6, lab, ha="right" if lab != "I1" else "center", fontsize=7)
for y0, y1, lab, col in ((0, k, "Methuselah-like\nconserved (7843)", G78), (k, n, "divergent\n(16012)", G16)):
    axA.annotate("", xy=(-1.95, y0 + .1), xytext=(-1.95, y1 - .1), xycoords="data", arrowprops=dict(arrowstyle="-", color=col, lw=2), annotation_clip=False)
    axA.text(-2.15, (y0 + y1) / 2, lab, rotation=90, ha="center", va="center", fontsize=7, color=col, fontweight="bold", clip_on=False)
fig.text(0.005, 0.975, "A  Expression of the two Methuselah-like groups", fontsize=9, fontweight="bold")
axA.text(0, n + 1.0, "R = regenerating; C = control. Heatmap: group means of within-gene standardised log2(normalised count + 1).\n"
         "S1 log2FC: bold = DE at stage 1 (adjusted p < 0.05, |log2FC| ≥ 1). Teal = significant early interaction; ΔΔ = interaction coefficient; q = adjusted p.", fontsize=6, va="top")
# ---- B
sub = gs[1].subgridspec(2, 3, hspace=.75, wspace=.32)
top3 = ev[ev.grp == "7843"].nlargest(3, "stage1_DE_log2FC").gene.tolist()
show = ev[ev.grp == "16012"].gene.tolist() + top3
for j, g in enumerate(show):
    ax = fig.add_subplot(sub[j // 3, j % 3])
    for cond, col, dx in (("control", TEAL, .06), ("regeneration", RED, -.06)):
        m = meta[meta.condition == cond]; y = L.loc[g, m["sample"]].values
        ax.scatter(m.stage + dx, y, s=9, color=col, alpha=.8, edgecolor="white", lw=.3, zorder=3)
        mu = [L.loc[g, m[m.stage == s]["sample"]].mean() for s in (1, 2, 3)]; ax.plot([1, 2, 3], mu, color=col, lw=1.4, zorder=2)
    ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["S1", "S2", "S3"]); ax.set_xlim(.6, 3.4)
    grp = E.loc[g, "grp"]; ei = E.loc[g, "early_interaction_significant"] == 1
    ax.set_title(f"{g} ({grp})" + (f"\nΔΔ = {E.loc[g, 'early_interaction_log2FC']:.2f}; q = {E.loc[g, 'early_interaction_padj']:.2g}" if ei else f"\nS1 log2FC = {E.loc[g, 'stage1_DE_log2FC']:+.1f}"),
                 fontsize=6.8, fontweight="bold" if ei else "normal", color=G16 if grp == "16012" else G78)
    if j % 3 == 0: ax.set_ylabel("log2(count + 1)")
yB = gs[1].get_position(fig).y1; fig.text(0.005, yB + 0.035, "B  Representative trajectories", fontsize=9, fontweight="bold")
fig.legend(handles=[plt.Line2D([], [], color=TEAL, marker="o", lw=1.4, ms=4, label="Control"), plt.Line2D([], [], color=RED, marker="o", lw=1.4, ms=4, label="Regenerating")],
           loc="upper right", bbox_to_anchor=(0.97, yB + 0.05), ncol=2, frameon=False, fontsize=7)
# ---- C
bot = gs[2].subgridspec(1, 2, width_ratios=[1.05, 1], wspace=0.55)
axC = fig.add_subplot(bot[0])
chrom = {"1": 43195403, "2": 37456129, "3": 37097636, "4": 36396660, "X": 33197927}
pos = pd.read_csv(H / "results/new_assembly_best_hits.tsv", sep="\t", dtype={"chromosome": str})
pos = pd.concat([pos, pd.DataFrame([dict(group=16012, gene="extra copy", new_gene="LOC135945372", chromosome="X", start=19048282)])])
pos["group"] = pos.group.astype(str)
order = list(chrom)
for i, c in enumerate(order):
    y = len(order) - 1 - i
    axC.add_patch(plt.Rectangle((0, y - .12), chrom[c] / 1e6, .24, color="#D5DADF", lw=0))
    axC.text(-.8, y, f"chr {c}", ha="right", va="center", fontsize=7)
    sp = pos[pos.chromosome == c].drop_duplicates(["new_gene"])
    for _, r in sp.iterrows():
        col = G16 if r.group == "16012" else G78; yy = y + (.32 if r.group == "16012" else -.32)
        axC.plot([r.start / 1e6] * 2, [y - .14, y + .14], color=col, lw=1.6)
        axC.plot(r.start / 1e6, yy, marker="v" if r.group == "16012" else "^", ms=4.2, color=col, mfc=col if r.gene != "extra copy" else "white")
for g, lab, ha in (("CD12318", "CD12318 + copy", "right"), ("CD05949", "CD05949", "left"), ("CD06903", "CD06903", "center")):
    r = pos[pos.gene == g].iloc[0]; y = len(order) - 1 - order.index(r.chromosome)
    yl = y - .72 if r.chromosome == "X" else y + .62
    axC.text(r.start / 1e6 + {"right": -0.6, "left": 0.6, "center": 0}[ha], yl, lab, ha=ha, va="center", fontsize=6, color=G16)
axC.set_xlim(-0.5, 45); axC.set_ylim(-1.05, len(order) - .2); axC.set_yticks([]); axC.spines["left"].set_visible(False)
axC.set_xlabel("Position (Mb; chromosome-level assembly)")
axC.legend(handles=[plt.Line2D([], [], color=G78, marker="^", lw=0, ms=5, label="conserved Methuselah-like (7843)"),
                    plt.Line2D([], [], color=G16, marker="v", lw=0, ms=5, label="divergent Methuselah-like (16012)"),
                    plt.Line2D([], [], color=G16, marker="v", mfc="white", lw=0, ms=5, label="additional 16012 copy (newer annotation)")],
           loc="upper left", bbox_to_anchor=(-0.05, -0.22), ncol=1, frameon=False, fontsize=6.3)
axC.set_title("C  Genomic location", loc="left", fontsize=9, fontweight="bold", x=-0.2, pad=10)

# ---- D: pairwise identity
axD = fig.add_subplot(bot[1])
im = pd.read_csv(H / "results/identity_matrix.tsv", sep="\t").set_index("protein"); labs = im.index.tolist(); Mx = im[labs].to_numpy(float)
axD.imshow(Mx, cmap="YlOrRd", vmin=15, vmax=100)
short = [l.replace("Cd ", "").replace(" (16012, extra)", "*").replace(" (16012)", "").replace(" (7843)", "") for l in labs]
cols_lab = [G16 if "16012" in l else (G78 if "7843" in l else ("#2C6BA0" if l.startswith("Nt") else DARK)) for l in labs]
axD.set_xticks(range(len(labs))); axD.set_yticks(range(len(labs)))
axD.set_xticklabels(short, rotation=90, fontsize=5.5); axD.set_yticklabels(short, fontsize=5.5)
for tl, c in zip(axD.get_xticklabels(), cols_lab): tl.set_color(c)
for tl, c in zip(axD.get_yticklabels(), cols_lab): tl.set_color(c)
for i in range(len(labs)):
    for j in range(len(labs)):
        if i != j: axD.text(j, i, f"{Mx[i, j]:.0f}", ha="center", va="center", fontsize=4.6, color="white" if Mx[i, j] > 60 else DARK)
for b in (3.5, 6.5, 8.5): axD.axhline(b, color="white", lw=1.2); axD.axvline(b, color="white", lw=1.2)
axD.tick_params(length=0)
for sp_ in axD.spines.values(): sp_.set_visible(False)
axD.set_title("D  Pairwise amino-acid identity (%)", loc="left", fontsize=9, fontweight="bold", x=-0.42, pad=10)

out = H / "results/Supplementary_Figure_Methuselah"
for ext in ("pdf", "svg", "png"): fig.savefig(f"{out}.{ext}", dpi=300)
print("written", out)
