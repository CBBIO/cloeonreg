"""Supplementary Fig. 2 rebuilt as an editable SVG (5 Dec 2026), from the user's artwork (figures/supplementary/Supplementary_Figure_S2.svg,
16:50): mayfly, gill photos, GO network and cell cartoon are embedded as 600-dpi images cut from it (CMYK photo converted to RGB; assets/).
All text is Arial (5-11 pt at the final width of 183 mm). Changes requested by the user and Fer:
  - panel 2 = temporal changes within regenerating gills (2,398 and 2,065 genes); control gills may also change (no longer flat);
  - example trajectories do not imply a fixed direction (panel 3 shows one decreasing and one increasing regenerating trajectory);
  - axes labelled Expression / Stage; legend wording regenerating / contralateral control.
Usage: python3 make_supp_fig_s2.py -> Supplementary_Figure_S2.{svg,pdf,png} in this folder
"""
import base64, subprocess
from pathlib import Path
from PIL import Image
HERE = Path(__file__).resolve().parent; A = HERE / "assets"
W, H = 183.0, 132.5                         # mm
PT = 0.3528                                 # mm per point
RED, REDL, BLUE, BLUEL = "#C0392B", "#E8A39A", "#1F5F99", "#93B4D3"
PANEL, BORDER, TXT = "#ECEEF2", "#A9AEB6", "#1A1A1A"
STAGE_FILL = ["#F2DED4", "#D3E3DC", "#CDD7E4"]
out = []
def t(x, y, s, size=7, weight="normal", anchor="middle", fill=TXT, style="normal"):
    s = s.replace("&", "&amp;").replace("<", "&lt;")
    out.append(f'<text x="{x:.2f}" y="{y:.2f}" font-family="Arial" font-size="{size * PT:.3f}" font-weight="{weight}" font-style="{style}" '
               f'text-anchor="{anchor}" fill="{fill}">{s}</text>')
def tspans(x, y, parts, size=7, anchor="middle"):
    inner = "".join(f'<tspan fill="{c}" font-weight="{w}">{s}</tspan>' for s, c, w in parts)
    out.append(f'<text xml:space="preserve" x="{x:.2f}" y="{y:.2f}" font-family="Arial" font-size="{size * PT:.3f}" text-anchor="{anchor}">{inner}</text>')
def rect(x, y, w, h, fill="none", stroke="none", sw=0.25, rx=1.2, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{d}/>')
def line(x1, y1, x2, y2, stroke=TXT, sw=0.3, dash=None, marker=False):
    d = f' stroke-dasharray="{dash}"' if dash else ""; m = ' marker-end="url(#arrow)"' if marker else ""
    out.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{stroke}" stroke-width="{sw}"{d}{m}/>')
def circle(x, y, r, fill="none", stroke="none", sw=0.3, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{d}/>')
def img(name, x, y, h=None, w=None):
    p = A / f"{name}.png"; iw, ih = Image.open(p).size
    if h is None: h = w * ih / iw
    if w is None: w = h * iw / ih
    b64 = base64.b64encode(p.read_bytes()).decode()
    out.append(f'<image x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" preserveAspectRatio="xMidYMid meet" xlink:href="data:image/png;base64,{b64}"/>')
    return w, h

# ---- header ----
img("mayfly", 6, 0.5, h=27)
out.append('<path d="M 31 15.5 C 36 15.5, 37 11.5, 44.5 11.5" fill="none" stroke="#C0392B" stroke-width="0.45" stroke-dasharray="1.2 0.8" marker-end="url(#arrowred)"/>')
for i, (lab, sub) in enumerate((("Stage 1", "Wound healing (6–8 hpa)"), ("Stage 2", "Regeneration (48–72 hpa)"), ("Stage 3", "Recovery (7 dpa)"))):
    x = 46 + i * 46
    rect(x, 7.5, 32, 8, fill=STAGE_FILL[i], stroke="#7F8C9A", sw=0.3)
    t(x + 16, 12.9, lab, size=9, weight="bold"); t(x + 16, 20, sub, size=7)
    if i < 2: line(x + 34, 11.5, x + 44, 11.5, stroke="#555555", sw=0.45, marker=True)
# ---- panels ----
PX = (3, 63, 123); PW = 57; PY, PH = 25, 86.5
titles = ("1. Stage-specific", "2. Temporal (regenerating gills)", "3. Condition × stage interaction")
for x, ti in zip(PX, titles):
    rect(x, PY, PW, PH, fill=PANEL, stroke=BORDER, sw=0.3, rx=1.5, dash="1 0.7"); t(x + PW / 2, PY + 5, ti, size=8, weight="bold")
# panel 1
x0 = PX[0]
for i, (gill, yc) in enumerate((("gill_s1_amp", 41), ("gill_s2_amp", 57), ("gill_s3_amp", 73))):
    rect(x0 + 2, yc - 2.8, 11, 5.6, fill=STAGE_FILL[i], stroke="#333333", sw=0.3, rx=1.2, dash="1.2 0.6"); t(x0 + 7.5, yc + 1, f"Stage {i + 1}", size=6, weight="bold")
    circle(x0 + 20.5, yc, 6.2, stroke="#E07B4F", sw=0.35, dash="1.1 0.7"); img(gill, x0 + 16, yc - 4.6, h=9.2)
    t(x0 + 28.5, yc + 1, "vs", size=7, weight="bold")
    circle(x0 + 36.5, yc, 6.2, stroke="#4F7FAE", sw=0.35, dash="1.1 0.7"); img("gill_s1_con", x0 + 33, yc - 4.6, h=9.2)
img("go_network", x0 + 43.4, 34.9, h=14.2)
line(x0 + 50.5, 50.2, x0 + 50.5, 54.2, stroke=TXT, sw=0.3, marker=True); t(x0 + 50.5, 57.8, "GO analysis", size=6.5)
rect(x0 + 43, 60, 15, 19, fill="none", stroke="#888888", sw=0.3, rx=1, dash="0.8 0.6"); t(x0 + 50.5, 63.5, "Functions &amp;".replace("&amp;", "&"), size=6); t(x0 + 50.5, 66.3, "processes", size=6)
img("cell_cartoon", x0 + 43.6, 68.5, w=13.8)
t(x0 + PW / 2, 95, "Genes differentially expressed between", size=7); tspans(x0 + PW / 2, 98.6, [("regenerating and control gills ", TXT, "normal"), ("at each stage", TXT, "normal")], size=7)
tspans(x0 + PW / 2, 110.2, [("Stage-specific DEGs + ", TXT, "bold"), ("GO enrichment", "#1F5F99", "bold")], size=7.5)
# mini plots
def miniplot(px, py, reg, con, focus, title, genes):
    """px, py: top-left of the plot block; reg/con: expression at stages 1-3 (0-1); focus: (i, i+1) solid segment."""
    t(px + 26, py, title, size=7); t(px + 26, py + 3.3, genes, size=7)
    ax0, ax1, ay0, ay1 = px + 6, px + 50, py + 21, py + 6
    line(ax0, ay0, ax1, ay0, sw=0.3); line(ax0, ay0, ax0, ay1, sw=0.3)
    xs = [ax0 + 4, (ax0 + ax1) / 2, ax1 - 3]
    Y = lambda v: ay0 - 1.5 - v * (ay0 - ay1 - 3)
    for vals, lc, dc in ((con, BLUEL, BLUE), (reg, REDL, RED)):
        for j in range(2):
            line(xs[j], Y(vals[j]), xs[j + 1], Y(vals[j + 1]), stroke=lc, sw=0.55, dash=None if (j, j + 1) == focus else "1 0.7")
        for j in range(3): circle(xs[j], Y(vals[j]), 0.75, fill=dc)
    for j in range(3): t(xs[j], ay0 + 2.6, str(j + 1), size=5.5)
    t(ax1 - 1, ay0 + 5.4, "Stage", size=6, anchor="end")
    out.append(f'<text transform="translate({ax0 - 1.6:.2f},{(ay0 + ay1) / 2:.2f}) rotate(-90)" font-family="Arial" font-size="{6 * PT:.3f}" text-anchor="middle" fill="{TXT}">Expression</text>')
x2, x3 = PX[1], PX[2]
miniplot(x2 + 2.5, 34, reg=(0.25, 0.85, 0.8), con=(0.2, 0.45, 0.5), focus=(0, 1), title="Stage 1 → Stage 2", genes="(2,398 genes)")
line(x2 + 4, 62.5, x2 + PW - 4, 62.5, stroke="#9AA0A8", sw=0.2, dash="0.5 0.5")
miniplot(x2 + 2.5, 66, reg=(0.55, 0.85, 0.2), con=(0.5, 0.6, 0.45), focus=(1, 2), title="Stage 2 → Stage 3", genes="(2,065 genes)")
t(x2 + PW / 2, 98.6, "Genes changing between consecutive stages", size=7)
tspans(x2 + PW / 2, 102.2, [("in regenerating gills", RED, "bold"), (", whether or not they", TXT, "normal")], size=7)
t(x2 + PW / 2, 105.6, "also change in control gills", size=7)
tspans(x2 + PW / 2, 110.2, [("Temporal DEGs + ", TXT, "bold"), ("GO enrichment", "#1F5F99", "bold")], size=7.5)
miniplot(x3 + 2.5, 34, reg=(0.85, 0.25, 0.35), con=(0.5, 0.55, 0.5), focus=(0, 1), title="Stage 1 → Stage 2", genes="(219 genes)")
line(x3 + 4, 62.5, x3 + PW - 4, 62.5, stroke="#9AA0A8", sw=0.2, dash="0.5 0.5")
miniplot(x3 + 2.5, 66, reg=(0.6, 0.3, 0.85), con=(0.5, 0.45, 0.45), focus=(1, 2), title="Stage 2 → Stage 3", genes="(5 genes)")
t(x3 + PW / 2, 98.6, "Genes whose change between stages", size=7)
tspans(x3 + PW / 2, 102.2, [("differs between ", TXT, "normal"), ("regenerating", RED, "bold"), (" and ", TXT, "normal"), ("control", BLUE, "bold"), (" gills", TXT, "normal")], size=7)
t(x3 + PW / 2, 105.6, "(example trajectories; direction varies among genes)", size=5.5, style="italic")
tspans(x3 + PW / 2, 110.2, [("Interaction genes + ", TXT, "bold"), ("GO enrichment", "#1F5F99", "bold")], size=7.5)
# ---- legend ----
rect(18, 115, 147, 16, fill="white", stroke="#333333", sw=0.3, rx=1.5)
for k, g in enumerate(("gill_s1_amp", "gill_s2_amp", "gill_s3_amp")): img(g, 22 + k * 7.2, 116.5, h=7.5)
t(32.5, 128.3, "Amputated (regenerating)", size=6, weight="bold", fill="#555555")
img("gill_s1_con", 62.5, 116.5, h=7.5); t(65, 128.3, "Contralateral (control)", size=6, weight="bold", fill="#555555")
line(88, 120.5, 102, 120.5, stroke=REDL, sw=0.55); circle(88, 120.5, 0.75, fill=RED); circle(102, 120.5, 0.75, fill=RED); t(95, 128.3, "Regenerating gills", size=6, weight="bold", fill="#555555")
line(112, 120.5, 126, 120.5, stroke=BLUEL, sw=0.55); circle(112, 120.5, 0.75, fill=BLUE); circle(126, 120.5, 0.75, fill=BLUE); t(119, 128.3, "Control gills", size=6, weight="bold", fill="#555555")
line(136, 119, 146, 119, stroke="#777777", sw=0.5); t(148, 119.9, "transition tested", size=5.5, anchor="start")
line(136, 123, 146, 123, stroke="#777777", sw=0.5, dash="1 0.7"); t(148, 123.9, "other stages", size=5.5, anchor="start")

defs = ('<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="5" markerHeight="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#555555"/></marker>'
        '<marker id="arrowred" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="5" markerHeight="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#C0392B"/></marker></defs>')
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{W}mm" height="{H}mm" viewBox="0 0 {W} {H}">'
       f'{defs}<rect width="{W}" height="{H}" fill="white"/>' + "".join(out) + "</svg>")
(HERE / "Supplementary_Figure_S2.svg").write_text(svg)
ink = "/Applications/Inkscape.app/Contents/MacOS/inkscape"
subprocess.run([ink, str(HERE / "Supplementary_Figure_S2.svg"), "--export-type=pdf", f"--export-filename={HERE / 'Supplementary_Figure_S2.pdf'}"], check=True, capture_output=True)
subprocess.run([ink, str(HERE / "Supplementary_Figure_S2.svg"), "--export-type=png", "--export-dpi=300", f"--export-filename={HERE / 'Supplementary_Figure_S2.png'}"], check=True, capture_output=True)
print("written", HERE / "Supplementary_Figure_S2.svg")
