#!/usr/bin/env python3
# NEW helper (2026-12-04). No script that wrote FIGURE2_HO_T5_53_REPRESENTATIVE_TERMS.tsv
# or FIGURE2_HO_T5_13_B_ONLY_TERMS.tsv was found in cloeon_codex, so this rebuilds them
# from the plot's source-data table. Its output from the ORIGINAL predictions is checked
# byte-for-byte against data/figure3_source/ before it is trusted for the resolved run.
#   python3 derive_representative_tables.py <SOURCE_DATA.tsv> <out_dir>
# Order: panel-B genes descending, then GO ID ascending; marker = rank among B-only terms.
import csv
import sys
from pathlib import Path

src, out = Path(sys.argv[1]), Path(sys.argv[2])
rows = list(csv.DictReader(src.open(), delimiter="\t"))
A, B = "A · Homology only", "B · Homology + ProtT5"
by = {}
for r in rows:
    by.setdefault(r["go"], {})[r["panel"]] = r
cohort = int(rows[0]["denominator_genes"])
assert all(int(r["denominator_genes"]) == cohort for r in rows)
terms = []
for go, d in by.items():
    a, b = d[A], d[B]
    terms.append(dict(go=go, term=b["term"], theme=b["theme"],
                      ha=int(a["genes_with_direct_assignment"]), pa=float(a["percent_of_genes"]),
                      hb=int(b["genes_with_direct_assignment"]), pb=float(b["percent_of_genes"]),
                      new=b["new_in_B"] == "TRUE"))
terms.sort(key=lambda t: (-t["hb"], t["go"]))
rank = 0
with (out / "FIGURE2_HO_T5_53_REPRESENTATIVE_TERMS.tsv").open("w", newline="") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(("marker", "GO_ID", "term", "functional_theme", "HO_genes", "HO_percent",
                "HO_plus_ProtT5_genes", "HO_plus_ProtT5_percent", "B_only"))
    bonly = []
    for t in terms:
        marker = ""
        if t["new"]:
            rank += 1
            marker = str(rank)
            bonly.append((rank, t))
        w.writerow((marker, t["go"], t["term"], t["theme"], t["ha"], f"{t['pa']:.3f}",
                    t["hb"], f"{t['pb']:.3f}", "yes" if t["new"] else "no"))
with (out / "FIGURE2_HO_T5_13_B_ONLY_TERMS.tsv").open("w", newline="") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(("rank", "GO_ID", "term", "functional_theme", "genes_in_panel_B", f"percent_of_{cohort}"))
    for r, t in bonly:
        w.writerow((r, t["go"], t["term"], t["theme"], t["hb"], f"{t['pb']:.3f}"))
print("representatives", len(terms), "B-only", len(bonly), "cohort", cohort)
