#!/usr/bin/env python3
# COPIED from cloeon_codex/integrated_regeneration_analysis/scripts/04_audit_figure2_six_label_genes.py
# (2026-12-04). Changes vs original, paths only:
#       python3 04_audit_figure2_six_label_genes.py <predictions_dir> <out_dir>
#   * UniProt predictions read from <predictions_dir>/uniprot; EXP = <out_dir>.
#   * Gene matrix = revised_2026-12-02/analysis/differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv
#     (byte-identical to the codex copy); Yellow crosswalk read (read-only) from
#     cloeon_codex/.../tables/03_YELLOW_G2_ALL_80_RNASEQ_CROSSWALK.tsv.
# No other logic changed.
"""Link the six selected Figure 2 ProtT5-only BP labels to RNA-seq genes."""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

PRED = Path(sys.argv[1])
EXP = Path(sys.argv[2])
REVISED = Path(__file__).resolve().parents[4]
MATRIX = REVISED / "analysis/differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv"
BASE = None   # upstream folder no longer needed: the Yellow/MRJP-like gene list is read from data/orthology
TERMS = {
    "GO:0031103": "axon regeneration",
    "GO:0010951": "negative regulation of endopeptidase activity",
    "GO:0046740": "transport of virus in host, cell to cell",
    "GO:0018108": "peptidyl-tyrosine phosphorylation",
    "GO:0006954": "inflammatory response",
    "GO:0033674": "positive regulation of kinase activity",
}
CONTRASTS = (
    "stage_0_regeneration_vs_control",
    "stage_1_regeneration_vs_control",
    "stage_2_regeneration_vs_control",
    "time_0_1_regeneration",
    "time_1_2_regeneration",
    "time_0_1_interactions",
    "time_1_2_interactions",
)


def read_tsv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


uniprot = set()
for aspect in ("BP", "MF", "CC"):
    path = PRED / "uniprot" / f"MASTER_CD_UNIPROT_197152_uniprot_collapsed_{aspect}.csv"
    for line in path.open():
        gene, sep, gos = line.partition("\t")
        if sep and re.search(r"GO:\d{7}", gos):
            uniprot.add(gene.removeprefix("CLODIP_2_"))

term_genes = defaultdict(set)
for row in read_tsv(EXP / "HO_THEN_T5_PROVENANCE.tsv"):
    if row["GO"] in TERMS and row["ONTOLOGY"] == "BP" and row["GID"] not in uniprot:
        assert row["SOURCE"] == "ProtT5"
        term_genes[row["GO"]].add(row["GID"])

matrix = {r["gene"]: r for r in read_tsv(MATRIX)}
REPO = Path(__file__).resolve().parents[4]   # Yellow/MRJP-like family = SwiftOrtho APC group 16172 (80 gene models)
yellow = next({v.split("|", 1)[1].removeprefix("CLODIP_2_") for v in row[1:] if v.startswith("Cloeon|")}
              for row in csv.reader(open(REPO / "data/orthology/MASTER_CD_UNIPROT_197152_23_APC_MASTER_GENES_60.apc.OG.tsv"), delimiter="\t") if row and row[0] == "16172")
assert len(yellow) == 80
gene_rows = []
for go, term in TERMS.items():
    for gene in sorted(term_genes[go]):
        data = matrix.get(gene, {})
        row = {"GO_ID": go, "term": term, "gene": gene,
               "RNAseq_tested": gene in matrix, "Yellow_MRJP_group_16172": gene in yellow}
        for contrast in CONTRASTS:
            p, lfc = data.get(contrast + "_padj", ""), data.get(contrast + "_log2FoldChange", "")
            try:
                significant = float(p) < 0.05 and (not contrast.startswith("stage_") or abs(float(lfc)) > 1)
            except (TypeError, ValueError):
                significant = False
            row[contrast + "_padj"] = p
            row[contrast + "_log2FoldChange"] = lfc
            row[contrast + "_significant"] = significant
        gene_rows.append(row)

fields = list(gene_rows[0])
write_tsv(EXP / "FIGURE2_SIX_LABELLED_TERM_GENE_EVIDENCE.tsv", fields, gene_rows)
summary = []
for go, term in TERMS.items():
    rows = [r for r in gene_rows if r["GO_ID"] == go]
    result = {"GO_ID": go, "term": term, "genes_in_panel_B": len(rows),
              "RNAseq_tested_genes": sum(r["RNAseq_tested"] for r in rows),
              "genes_in_Yellow_MRJP_group_16172": sum(r["Yellow_MRJP_group_16172"] for r in rows),
              "genes_significant_in_any_of_seven_contrasts": sum(any(r[c + "_significant"] for c in CONTRASTS) for r in rows)}
    for contrast in CONTRASTS:
        result[contrast + "_significant_genes"] = sum(r[contrast + "_significant"] for r in rows)
    summary.append(result)
write_tsv(EXP / "FIGURE2_SIX_LABELLED_TERM_DE_SUMMARY.tsv", list(summary[0]), summary)
overlap = []
for i, go1 in enumerate(TERMS):
    for go2 in list(TERMS)[i+1:]:
        shared = term_genes[go1] & term_genes[go2]
        overlap.append({"GO_ID_1": go1, "GO_ID_2": go2, "shared_genes": len(shared),
                        "shared_gene_IDs": "|".join(sorted(shared))})
write_tsv(EXP / "FIGURE2_SIX_LABELLED_TERM_OVERLAP.tsv", list(overlap[0]), overlap)
print("Six terms:", ", ".join(f"{go}={len(term_genes[go])}" for go in TERMS))
