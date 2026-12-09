#!/usr/bin/env python3
# COPIED from cloeon_codex/integrated_regeneration_analysis/scripts/04_prepare_figure2_ho_t5_orgdb.py
# (2026-12-04). Changes vs original, paths only:
#   * PRED and OUT come from the command line instead of <root>/predictions and
#     cloeon_codex/.../experiments/figure2_ho_t5:
#       python3 04_prepare_figure2_ho_t5_orgdb.py <predictions_dir> <out_dir> <n_all> <n_uniprot> <n_cohort>
#   * The hard-coded assertion (16335, 6390, 9945) now compares with the three
#     expected numbers on the command line (original: 16335 6390 9945;
#     predictions_resolved: 16287 6443 9844).
#   * INPUT_SHA256.tsv records absolute paths (inputs no longer under one root).
# No other logic changed.
"""Prepare an independent HO then ProtT5 Figure 2 comparison and OrgDb inputs."""
import csv
import hashlib
import re
import sys
from collections import defaultdict
from pathlib import Path

PRED = Path(sys.argv[1]).resolve()
OUT = Path(sys.argv[2]).resolve()
EXPECTED = tuple(int(x) for x in sys.argv[3:6])
OUT.mkdir(parents=True, exist_ok=True)
ASPECTS = ("BP", "MF", "CC")
STEM = "MASTER_CD_UNIPROT_197152_"


def read_map(path):
    result = defaultdict(set)
    with path.open() as handle:
        for line in handle:
            gene, sep, terms = line.partition("\t")
            if sep:
                result[gene.removeprefix("CLODIP_2_")].update(re.findall(r"GO:\d{7}", terms))
    return dict(result)


def write_tsv(path, header, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


paths = {}
maps = {}
for aspect in ASPECTS:
    paths[("UniProt", aspect)] = PRED / "uniprot" / f"{STEM}uniprot_collapsed_{aspect}.csv"
    paths[("HO", aspect)] = PRED / "aggregation_methods" / f"{STEM}homologybased{aspect}_NOTDUP.csv"
    paths[("ProtT5", aspect)] = PRED / "prott5" / f"{STEM}prott5_collapsed_{aspect}.csv"
    paths[("Integrated", aspect)] = PRED / "aggregation_methods" / f"{STEM}aggregated_based_methods{aspect}_NOTDUP.csv"
    for source in ("UniProt", "HO", "ProtT5", "Integrated"):
        maps[(source, aspect)] = read_map(paths[(source, aspect)])

all_genes = set().union(*(set(m) for m in maps.values()))
uniprot_genes = {gene for aspect in ASPECTS for gene, terms in maps[("UniProt", aspect)].items() if terms}
cohort = all_genes - uniprot_genes
assert (len(all_genes), len(uniprot_genes), len(cohort)) == EXPECTED, (len(all_genes), len(uniprot_genes), len(cohort))

combined = {}
provenance = []
for aspect in ASPECTS:
    layer = {}
    for gene in sorted(all_genes):
        ho_terms = maps[("HO", aspect)].get(gene, set())
        t5_terms = maps[("ProtT5", aspect)].get(gene, set())
        if ho_terms:
            layer[gene] = ho_terms
            provenance.extend((gene, term, aspect, "HO") for term in sorted(ho_terms))
        elif t5_terms:
            layer[gene] = t5_terms
            provenance.extend((gene, term, aspect, "ProtT5") for term in sorted(t5_terms))
    combined[aspect] = layer

write_tsv(OUT / "ORGDB_HO_THEN_T5_GENE_INFO.tsv", ("GID", "SYMBOL", "GENAME"),
          ((gene, gene, "Cloeon dipterum gene") for gene in sorted(all_genes)))
write_tsv(OUT / "ORGDB_HO_THEN_T5_GO.tsv", ("GID", "GO", "EVIDENCE"),
          ((gene, term, source) for gene, term, aspect, source in sorted(provenance)))
write_tsv(OUT / "HO_THEN_T5_PROVENANCE.tsv", ("GID", "GO", "ONTOLOGY", "SOURCE"),
          sorted(provenance))

counts = []
summary = []
for panel, source in (("A · Homology only", {a: maps[("HO", a)] for a in ASPECTS}),
                      ("B · Homology + ProtT5", combined)):
    term_genes = defaultdict(set)
    for gene in cohort:
        for term in source["BP"].get(gene, set()):
            term_genes[term].add(gene)
    counts.extend((panel, term, len(genes), len(cohort), 100 * len(genes) / len(cohort))
                  for term, genes in sorted(term_genes.items()))
    summary.append((panel, len(cohort), sum(bool(source["BP"].get(gene)) for gene in cohort),
                    len(term_genes), sum(map(len, term_genes.values()))))
write_tsv(OUT / "FIGURE2_HO_T5_ALL_BP_COUNTS.tsv",
          ("panel", "go", "genes_with_direct_assignment", "denominator_genes", "percent_of_genes"), counts)
write_tsv(OUT / "FIGURE2_HO_T5_COVERAGE.tsv",
          ("panel", "cohort_genes", "genes_with_BP", "distinct_BP_terms", "direct_gene_GO_pairs"), summary)
write_tsv(OUT / "INPUT_SHA256.tsv", ("source", "aspect", "path", "sha256"),
          ((source, aspect, str(path), hashlib.sha256(path.read_bytes()).hexdigest())
           for (source, aspect), path in sorted(paths.items())))
print("Cohort", len(cohort), "OrgDb direct pairs", len(provenance))
for row in summary:
    print(*row, sep="\t")
