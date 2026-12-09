#!/usr/bin/env python3
# COPIED from cloeon_codex/integrated_regeneration_analysis/scripts/04_prepare_aspect_coverage_panels.py
# (2026-12-04). Changes vs original, paths only:
#   * PRED, OUT, ANY_OUT taken from the command line instead of the codex tree:
#       python3 04_prepare_aspect_coverage_panels.py <predictions_dir> <out_dir> <expected_universe>
#   * MATRIX = revised_2026-12-02/analysis/differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv
#     (byte-identical to the codex tables/02_INTEGRATED_GENE_MATRIX.tsv; read-only).
#   * The hard-coded universe assertion (16335) now compares with <expected_universe>
#     (16335 for the original predictions, 16287 for predictions_resolved).
# No other logic changed.
"""Make matched all-gene/DE-gene GO-aspect coverage counts from local mappings."""
import csv
import sys
from pathlib import Path

REVISED = Path(__file__).resolve().parents[4]
PRED = Path(sys.argv[1])
OUTDIR = Path(sys.argv[2]); OUTDIR.mkdir(parents=True, exist_ok=True)
EXPECTED_UNIVERSE = int(sys.argv[3])
MATRIX = REVISED / "analysis" / "differential_expression" / "results" / "02_INTEGRATED_GENE_MATRIX.tsv"
OUT = OUTDIR / "04_MATCHED_ANNOTATION_COVERAGE_PANELS.tsv"
ANY_OUT = OUTDIR / "04_ANY_GO_ANNOTATION_COVERAGE.tsv"
ASPECTS = ("BP", "MF", "CC")
CATEGORIES = ("Homology", "Added by pLM", "Added by DeepGO/Plus", "No annotation")


def genes(path):
    result = set()
    with path.open() as handle:
        for line in handle:
            name, sep, terms = line.partition("\t")
            if sep and terms.strip():
                result.add(name.removeprefix("CLODIP_2_"))
    return result


def source_sets(aspect):
    homology = genes(PRED / "aggregation_methods" /
                     f"MASTER_CD_UNIPROT_197152_homologybased{aspect}_NOTDUP.csv")
    plm = set().union(*(
        genes(PRED / method /
              f"MASTER_CD_UNIPROT_197152_{method}_collapsed_{aspect}.csv")
        for method in ("prott5", "seqvec")
    ))
    deep = set().union(*(
        genes(PRED / method /
              f"MASTER_CD_UNIPROT_197152_{method}_collapsed_{aspect}.csv")
        for method in ("deepgo", "deepgoplus")
    ))
    return homology, plm, deep


def number(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return float("nan")


with MATRIX.open(newline="") as handle:
    records = list(csv.DictReader(handle, delimiter="\t"))

contrasts = []
for stage in range(3):
    prefix = f"stage_{stage}_regeneration_vs_control_"
    de = {row["gene"] for row in records
          if number(row[prefix + "padj"]) < 0.05
          and abs(number(row[prefix + "log2FoldChange"])) > 1}
    contrasts.append((f"Stage {stage + 1}", de))
for stage in range(2):
    prefix = f"time_{stage}_{stage + 1}_interactions_"
    de = {row["gene"] for row in records if number(row[prefix + "padj"]) < 0.05}
    contrasts.append((f"Interaction {stage + 1} to {stage + 2}", de))
assert [len(x) for _, x in contrasts] == [955, 185, 48, 219, 5]

sources = {aspect: source_sets(aspect) for aspect in ASPECTS}
universe = set().union(*(s for three in sources.values() for s in three))
assert len(universe) == EXPECTED_UNIVERSE, len(universe)

with OUT.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(("panel", "aspect", "contrast", "total_genes", "category", "genes", "percent"))
    for aspect in ASPECTS:
        homology, plm, deep = sources[aspect]
        for panel, contrast, population in (("A", "All genes", universe),) + tuple(
                ("B", label, de) for label, de in contrasts):
            groups = (population & homology,
                      population & (plm - homology),
                      population & (deep - homology - plm),
                      population - (homology | plm | deep))
            assert sum(map(len, groups)) == len(population)
            for category, group in zip(CATEGORIES, groups):
                writer.writerow((panel, aspect, contrast, len(population), category,
                                 len(group), round(100 * len(group) / len(population), 4)))
print(f"Wrote {OUT}")

# Count each gene once across BP, MF and CC. The same source priority is applied
# to the union, so an HO annotation in any aspect places the gene in HO.
ho_any = set().union(*(sources[aspect][0] for aspect in ASPECTS))
def method_any(method):
    return set().union(*(
        genes(PRED / method /
              f"MASTER_CD_UNIPROT_197152_{method}_collapsed_{aspect}.csv")
        for aspect in ASPECTS
    ))


t5_any = method_any("prott5")
seqvec_any = method_any("seqvec")
deepgo_any = method_any("deepgo")
deepgoplus_any = method_any("deepgoplus")
plm_any = t5_any | seqvec_any
deep_any = deepgo_any | deepgoplus_any
with ANY_OUT.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(("contrast", "total_genes", "homology_any",
                     "prott5_any", "seqvec_any", "plm_any",
                     "deepgo_any", "deepgoplus_any", "deepgo_or_plus_any",
                     "added_by_plm_any", "added_by_deepgo_any",
                     "any_go_annotation", "no_annotation", "any_go_percent"))
    for contrast, population in (("All genes", universe),) + tuple(contrasts):
        ho = population & ho_any
        added_plm = population & (plm_any - ho_any)
        added_deep = population & (deep_any - ho_any - plm_any)
        absent = population - (ho_any | plm_any | deep_any)
        annotated = len(population) - len(absent)
        assert sum(map(len, (ho, added_plm, added_deep, absent))) == len(population)
        writer.writerow((contrast, len(population), len(ho),
                         len(population & t5_any), len(population & seqvec_any),
                         len(population & plm_any), len(population & deepgo_any),
                         len(population & deepgoplus_any), len(population & deep_any),
                         len(added_plm), len(added_deep), annotated, len(absent),
                         round(100 * annotated / len(population), 4)))
print(f"Wrote {ANY_OUT}")
