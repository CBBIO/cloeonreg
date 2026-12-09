#!/usr/bin/env python3
# Bundled copy for the revised manuscript (2026-12-03); only paths changed. Original in cloeon_codex/integrated_regeneration_analysis/scripts/.
"""Integrate existing DESeq2 results and define transparent, nonexclusive gene sets."""
import csv
import re
from pathlib import Path

root = Path(__file__).resolve().parents[3] / "data"   # revised_2026-12-02/data (predictions/, archived_results/)
out = Path(__file__).resolve().parents[1]   # analysis/differential_expression
tables = out / "results"
raw = out / "data_processed/02_NORMALIZED_EXPRESSION.tsv"
archive = root / "archived_results/filtered_lists"
names = [f"stage_{i}_regeneration_vs_control" for i in range(3)] + [f"time_{w}_{kind}" for w in ("0_1","1_2") for kind in ("control","regeneration","interactions")]

def read(path):
    with path.open(newline="") as handle:
        return {r["gene"]: r for r in csv.DictReader(handle, delimiter="\t")}

source = {name:read(tables / f"{name}.tsv") for name in names}
genes = list(source[names[0]])
assert all(set(d) == set(genes) for d in source.values())
expression = read(raw)
assert set(expression) == set(genes)

def annotation_counts(path, sep):
    d={}
    with path.open() as handle:
        for line in handle:
            parts=line.strip().split("\t")
            if len(parts)<2:continue
            match=re.search(r"CD\d+$",parts[0])
            if not match:continue
            terms={x for x in parts[1].split(sep) if x.startswith("GO:")}
            d[match.group()]=len(terms)
    return d

annotation={}
for ontology in ("BP","MF","CC"):
    annotation[f"HO_{ontology}"]=annotation_counts(root / f"predictions/aggregation_methods/MASTER_CD_UNIPROT_197152_homologybased{ontology}_NOTDUP.csv",",")
    annotation[f"T5_{ontology}"]=annotation_counts(root / f"predictions/prott5/MASTER_CD_UNIPROT_197152_prott5_collapsed_{ontology}.csv","|")
    annotation[f"AGG_{ontology}"]=annotation_counts(root / f"predictions/aggregation_methods/MASTER_CD_UNIPROT_197152_aggregated_based_methods{ontology}_NOTDUP.csv",",")

def gene_id(value):
    match=re.search(r"CD\d+$",value or "")
    return match.group() if match else None

direct={}
with (root / "predictions/uniprot/MASTER_CD_UNIPROT_197152_uniprot.csv").open(newline="") as handle:
    for record in csv.DictReader(handle,delimiter="\t"):
        gene=gene_id(record.get("cloeon_gene"))
        if not gene or not record.get("drome_gene"):continue
        try:score=float(record.get("bit-score") or 0)
        except ValueError:score=0
        if gene not in direct or score>direct[gene][0]:
            direct[gene]=(score,record.get("drome_gene",""),record.get("drome_protein",""),record.get("e-value",""))

swift={}
with (root / "predictions/swiftortho/DROME_swiftuniprot2GO.csv").open(newline="") as handle:
    for record in csv.DictReader(handle,delimiter="\t"):
        gene=gene_id(record.get("cloeon_gene"))
        name=record.get("DROME_gene","")
        if gene and name:swift.setdefault(gene,set()).add(name)

shortlists={w:set(read(archive / f"time_{w}_treatment_only.tsv")) for w in ("0_1","1_2")}
def num(x):
    try:return float(x)
    except:return None
def significant(r,cut=.05):return num(r["padj"]) is not None and num(r["padj"])<cut
def stage_de(r):return significant(r) and num(r["log2FoldChange"]) is not None and abs(num(r["log2FoldChange"]))>1

rows=[]
for gene in genes:
    row={"gene":gene}
    for name in names:
        r=source[name][gene]
        for key in ("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj"):
            row[f"{name}_{key}"]=r[key]
    for key,val in expression[gene].items():
        if key!="gene":row[f"normalized_{key}"]=val
    for key,d in annotation.items():row[f"annotation_{key}_nGO"]=d.get(gene,0)
    match=direct.get(gene)
    row["annotation_direct_drome_gene"]=match[1] if match else ""
    row["annotation_direct_drome_protein"]=match[2] if match else ""
    row["annotation_direct_evalue"]=match[3] if match else ""
    row["annotation_swift_drome_genes"]="|".join(sorted(swift.get(gene,set())))
    for i in range(3):row[f"stage{i}_DE_FDR05_absLFC1"]=stage_de(source[f"stage_{i}_regeneration_vs_control"][gene])
    for w in ("0_1","1_2"):
        for kind in ("regeneration","control","interactions"):
            row[f"time{w}_{kind}_FDR05"]=significant(source[f"time_{w}_{kind}"][gene])
        row[f"time{w}_archived_temporal_shortlist"]=gene in shortlists[w]
        ir=source[f"time_{w}_interactions"][gene]
        row[f"time{w}_interaction_FDR05_absLFC1"]=significant(ir) and abs(num(ir["log2FoldChange"]))>1
    rows.append(row)

with (tables / "02_INTEGRATED_GENE_MATRIX.tsv").open("w",newline="") as handle:
    writer=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter="\t")
    writer.writeheader();writer.writerows(rows)

def flag(r,k):return r[k] is True
sets={
 "early_interaction_all":lambda r:flag(r,"time0_1_interactions_FDR05"),
 "late_interaction_all":lambda r:flag(r,"time1_2_interactions_FDR05"),
 "early_interaction_initial_wound_attenuation":lambda r:flag(r,"time0_1_interactions_FDR05") and flag(r,"stage0_DE_FDR05_absLFC1") and num(r["stage_0_regeneration_vs_control_log2FoldChange"])>0 and flag(r,"time0_1_archived_temporal_shortlist") and num(r["time_0_1_regeneration_log2FoldChange"])<0,
 "early_triple_overlap":lambda r:flag(r,"stage0_DE_FDR05_absLFC1") and flag(r,"time0_1_archived_temporal_shortlist") and flag(r,"time0_1_interactions_FDR05"),
 "late_temporal_interaction_overlap":lambda r:flag(r,"time1_2_archived_temporal_shortlist") and flag(r,"time1_2_interactions_FDR05"),
 "early_interaction_stage2_DE":lambda r:flag(r,"time0_1_interactions_FDR05") and flag(r,"stage1_DE_FDR05_absLFC1"),
 "early_interaction_without_stage1_DE":lambda r:flag(r,"time0_1_interactions_FDR05") and not flag(r,"stage0_DE_FDR05_absLFC1"),
 "stage2_DE_without_stage1_DE":lambda r:flag(r,"stage1_DE_FDR05_absLFC1") and not flag(r,"stage0_DE_FDR05_absLFC1"),
 "persistent_stage1_stage2_DE":lambda r:flag(r,"stage0_DE_FDR05_absLFC1") and flag(r,"stage1_DE_FDR05_absLFC1"),
 "early_temporal_archived_shortlist":lambda r:flag(r,"time0_1_archived_temporal_shortlist"),
 "late_temporal_archived_shortlist":lambda r:flag(r,"time1_2_archived_temporal_shortlist"),
}
setdir=out / "data_processed/gene_sets";setdir.mkdir(exist_ok=True)
summary=[]
for name,predicate in sets.items():
    selected=[r["gene"] for r in rows if predicate(r)]
    (setdir / f"{name}.txt").write_text("\n".join(selected)+"\n")
    summary.append({"set":name,"n":len(selected),"definition":"see 02_integrate_gene_results.py","path":str(setdir / f"{name}.txt")})
with (tables / "02_GENE_SET_SUMMARY.tsv").open("w",newline="") as handle:
    writer=csv.DictWriter(handle,fieldnames=list(summary[0]),delimiter="\t")
    writer.writeheader();writer.writerows(summary)
for x in summary:print(x["set"],x["n"])
