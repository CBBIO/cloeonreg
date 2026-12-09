"""Gene-level check of the signalling pathways classically associated with regeneration.

For each pathway, core components and transcriptional targets (readouts) are taken from Drosophila. C. dipterum genes are assigned by
a two-step BLASTP:
  1. Drosophila pathway proteins (all isoforms) vs the C. dipterum UniProt proteome (e-value < 1e-5) -> candidate proteins;
  2. each candidate vs the full Drosophila proteome; the C. dipterum gene is assigned to the pathway gene only if that gene is its
     best Drosophila hit (one-way best hit). Whether the pair is also a reciprocal best hit (BBH, data/sequences/MASTER_vs_DROME.BBH)
     is reported as orthology confidence.
Then the DE status of each assigned gene is read from the integrated DESeq2 matrix (13,894 tested genes):
  stage-specific regeneration vs control (padj < 0.05 and |log2FC| >= 1), temporal changes within regenerating gills (padj < 0.05),
  and condition-by-stage interaction (padj < 0.05).
Usage: python3 pathway_gene_check.py      (paths relative to this script; needs blastp/makeblastdb in PATH; ~5 min)
Outputs (../results/): PATHWAY_GENES_DE.tsv (one row per C. dipterum gene x pathway gene), PATHWAY_SUMMARY.tsv, blast intermediates.
"""
import re, subprocess, sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
REV = HERE.parents[2]
SEQ = REV / "data/sequences"
OUT = HERE.parent / "results"; OUT.mkdir(parents=True, exist_ok=True)
WORK = HERE.parent / "work"; WORK.mkdir(exist_ok=True)
CD_FA, DM_FA, BBH = SEQ / "MASTER_CD_UNIPROT_197152.fasta", SEQ / "MASTER_CD_UNIPROT_197152_MASTER_DROME_PROTEOME.fasta", SEQ / "MASTER_vs_DROME.BBH"
MATRIX = REV / "analysis/differential_expression/results/02_INTEGRATED_GENE_MATRIX.tsv"

# pathway -> (core components, transcriptional targets / readouts)
PATHWAYS = {
    "JNK": ("hep bsk Tak1 slpr msn Jra kay egr grnd wgn", "puc Mmp1 Ilp8 Atf3"),
    "JAK/STAT": ("dome hop Stat92E upd1 upd2 upd3", "Socs36E Socs44A Socs16D Ptp61F"),
    "Wnt/Wingless": ("wg Wnt2 Wnt4 Wnt5 Wnt6 Wnt10 wntD fz fz2 fz4 arr dsh arm pan sgg Axn Apc", "nkd fz3"),
    "Hedgehog": ("hh smo ci cos fu Su(fu) disp", "ptc"),
    "Dpp/BMP/TGF-beta": ("dpp gbb scw tkv sax put babo Mad Med Smox Actbeta daw myo", "brk Dad"),
    "Notch": ("N Dl Ser Su(H) mam neur kuz Psn H", "E(spl)m3-HLH E(spl)mbeta-HLH E(spl)m8-HLH E(spl)mgamma-HLH E(spl)mdelta-HLH"),
    "EGFR/Ras/MAPK": ("Egfr spi vn Krn Ras85D drk Sos Raf Dsor1 rl pnt aop Pvr Pvf1", "aos sty"),
    "Hippo/Yorkie": ("hpo sav wts mats yki sd fj ft ds Mer kibra", "ex Diap1 Myc"),
    "Insulin/TOR": ("InR chico Pi3K92E Akt foxo Tor Lnk Ilp2 S6k Pten Tsc1 gig", "Thor ImpL2"),
    "Ecdysone / Dilp8 checkpoint": ("EcR usp phm dib sad shd spo Lgr3", "br Eip74EF Eip75B Hr3 ftz-f1"),
    "FGF": ("bnl btl ths pyr htl stumps", ""),
    "Toll/Imd immunity": ("Tl spz Myd88 pll tub cact dl Dif PGRP-LC PGRP-SA imd Rel", "Drs DptA AttA Mtk Def CecA1"),
    "ROS / oxidative stress": ("Duox Nox cnc Keap1", "Cat Sod1 Sod2 GstD1"),
}
ROLE = {}
for pw, (core, tgt) in PATHWAYS.items():
    for s in core.split():
        ROLE.setdefault(s, []).append((pw, "component"))
    for s in tgt.split():
        ROLE.setdefault(s, []).append((pw, "target"))

def run(cmd):
    subprocess.run(cmd, check=True)

# ---- Drosophila sequences: id -> symbol ----
# NB: the 'MASTER_DROME_PROTEOME' file also contains the C. dipterum proteins; only *_DROME entries are used.
dm_sym, seqs, cur = {}, {}, None
for line in open(DM_FA):
    if line.startswith(">"):
        p = line[1:].split(None, 1); cur = p[0] if "_DROME" in p[0] else None
        if cur:
            dm_sym[cur] = p[1].strip() if len(p) > 1 else ""; seqs[cur] = []
    elif cur:
        seqs[cur].append(line)
DM_ONLY = WORK / "drome_only.fasta"
if not DM_ONLY.exists():
    with open(DM_ONLY, "w") as f:
        for pid in dm_sym:
            f.write(f">{pid}\n{''.join(seqs[pid])}")
for pid in list(dm_sym):                        # BLAST may report 'ACC|NAME_DROME', 'NAME_DROME' or 'ACC'
    for alias in pid.split("|"):
        dm_sym.setdefault(alias, dm_sym[pid])
query = WORK / "pathway_drome_queries.fasta"
with open(query, "w") as f:
    for pid, sym in dm_sym.items():
        if sym in ROLE and "|" in pid:
            f.write(f">{pid}\n{''.join(seqs[pid])}")
missing = sorted(set(ROLE) - set(dm_sym.values()))
print("pathway genes:", len(ROLE), "| missing from the Drosophila proteome:", missing or "none")

# ---- step 1 and 2 BLASTP ----
for fa, db in ((CD_FA, WORK / "cdip"), (DM_ONLY, WORK / "drome_only")):
    if not Path(str(db) + ".pin").exists() and not Path(str(db) + ".00.pin").exists():
        run(["makeblastdb", "-in", str(fa), "-dbtype", "prot", "-out", str(db)])
fmt = "6 qseqid sseqid evalue bitscore pident qcovs"
s1 = WORK / "step1_drome_vs_cdip.tsv"
if not s1.exists():
    run(["blastp", "-query", str(query), "-db", str(WORK / "cdip"), "-evalue", "1e-5", "-max_target_seqs", "100", "-num_threads", "8",
         "-outfmt", fmt, "-out", str(s1)])
h1 = pd.read_csv(s1, sep="\t", header=None, names="q s evalue bits pident qcov".split())
cand = sorted(set(h1.s))
cd_seq, cur = {}, None
for line in open(CD_FA):
    if line.startswith(">"):
        cur = line[1:].split()[0]; cd_seq[cur] = [line]
    else:
        cd_seq[cur].append(line)
cq = WORK / "candidates_cdip.fasta"
with open(cq, "w") as f:
    for c in cand:
        f.write("".join(cd_seq[c]))
s2 = WORK / "step2_cdip_vs_drome_only.tsv"
if not s2.exists():
    run(["blastp", "-query", str(cq), "-db", str(WORK / "drome_only"), "-evalue", "1e-5", "-max_target_seqs", "5", "-num_threads", "8",
         "-outfmt", fmt, "-out", str(s2)])
h2 = pd.read_csv(s2, sep="\t", header=None, names="q s evalue bits pident qcov".split())
best = h2.sort_values(["q", "bits"], ascending=[True, False]).drop_duplicates("q")
best["dm_symbol"] = best.s.map(dm_sym)
best = best[best.dm_symbol.isin(ROLE)]

# C. dipterum protein -> CD gene
gene_of = {}
for c in cd_seq:
    m = re.search(r"GN=CLODIP_2_(CD\d+)", cd_seq[c][0])
    gene_of[c] = m.group(1) if m else None
best["gene"] = best.q.map(gene_of)
best = best.dropna(subset=["gene"]).sort_values("bits", ascending=False).drop_duplicates(["gene", "dm_symbol"])
bbh = pd.read_csv(BBH, sep="\t")
acc = lambda x: [p for p in str(x).split("|") if p not in ("tr", "sp")][0]          # 'tr|A0A8S1|X_9INSE' -> 'A0A8S1'
dm_acc_sym = {acc(k): v for k, v in dm_sym.items() if "|" in k}
bbh_pairs = {(acc(q), dm_acc_sym.get(acc(t), "")) for q, t in zip(bbh["#Query"], bbh["Target"])}
best["BBH"] = [(acc(q), s) in bbh_pairs for q, s in zip(best.q, best.dm_symbol)]

# ---- DE status ----
M = pd.read_csv(MATRIX, sep="\t", low_memory=False).set_index("gene")
STAGES = {"S1 (6 hpa)": "stage_0_regeneration_vs_control", "S2 (48-72 hpa)": "stage_1_regeneration_vs_control", "S3 (7 dpa)": "stage_2_regeneration_vs_control"}
TEMP = {"S1->S2 regen": "time_0_1_regeneration", "S2->S3 regen": "time_1_2_regeneration"}
INTER = {"S1->S2 interaction": "time_0_1_interactions", "S2->S3 interaction": "time_1_2_interactions"}
rows = []
for _, b in best.iterrows():
    for pw, role in ROLE[b.dm_symbol]:
        r = dict(pathway=pw, role=role, drosophila_gene=b.dm_symbol, gene=b.gene, cdip_protein=b.q, evalue=b.evalue, pident=b.pident,
                 qcov=b.qcov, BBH=b.BBH, tested=b.gene in M.index)
        if r["tested"]:
            g = M.loc[b.gene]
            r["baseMean"] = round(g["stage_0_regeneration_vs_control_baseMean"], 1)
            for lab, c in {**STAGES, **TEMP, **INTER}.items():
                r[f"{lab} log2FC"] = round(g[f"{c}_log2FoldChange"], 2); r[f"{lab} padj"] = g[f"{c}_padj"]
            calls = [f"{lab} {'up' if g[c + '_log2FoldChange'] > 0 else 'down'}" for lab, c in STAGES.items()
                     if g[c + "_padj"] < 0.05 and abs(g[c + "_log2FoldChange"]) >= 1]
            calls += [f"{lab} {'up' if g[c + '_log2FoldChange'] > 0 else 'down'}" for lab, c in {**TEMP, **INTER}.items() if g[c + "_padj"] < 0.05]
            r["DE_calls"] = "; ".join(calls)
        rows.append(r)
T = pd.DataFrame(rows).sort_values(["pathway", "role", "drosophila_gene", "evalue"])
T.to_csv(OUT / "PATHWAY_GENES_DE.tsv", sep="\t", index=False)

summ = []
for pw, (core, tgt) in PATHWAYS.items():
    t = T[T.pathway == pw]
    tested = t[t.tested]
    stage_de = tested[tested.DE_calls.str.contains(r"S\d \(", regex=True, na=False)]
    any_de = tested[tested.DE_calls.fillna("") != ""]
    summ.append(dict(pathway=pw, drosophila_genes=len((core + " " + tgt).split()), drosophila_genes_found=t.drosophila_gene.nunique(),
                     cdip_genes=t.gene.nunique(), cdip_genes_tested=tested.gene.nunique(),
                     stage_DE_genes="; ".join(f"{r.drosophila_gene}({r.gene}: {r.DE_calls.split('; ')[0]})" for r in stage_de.itertuples()),
                     any_DE_genes="; ".join(sorted({f"{r.drosophila_gene}[{r.role[0]}]: {r.DE_calls}" for r in any_de.itertuples()})),
                     not_found=" ".join(sorted(set((core + " " + tgt).split()) - set(t.drosophila_gene)))))
pd.DataFrame(summ).to_csv(OUT / "PATHWAY_SUMMARY.tsv", sep="\t", index=False)
print(pd.DataFrame(summ)[["pathway", "drosophila_genes", "drosophila_genes_found", "cdip_genes", "cdip_genes_tested"]].to_string(index=False))
