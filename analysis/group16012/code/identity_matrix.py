"""Pairwise global amino-acid identity among Methuselah-like receptors (Supplementary Fig. 10D), same settings as the Yellow/MRJP analysis
(Biopython PairwiseAligner, global; match 2, mismatch -1, gap open -8, extend -1; identity = identical / aligned residue pairs).
Proteins: C. dipterum group 16012 (CD05949, CD12318: CLODIP2 longest isoforms; CD06903: Mth-like protein of the chromosome-level assembly,
XP_065341151.1, because the CLODIP2 model is fused with a neighbouring CENP-S-like gene; additional copy LOC135945372, XP_065349078.1);
three group-7843 representatives (CD00224, CD10666, CD09182; CLODIP2 longest isoforms); D. melanogaster Mth and Mthl10;
the five Neocloeon triangulifer Mth-like proteins closest to group 16012 (RefSeq; results/remote_refseq_insecta.tsv).
Usage: python3 identity_matrix.py -> results/identity_matrix.tsv"""
import gzip, re
from itertools import combinations
import os
from pathlib import Path
from Bio import SeqIO
from Bio.Align import PairwiseAligner
H = Path(__file__).resolve().parents[1]; R = H.parents[1]
REF = Path(os.environ.get("CLOEON_REF_DIR", str(Path(__file__).resolve().parents[3] / "data/reference"))) / "GCF_949628265.1_ieCloDipt1.1_protein.faa.gz"
seq = {}
def longest(gene):
    s = [str(r.seq) for r in SeqIO.parse(R / "data/sequences/MASTER_CD_UNIPROT_197152.fasta", "fasta") if f"GN=CLODIP_2_{gene} " in r.description + " "]
    return max(s, key=len)
for g in ("CD05949", "CD12318"): seq[f"Cd {g} (16012)"] = longest(g)
gcf = {r.id: str(r.seq) for r in SeqIO.parse(gzip.open(REF, "rt"), "fasta") if r.id in ("XP_065341151.1", "XP_065349078.1")}
seq["Cd CD06903 (16012)"] = gcf["XP_065341151.1"]; seq["Cd LOC135945372 (16012, extra)"] = gcf["XP_065349078.1"]
for g in ("CD00224", "CD10666", "CD09182"): seq[f"Cd {g} (7843)"] = longest(g)
for r in SeqIO.parse(R / "data/sequences/MASTER_CD_UNIPROT_197152_MASTER_DROME_PROTEOME.fasta", "fasta"):
    if r.id == "O97148|MTH_DROME": seq["Dm Mth"] = str(r.seq)
    if r.id == "Q9W0R5|MTH10_DROME": seq["Dm Mthl10"] = str(r.seq)
for r in SeqIO.parse(H / "data/neocloeon_mth_like.faa", "fasta"): seq[f"Nt {r.id.split('.')[0]}"] = str(r.seq)
order = list(seq); assert len(order) == 14, order
al = PairwiseAligner(); al.mode = "global"; al.match_score = 2; al.mismatch_score = -1; al.open_gap_score = -8; al.extend_gap_score = -1
def ident(a, b):
    aln = al.align(a, b)[0]; same = pairs = 0
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        for i, j in zip(range(s1, e1), range(s2, e2)): pairs += 1; same += a[i] == b[j]
    return 100 * same / pairs
M = {(x, x): 100.0 for x in order}
for x, y in combinations(order, 2): M[(x, y)] = M[(y, x)] = ident(seq[x], seq[y])
with open(H / "results/identity_matrix.tsv", "w") as f:
    f.write("protein\tlength\t" + "\t".join(order) + "\n")
    for x in order: f.write(f"{x}\t{len(seq[x])}\t" + "\t".join(f"{M[(x, y)]:.1f}" for y in order) + "\n")
print("written", len(order))
