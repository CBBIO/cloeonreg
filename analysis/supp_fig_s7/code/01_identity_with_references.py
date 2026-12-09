"""Supplementary Fig. 7B with reference proteins (Fer's comment #32, 5 Dec 2026).
Global pairwise amino-acid identity (same settings as cloeon_codex .../07_pairwise_family_sequences_offline.py: Biopython PairwiseAligner, global,
match 2, mismatch -1, gap open -8, extend -1; identity = identical / aligned residues) among:
  - the nine GO-driving group-16172 (Yellow/MRJP-like) proteins (CLODIP2 representative proteins);
  - C. dipterum yellow-h-like CD10516 (canonical yellow, different SwiftOrtho group; Fig. 5);
  - the 14 D. melanogaster yellow-family proteins (one protein per gene, from the D. melanogaster proteome used in this study);
  - the nine reviewed Apis mellifera major royal jelly proteins MRJP1-9 (UniProt, retrieved on the date in data/).
Usage: python3 01_identity_with_references.py  -> results/identity_matrix_33.tsv, results/pairwise_alignments_33.tsv
"""
import csv, re
from itertools import combinations
from pathlib import Path
from Bio import SeqIO
from Bio.Align import PairwiseAligner
HERE = Path(__file__).resolve().parents[1]; REV = HERE.parents[1]
NINE = ["CD04199", "CD04200", "CD09117", "CD09814", "CD12383", "CD13311", "CD13313", "CD13390", "CD13420"]
DMEL = {"P09957": "Dm yellow", "Q9VJI5": "Dm yellow-b", "Q9VJQ3": "Dm yellow-c", "Q9W1R1": "Dm yellow-d", "Q9W1R0": "Dm yellow-d2", "Q9VFV1": "Dm yellow-e",
        "Q9VFV2": "Dm yellow-e2", "Q9VFV3": "Dm yellow-e3", "Q9VG09": "Dm yellow-f", "Q9VG08": "Dm yellow-f2", "Q9W029": "Dm yellow-g", "Q9W028": "Dm yellow-g2",
        "Q9V4C0": "Dm yellow-h", "Q9VUP8": "Dm yellow-k"}
seq = {}
for r in SeqIO.parse(HERE / "data/CLODIP2_group_16172_representative_proteins.faa", "fasta"):
    if r.id in NINE: seq[r.id] = str(r.seq).rstrip("*")
cd10516 = [str(r.seq) for r in SeqIO.parse(REV / "data/sequences/MASTER_CD_UNIPROT_197152.fasta", "fasta") if "GN=CLODIP_2_CD10516 " in r.description + " "]
seq["CD10516 (yellow-h-like)"] = max(cd10516, key=len)
for r in SeqIO.parse(REV / "data/sequences/MASTER_CD_UNIPROT_197152_MASTER_DROME_PROTEOME.fasta", "fasta"):
    acc = r.id.split("|")[0]
    if acc in DMEL and "-" not in acc: seq[DMEL[acc]] = str(r.seq)
for r in SeqIO.parse(HERE / "data/apis_mrjp1-9_uniprot.fasta", "fasta"):
    g = re.search(r"GN=(\S+)", r.description).group(1).upper().replace("MRJP", "MRJP")
    seq[f"Am {g}"] = str(r.seq)
order = NINE + ["CD10516 (yellow-h-like)"] + [DMEL[a] for a in DMEL] + sorted([k for k in seq if k.startswith("Am ")], key=lambda s: int(re.sub(r"\D", "", s)))
assert set(order) == set(seq) and len(order) == 33, (len(seq), set(order) ^ set(seq))
al = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-8, extend_gap_score=-1)
pair = {}; rows = []
for a, b in combinations(order, 2):
    ba, bb = al.align(seq[a], seq[b])[0].aligned
    n = sum(e - s for s, e in ba); ident = sum(sum(x == y for x, y in zip(seq[a][sa:ea], seq[b][sb:eb])) for (sa, ea), (sb, eb) in zip(ba, bb))
    pair[frozenset((a, b))] = 100 * ident / n
    rows.append(dict(a=a, b=b, len_a=len(seq[a]), len_b=len(seq[b]), aligned=n, identical=ident, identity_pct=round(100 * ident / n, 1),
                     coverage_a=round(n / len(seq[a]), 3), coverage_b=round(n / len(seq[b]), 3)))
out = HERE / "results"
with open(out / "pairwise_alignments_33.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(rows)
with open(out / "identity_matrix_33.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["protein", *order])
    for a in order: w.writerow([a, *("100.0" if a == b else f"{pair[frozenset((a, b))]:.1f}" for b in order)])
# check: the nine-protein block must reproduce the published matrix
old = {r["gene"]: r for r in csv.DictReader(open(Path(__file__).resolve().parents[1] / "data/upstream_tables/03_YELLOW_G2_PAIRWISE_IDENTITY_MATRIX.tsv"), delimiter="\t")}
dev = max(abs(float(old[a][b]) - (100 if a == b else pair[frozenset((a, b))])) for a in NINE for b in NINE)
print(f"max deviation from the published 9x9 matrix: {dev:.2f} points")
for a in NINE + ["CD10516 (yellow-h-like)"]:
    best = sorted(((pair[frozenset((a, b))], b) for b in order[10:]), reverse=True)[:3]
    print(f"{a:24} best references: " + ", ".join(f"{b} {v:.0f}%" for v, b in best))
