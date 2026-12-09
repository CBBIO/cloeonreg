"""Compare pruned vs unpruned GO-enrichment result tables cell by cell (all columns: GO.ID, Term, Annotated, Significant, Expected,
weight01_fisher, padj, significant_genes) and file checksums. Usage: python3 compare_go_results.py <unpruned dir> <pruned dir> <ONT>"""
import sys, hashlib, glob, os, csv
a_dir, b_dir, ont = sys.argv[1:4]
same = diff = 0; rows = []
for b in sorted(glob.glob(os.path.join(b_dir, f'*_{ont}.tsv'))):
    n = os.path.basename(b); a = os.path.join(a_dir, n)
    if not os.path.exists(a): rows.append((n, 'missing in unpruned')); continue
    ha = hashlib.md5(open(a, 'rb').read()).hexdigest(); hb = hashlib.md5(open(b, 'rb').read()).hexdigest()
    if ha == hb: same += 1; rows.append((n, 'identical (md5)')); continue
    A = list(csv.reader(open(a), delimiter='\t')); B = list(csv.reader(open(b), delimiter='\t'))
    cells = sum(x != y for ra, rb in zip(A, B) for x, y in zip(ra, rb)) + abs(len(A) - len(B))
    diff += 1; rows.append((n, f'DIFFERS: {cells} cells, rows {len(A)} vs {len(B)}'))
for r in rows: print(f'  {r[0]:45s} {r[1]}')
print(f'{ont}: {same} identical, {diff} different, of {len(rows)} files')
