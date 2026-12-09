"""Gene-ID resolution of the gene-level GO prediction files (fix of 4 Dec 2026).

Two problems in data/predictions/ (all methods):
  (a) rows keyed by a gene symbol (e.g. "Adk3") instead of the CD identifier (CLODIP_2_CD15843). Scripts that keep rows matching CD\\d+ drop them;
  (b) a UniProt entry may list several genes encoding the identical protein (e.g. histone H4: CD02430, CD06451, CD06461, ...). The homology-based
      files carry the protein's GO only under the first gene of the entry (as in the FASTA GN= field), so the other genes look unannotated.
Rule applied to every file: each key is mapped to its UniProt entry or entries (by symbol or by the first gene), and the GO terms are given to every CD gene
listed in those entries (union with the gene's own terms). Source of the gene lists: UniProt entries of the C. dipterum proteome
(data/uniprot_current_2026-12-03/entries.tsv, "Gene Names").
Aggregated files: the HO_NOTDUP files are resolved the same way. The AGG (homology-first) files are rebuilt as: resolved HO terms if the gene has any,
otherwise its resolved AGG terms (models).
Output: data/predictions_resolved/<same relative paths> (CLODIP_2_CD keys, same separators) + RESOLUTION_LOG.tsv.
Usage: python3 resolve_prediction_ids.py
"""
import csv, re, shutil
from pathlib import Path
REV = Path(__file__).resolve().parents[2]
SRC = REV / "data/predictions"; OUT = REV / "data/predictions_resolved"
CD = re.compile(r"CLODIP_2_(CD\d+)")

entries = list(csv.DictReader(open(REV / "data/uniprot_current_2026-12-03/entries.tsv"), delimiter="\t"))
by_first, by_symbol = {}, {}
for e in entries:
    names = e["Gene Names"].split()
    cds = [CD.match(n).group(1) for n in names if CD.match(n)]
    if not cds:
        continue
    by_first.setdefault(cds[0], set()).update(cds)
    for n in names:
        if not CD.match(n):
            by_symbol.setdefault(n, set()).update(cds)

def targets(key):
    m = re.search(r"CD\d+", key)
    if m:
        g = m.group()
        return {g} | by_first.get(g, set())
    return set(by_symbol.get(key, ()))

def read(path):
    rows = {}; sep = None
    for line in open(path):
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 2 or not parts[1].startswith("GO:"):
            continue
        sep = sep or ("|" if "|" in parts[1] else ",")
        rows[parts[0]] = [g for g in re.split(r"[|,]", parts[1]) if g.startswith("GO:")]
    return rows, sep or "|"

def resolve(rows):   # {key: [GO]} -> ({CD: [GO]}, unresolved keys)
    out = {}; unresolved = []
    for k, gos in rows.items():
        t = targets(k)
        if not t:
            unresolved.append(k); continue
        for g in t:
            out.setdefault(g, [])
            out[g] += [x for x in gos if x not in out[g]]
    return out, unresolved

def write(path, res, sep):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for g in sorted(res):
            fh.write(f"CLODIP_2_{g}\t{sep.join(res[g])}\n")

def main():
    log = []
    done = {}
    for f in sorted(SRC.rglob("*.csv")):
        rel = f.relative_to(SRC); name = f.name
        if not ("collapsed" in name or "NOTDUP" in name):
            (OUT / rel).parent.mkdir(parents=True, exist_ok=True); shutil.copy2(f, OUT / rel); continue
        rows, sep = read(f)
        if not rows:
            (OUT / rel).parent.mkdir(parents=True, exist_ok=True); shutil.copy2(f, OUT / rel); continue
        res, unres = resolve(rows)
        orig_cd = {re.search(r"CD\d+", k).group() for k in rows if re.search(r"CD\d+", k)}
        done[str(rel)] = (res, sep)
        log.append((str(rel), len(rows), len(orig_cd), len(res), len(res.keys() - orig_cd), len(unres), " ".join(unres[:5])))

    # AGG (homology-first) files: resolved HO terms where the gene has any, otherwise its resolved AGG terms
    for o in ("BP", "MF", "CC"):
        ho, _ = done[f"aggregation_methods/MASTER_CD_UNIPROT_197152_homologybased{o}_NOTDUP.csv"]
        agg_key = f"aggregation_methods/MASTER_CD_UNIPROT_197152_aggregated_based_methods{o}_NOTDUP.csv"
        agg, sep = done[agg_key]
        rebuilt = {g: (ho[g] if g in ho else agg[g]) for g in set(agg) | set(ho)}
        changed = sum(1 for g in rebuilt if g in agg and set(rebuilt[g]) != set(agg[g]))
        done[agg_key] = (rebuilt, sep)
        log.append((agg_key + " [rebuilt homology-first]", "", "", len(rebuilt), "", "", f"{changed} genes switched to HO terms"))

    for rel, (res, sep) in done.items():
        write(OUT / rel, res, sep)
    with open(OUT / "RESOLUTION_LOG.tsv", "w") as fh:
        fh.write("file\trows_in\tgenes_with_CD_key_in\tgenes_out\tgenes_added\tunresolved_keys\tnote\n")
        for r in log: fh.write("\t".join(map(str, r)) + "\n")
    for r in log: print(r)

if __name__ == "__main__":
    main()
