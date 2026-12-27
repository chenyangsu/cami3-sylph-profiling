#!/usr/bin/env python3
"""Filter viral rows of a sylph profile TSV, to test three ways of handling a species with several genome rows.

Rules, applied to viral rows only (a genome listed in db/refseq-viral/genomes.tsv):
  A  within one sample, keep only the highest-ANI row of a species taxid, instead of summing every row
  B  drop a row whose reassigned k-mers outnumber the k-mers it still contains
  C  B first, then A
Non-viral rows are passed through untouched. Nothing is renormalised, so the kept total can fall below 100.
"""
import argparse, csv, re, sys, collections

ACC = re.compile(r"GC[AF]_\d+\.\d+")

def viral_species(path):
    out = {}
    with open(path) as h:
        for i, line in enumerate(h):
            if i == 0: continue
            f = line.rstrip("\n").split("\t")
            out[f[0]] = f[2]
    return out

def contained(row):
    return int(row["Containment_ind"].split("/")[0])

def main():
    p = argparse.ArgumentParser()
    p.add_argument("sylph_tsv"); p.add_argument("viral_tsv"); p.add_argument("rule", choices=["none","A","B","C"])
    p.add_argument("out")
    a = p.parse_args()
    vsp = viral_species(a.viral_tsv)
    with open(a.sylph_tsv) as h:
        rd = csv.DictReader(h, delimiter="\t"); rows = list(rd); fields = rd.fieldnames
    kept, dropped = [], collections.Counter()
    # split viral / other
    tagged = []
    for r in rows:
        m = ACC.search(r["Genome_file"]); acc = m.group() if m else None
        tagged.append((r, vsp.get(acc)))
    if a.rule in ("B", "C"):
        out = []
        for r, sp in tagged:
            if sp is not None and int(r["kmers_reassigned"]) > contained(r):
                dropped["B"] += 1; continue
            out.append((r, sp))
        tagged = out
    if a.rule in ("A", "C"):
        best = {}
        for r, sp in tagged:
            if sp is None: continue
            key = (r["Sample_file"], sp)
            cur = best.get(key)
            if cur is None or float(r["Adjusted_ANI"]) > float(cur["Adjusted_ANI"]):
                best[key] = r
        out = []
        for r, sp in tagged:
            if sp is None: out.append((r, sp)); continue
            if best[(r["Sample_file"], sp)] is r: out.append((r, sp))
            else: dropped["A"] += 1
        tagged = out
    with open(a.out, "w", newline="") as o:
        w = csv.DictWriter(o, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r, _ in tagged: w.writerow(r)
    print(f"{a.rule}: {len(rows)} rows in, {len(tagged)} out, dropped {dict(dropped)}", file=sys.stderr)

main()
