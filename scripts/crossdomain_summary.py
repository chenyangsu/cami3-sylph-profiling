#!/usr/bin/env python3
"""Summarise the cross-domain pilot TSVs and compare detected viruses with the toy truth by species taxid.

Usage: crossdomain_summary.py RESULTS_DIR VIRAL_GENOMES_TSV GOLD_PROFILE NODES_DMP MERGED_DMP
"""
import csv, glob, os, re, sys

out, genomes, gold, nodes, merged = sys.argv[1:]
info = {r["assembly_accession"]: r for r in csv.DictReader(open(genomes), delimiter="\t", quoting=csv.QUOTE_NONE)}
parent, rank = {}, {}
for line in open(nodes):
    f = line.split("\t|\t", 3)
    parent[f[0]], rank[f[0]] = f[1], f[2]
new = {f[0]: f[1].rstrip("\t|\n") for f in (l.split("\t|\t") for l in open(merged))}


def species(taxid):
    taxid = new.get(taxid, taxid)
    while taxid in parent and rank[taxid] != "species" and taxid != "1":
        taxid = parent[taxid]
    return taxid


truth, names = {}, {}
for line in open(gold):
    f = line.rstrip("\n").split("\t")
    if len(f) > 4 and f[1] == "species" and f[2].startswith("10239|") and float(f[4]) > 0:
        s = species(f[0])
        truth[s] = truth.get(s, 0) + float(f[4])
        names[s] = f[3].split("|")[-1]
in_db = {species(r["taxid"]) for r in info.values()}
total = sum(truth.values())
print(f"truth: {len(truth)} viral species, {total:.2f}% abundance; "
      f"species present in the RefSeq viral list: {len(set(truth) & in_db)} ({sum(v for k, v in truth.items() if k in in_db):.2f}%)")
for path in sorted(glob.glob(out + "/*.tsv")):
    rows = list(csv.DictReader(open(path), delimiter="\t", quoting=csv.QUOTE_NONE))
    kind = {"viral": 0.0, "fungi": 0.0, "gtdb": 0.0}
    count, found = dict.fromkeys(kind, 0), set()
    for r in rows:
        g = r["Genome_file"]
        k = "viral" if "refseq-viral" in g else "gtdb" if "gtdb_genomes" in g else "fungi"
        kind[k] += float(r["Taxonomic_abundance"]); count[k] += 1
        if k == "viral":
            found.add(species(info[re.search(r"GCF_\d+\.\d+", g).group()]["taxid"]))
    line = f"{os.path.basename(path)}: " + ", ".join(f"{k} {count[k]} ({kind[k]:.2f}%)" for k in kind)
    if found:
        hit = found & set(truth)
        line += (f"; viral species {len(found)}, in truth {len(hit)}, not in truth {len(found - hit)}, "
                 f"truth viral abundance covered {100 * sum(truth[s] for s in hit) / total:.1f}%")
    print(line)
print("largest true viral species:", [(names[k], round(v, 2), "in db" if k in in_db else "NOT in db") for k, v in sorted(truth.items(), key=lambda i: -i[1])[:12]])
