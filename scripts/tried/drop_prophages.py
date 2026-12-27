#!/usr/bin/env python3
"""Remove integrated prophages from a sylph profile: a virus that sits inside a detected host genome is part of the host.

CAMI counts an integrated prophage as part of its host, not as a separate taxon (CAMI FAQ).
A virus is dropped from a sample when a host genome containing at least --contain of the virus's k-mers belongs to a
GTDB cluster that sylph reports in that sample. No truth is used. What is left is rescaled to 100% per sample.
Usage: drop_prophages.py STAGE1_TSV VIRUS_IN_HOST_TSV HOSTS_TSV OUT.tsv [--contain 0.9]
"""
import argparse
import collections
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sylph_to_cami_ncbi import ACCESSION

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("stage1"); parser.add_argument("virus_in_host"); parser.add_argument("hosts"); parser.add_argument("out")
parser.add_argument("--contain", type=float, default=0.9)
args = parser.parse_args()

cluster_of_host = {row[0]: row[1] for row in csv.reader(open(args.hosts), delimiter="\t")}
inside = collections.defaultdict(set)
for row in csv.DictReader(open(args.virus_in_host), delimiter="\t", quoting=csv.QUOTE_NONE):
    hit, total = (int(x) for x in row["Containment_ind"].split("/"))
    if total and hit / total >= args.contain:
        virus = ACCESSION.search(os.path.basename(row["Genome_file"])).group()
        inside[virus].add(cluster_of_host[row["Sample_file"]])

rows = list(csv.reader(open(args.stage1), delimiter="\t"))
header, rows = rows[0], rows[1:]
clusters = collections.defaultdict(set)
for row in rows:
    if "gtdb_genomes" in row[1]:
        clusters[row[0]].add(ACCESSION.search(row[1]).group())

kept, dropped, total = [], collections.Counter(), collections.Counter()
for row in rows:
    accession = ACCESSION.search(row[1])
    hosts = inside.get(accession.group()) if accession and "refseq-viral" in row[1] else None
    if hosts and hosts & clusters[row[0]]:
        dropped[row[0]] += 1
        continue
    kept.append(row)
    total[row[0]] += float(row[2])

with open(args.out, "w") as out:
    out.write("\t".join(header) + "\n")
    for row in kept:
        row[2] = f"{100 * float(row[2]) / total[row[0]]:.6f}"
        out.write("\t".join(row) + "\n")
print(f"{sum(dropped.values())} viral rows dropped as prophages over {len(dropped)} samples "
      f"({len(inside)} viruses are inside some host genome)", file=sys.stderr)
