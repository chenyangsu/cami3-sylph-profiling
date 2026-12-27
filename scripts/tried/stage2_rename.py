#!/usr/bin/env python3
"""Stage 2, step 2: let the best-matching RefSeq genome choose the NCBI species of each detected GTDB cluster.

The cluster keeps all of its stage 1 abundance; only the name changes. Every rank below the chosen genome's species
follows from that genome's own NCBI lineage, so no truth is used.
Usage: stage2_rename.py STAGE1_TSV QUERY_TSV CANDIDATES_TSV OUT.tsv [--min-ani 95] [--exclude FILE]
--exclude leaves out candidate genome files (one name per line), for the withheld-source test.
"""
import argparse
import collections
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sylph_to_cami_ncbi import ACCESSION

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("stage1"); parser.add_argument("query"); parser.add_argument("candidates"); parser.add_argument("out")
parser.add_argument("--min-ani", type=float, default=95.0)
parser.add_argument("--exclude")
parser.add_argument("--margin", type=float, default=0.0,
                    help="keep the GTDB-map name unless the best genome beats every other NCBI species by this much ANI")
parser.add_argument("--min-cov", type=float, default=0.0, help="ignore candidates below this effective coverage")
args = parser.parse_args()

excluded = set(open(args.exclude).read().split()) if args.exclude else set()
cluster_of, species_of = {}, {}
for row in csv.reader(open(args.candidates), delimiter="\t"):
    accession, _, species, representative = row[:4]
    cluster_of[accession] = representative
    species_of[accession] = species

best, runners = {}, {}
for row in csv.DictReader(open(args.query), delimiter="\t", quoting=csv.QUOTE_NONE):
    name = os.path.basename(row["Genome_file"])
    accession = ACCESSION.search(name)
    if not accession or name in excluded:
        continue
    accession = accession.group()
    if accession not in cluster_of or float(row["Adjusted_ANI"]) < args.min_ani or float(row["Eff_cov"]) < args.min_cov:
        continue
    key = (row["Sample_file"], cluster_of[accession])
    score = (float(row["Adjusted_ANI"]), float(row["Eff_cov"]), accession)
    runners.setdefault(key, []).append((score, species_of[accession]))
    if key not in best or score > best[key][0]:
        best[key] = (score, accession, name)

for key, scores in runners.items():
    winner = best[key]
    rival = max((s[0] for s in scores if s[1] != species_of[winner[1]]), default=(-1.0,))
    if winner[0][0] - rival[0] < args.margin:
        del best[key]

changed, kept, counts = 0, 0, collections.Counter()
with open(args.stage1) as handle, open(args.out, "w") as out:
    reader = csv.reader(handle, delimiter="\t")
    out.write("\t".join(next(reader)) + "\n")
    for row in reader:
        if "gtdb_genomes" in row[1]:
            pick = best.get((row[0], ACCESSION.search(row[1]).group()))
            if pick:
                row[1] = f"db/stage2/genomes/{pick[2]}"
                changed += 1
                counts[pick[1]] += 1
            else:
                kept += 1
        out.write("\t".join(row) + "\n")
print(f"{changed} cluster rows renamed by a RefSeq genome, {kept} kept their GTDB-map name, "
      f"{len(counts)} distinct genomes chosen", file=sys.stderr)
