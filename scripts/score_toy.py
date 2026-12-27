#!/usr/bin/env python3
"""Score profiles against the toy gold standards, per rank, averaged over samples. A quick look; OPAL is the reference.

Usage: score_toy.py GOLD_FOLDER PROFILE [PROFILE ...]      gold files are named taxonomic_profile_N.txt
Metrics are computed on taxa with a percentage above 0, with no filtering and no renormalisation.
Also splits species by group (bacteria/archaea, eukaryotes, viruses), which the CAMI site does not show.
"""
import collections
import glob
import os
import re
import sys

RANKS = ["cellular root", "acellular root", "domain", "realm", "kingdom", "phylum", "class", "order", "family",
         "genus", "species"]
GROUPS = {"131567|2|": "bacteria", "131567|2157|": "archaea", "131567|2759|": "eukaryotes", "10239|": "viruses"}


def read(path):
    samples, current, number = {}, None, None
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith("@SampleID:"):
            number = int(re.search(r"(\d+)$", line).group(1))
            current = samples[number] = collections.defaultdict(dict)
        elif line and line[0] not in "#@":
            taxid, rank, taxpath, _, value = line.split("\t")[:5]
            if float(value) > 0:
                current[rank][taxid] = float(value)
                if rank == "species":
                    group = next((g for p, g in GROUPS.items() if taxpath.startswith(p)), "other entries")
                    current[f"species: {group}"][taxid] = float(value)
    return samples


def metrics(gold, pred):
    tp = len(gold.keys() & pred.keys())
    recall, purity = tp / len(gold) if gold else float("nan"), tp / len(pred) if pred else 0.0
    f1 = 2 * tp / (len(gold) + len(pred)) if gold or pred else float("nan")
    l1 = sum(abs(gold.get(t, 0) - pred.get(t, 0)) for t in gold.keys() | pred.keys()) / 100
    total = sum(gold.values()) + sum(pred.values())
    return recall, purity, f1, l1, l1 * 100 / total if total else float("nan"), len(gold), len(pred), sum(pred.values())


def main():
    gold = {}
    for path in glob.glob(os.path.join(sys.argv[1], "**", "taxonomic_profile_*.txt"), recursive=True):
        gold.update(read(path))
    for path in sys.argv[2:]:
        profile = read(path)
        shared = sorted(gold.keys() & profile.keys())
        print(f"\n{path}: {len(shared)} samples\n{'rank':24}{'compl.':>8}{'purity':>8}{'F1':>8}{'L1':>8}{'B-C':>8}"
              f"{'gold n':>8}{'pred n':>8}{'pred %':>8}")
        for rank in RANKS + [f"species: {g}" for g in ("bacteria", "archaea", "eukaryotes", "viruses")]:
            rows = [metrics(gold[s].get(rank, {}), profile[s].get(rank, {})) for s in shared if gold[s].get(rank)]
            if rows:
                means = [sum(c) / len(rows) for c in zip(*rows)]
                print(f"{rank:24}" + "".join(f"{m:8.3f}" for m in means[:5]) + "".join(f"{m:8.1f}" for m in means[5:]))


if __name__ == "__main__":
    main()
