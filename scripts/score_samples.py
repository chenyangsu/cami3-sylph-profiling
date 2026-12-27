#!/usr/bin/env python3
"""Per-sample species-level scores, and the mean over the 5 toy individuals (sample pairs).

Usage: score_samples.py GOLD_FOLDER LABEL=PROFILE [LABEL=PROFILE ...]
Prints one row per sample and per individual, then applies the adoption rule against the first label.
"""
import collections
import glob
import re
import sys

PAIRS = [(0, 1), (2, 7), (3, 5), (4, 8), (6, 19), (9, 12), (10, 15), (11, 13), (14, 16), (17, 18)]


def read(path, species_only=True):
    out, current = {}, None
    for line in open(path, encoding="utf-8"):
        if line.startswith("@SampleID:"):
            current = out.setdefault(int(re.search(r"(\d+)\s*$", line).group(1)), {})
        f = line.rstrip("\n").split("\t")
        if current is not None and len(f) >= 5 and f[1] == "species" and float(f[4]) > 0:
            current[f[0]] = float(f[4])
    return out


gold = {}
for path in glob.glob(f"{sys.argv[1]}/**/taxonomic_profile_*.txt", recursive=True):
    gold.update(read(path))

scores = {}
for pair in sys.argv[2:]:
    label, _, path = pair.partition("=")
    p = read(path)
    scores[label] = {n: (2 * len(set(p[n]) & set(gold[n])) / (len(p[n]) + len(gold[n])),
                        sum(abs(p[n].get(t, 0) - gold[n].get(t, 0)) for t in set(p[n]) | set(gold[n])) / 100)
                     for n in p if n in gold}
labels = list(scores)
samples = sorted(set.intersection(*(set(s) for s in scores.values())))
print("sample  " + "  ".join(f"{l:>18}" for l in labels))
for n in samples:
    print(f"{n:<8}" + "  ".join(f"F1 {scores[l][n][0]:.3f} L1 {scores[l][n][1]:.3f}" for l in labels))
print()
wins = collections.Counter()
for a, b in PAIRS:
    if a in samples and b in samples:
        means = {l: [sum(scores[l][n][i] for n in (a, b)) / 2 for i in (0, 1)] for l in labels}
        print(f"individual {a},{b}  " + "  ".join(f"F1 {means[l][0]:.3f} L1 {means[l][1]:.3f}" for l in labels))
        for l in labels[1:]:
            better = means[l][0] > means[labels[0]][0] + 1e-9 or means[l][1] < means[labels[0]][1] - 1e-9
            worse = means[l][0] < means[labels[0]][0] - 0.005 or means[l][1] > means[labels[0]][1] + 0.005
            wins[l] += better and not worse
print()
for l in labels:
    m = [sum(scores[l][n][i] for n in samples) / len(samples) for i in (0, 1)]
    print(f"{l:>20}: mean F1 {m[0]:.4f} L1 {m[1]:.4f}" + (f", better in {wins[l]} of {len(samples) // 2} individuals" if l != labels[0] else " (reference)"))
