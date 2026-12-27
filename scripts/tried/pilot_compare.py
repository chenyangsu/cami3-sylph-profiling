#!/usr/bin/env python3
"""Rough pilot check: sylph (GTDB names) vs toy gold standard (NCBI names), prokaryotes only, exact name matches.

GTDB and NCBI names differ for many taxa, so unmatched names here are not all errors.
Usage: pilot_compare.py PROFILE GOLD
"""
import re
import sys

import numpy as np


def rows(path):
    return [l.rstrip("\n").split("\t") for l in open(path) if l.strip() and l[0] not in "#@"]


strip = lambda n: re.sub(r"_[A-Z]+\b", "", n)
for rank in ("genus", "species"):
    gold, pred = {}, {}
    for r in rows(sys.argv[2]):
        if r[1] == rank and re.match(r"131567\|(2|2157)\|", r[2]) and float(r[4]) > 0:
            n = r[3].split("|")[-1]
            gold[n] = gold.get(n, 0) + float(r[4])
    for r in rows(sys.argv[1]):
        if r[1] == rank:
            n = strip(r[0][3:])
            pred[n] = pred.get(n, 0) + float(r[4])
    total = sum(gold.values())
    gold = {k: 100 * v / total for k, v in gold.items()}
    both = sorted(set(gold) & set(pred), key=gold.get, reverse=True)
    x, y = np.array([gold[k] for k in both]), np.array([pred[k] for k in both])
    print(f"{rank}: gold {len(gold)} (>=0.1%: {sum(v >= .1 for v in gold.values())}), predicted {len(pred)}, same name {len(both)}; "
          f"gold abundance covered {x.sum():.1f}%, predicted abundance matched {y.sum():.1f}%, "
          f"Pearson r (log10) {np.corrcoef(np.log10(x), np.log10(y))[0, 1]:.3f}")
    for k in both[:6]:
        print(f"   {k}: gold {gold[k]:.2f}  sylph {pred[k]:.2f}")
    print("   largest gold names not matched:", [(k, round(v, 2)) for k, v in sorted(gold.items(), key=lambda i: -i[1]) if k not in pred][:6])
