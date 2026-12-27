#!/usr/bin/env python3
"""Match each long-read profile to the 36 short-read profiles by Bray-Curtis at species level.

Usage: match_long_to_short.py LONG.profile SHORT.profile mapping.tsv
Reports, for each long sample, its nearest short sample and whether that is the same
sample number or at least the same subject.
"""
import sys
from collections import defaultdict


def read_profile(path):
    """sample id -> {taxid: percentage} at species rank."""
    out = defaultdict(dict)
    sample = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("@SampleID:"):
                sample = line.split(":", 1)[1].strip()
                continue
            if not line or line.startswith(("@", "#")):
                continue
            f = line.split("\t")
            if len(f) < 5 or f[1] != "species":
                continue
            out[sample][f[0]] = float(f[4])
    return out


def bray_curtis(a, b):
    keys = set(a) | set(b)
    num = sum(abs(a.get(k, 0.0) - b.get(k, 0.0)) for k in keys)
    den = sum(a.get(k, 0.0) + b.get(k, 0.0) for k in keys)
    return num / den if den else 1.0


def number(sample_id):
    return sample_id.rsplit("_", 1)[-1]


def main():
    long_p, short_p, map_p = sys.argv[1:4]
    longs = read_profile(long_p)
    shorts = read_profile(short_p)

    subject = {}
    with open(map_p) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] != "sample_id":
                subject[number(f[0])] = f[1]

    same_number = same_subject = 0
    rows = []
    for lid in sorted(longs, key=lambda s: int(number(s))):
        ln = number(lid)
        ranked = sorted(
            ((bray_curtis(longs[lid], shorts[sid]), sid) for sid in shorts),
            key=lambda t: t[0],
        )
        d, best = ranked[0]
        bn = number(best)
        own = next((i for i, (_, s) in enumerate(ranked, 1) if number(s) == ln), None)
        hit_n = bn == ln
        hit_s = subject.get(bn) == subject.get(ln) and subject.get(ln) is not None
        same_number += hit_n
        same_subject += hit_s
        rows.append(
            f"{ln}\tnearest={bn}\td={d:.3f}\tsubject={subject.get(ln,'?')}"
            f"->{subject.get(bn,'?')}\town_rank={own}\t"
            f"{'number' if hit_n else ('subject' if hit_s else 'MISS')}"
        )

    print("\n".join(rows))
    n = len(longs)
    print(f"\nsame sample number: {same_number} of {n}")
    print(f"same subject (number included): {same_subject} of {n}")


if __name__ == "__main__":
    main()
