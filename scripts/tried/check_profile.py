#!/usr/bin/env python3
"""Check a CAMI III GTDB-based profile (one or many concatenated samples) against the written format.

Usage: check_profile.py PROFILE [--expect cami3_human_gut_short_read_sample_ 36]
Exits non-zero on the first kind of error found in any sample.
"""
import collections
import sys

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
PREFIX = dict(zip(RANKS, "dpcofgs"))
COLUMNS = "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE"
TOLERANCE = 0.01


def check(sample, header, rows):
    errors = []
    if header.get("Version") != "0.9.2":
        errors.append("Version is not 0.9.2")
    if header.get("Ranks") != "|".join(RANKS):
        errors.append("Ranks line is wrong")
    if not rows:
        errors.append("no taxa")
    percent, totals, children = {}, collections.Counter(), collections.Counter()
    for taxid, rank, path, path_names, value in rows:
        parts, value = path.split("|"), float(value)
        if path != path_names:
            errors.append(f"TAXPATH differs from TAXPATHSN: {taxid}")
        if parts[-1] != taxid or len(parts) != RANKS.index(rank) + 1:
            errors.append(f"path does not match taxon or rank: {taxid}")
        if any(not p.startswith(PREFIX[r] + "__") or len(p) < 4 for p, r in zip(parts, RANKS)):
            errors.append(f"bad GTDB name in path: {path}")
        if path in percent:
            errors.append(f"duplicate taxon: {path}")
        if not 0 <= value <= 100:
            errors.append(f"percentage out of range: {taxid} {value}")
        percent[path] = value
        totals[rank] += value
        if len(parts) > 1:
            children["|".join(parts[:-1])] += value
    errors += [f"{r} sums to {t:.4f}" for r, t in totals.items() if t > 100 + TOLERANCE]
    errors += [f"parent missing or smaller than its children: {p}" for p, t in children.items()
               if percent.get(p, -1) < t - TOLERANCE]
    counts = collections.Counter(r[1] for r in rows)
    print(f"{sample}: {counts['species']} species, {counts['genus']} genera, "
          f"species total {totals['species']:.2f}%, {len(errors)} errors")
    for error in errors[:10]:
        print("   ", error)
    return len(errors)


def main():
    samples, header, rows = {}, {}, []
    for line in open(sys.argv[1]):
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        if line.startswith("@@"):
            if line != COLUMNS:
                sys.exit(f"bad column line: {line!r}")
            rows = []
            if header["SampleID"] in samples:
                sys.exit(f"sample appears twice: {header['SampleID']}")
            samples[header["SampleID"]] = (header, rows)
            header = {}
        elif line.startswith("@"):
            key, _, value = line[1:].partition(":")
            header[key] = value
        else:
            fields = line.split("\t")
            if len(fields) != 5:
                sys.exit(f"row does not have 5 columns: {line!r}")
            rows.append(fields)
    failures = sum(check(name, *content) for name, content in samples.items())
    if "--expect" in sys.argv:
        at = sys.argv.index("--expect")
        expected = {f"{sys.argv[at + 1]}{i}" for i in range(int(sys.argv[at + 2]))}
        if set(samples) != expected:
            print("missing:", sorted(expected - set(samples)), "unexpected:", sorted(set(samples) - expected))
            failures += 1
    sys.exit(1 if failures or not samples else 0)


if __name__ == "__main__":
    main()
