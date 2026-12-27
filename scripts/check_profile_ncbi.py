#!/usr/bin/env python3
"""Check a CAMI III NCBI-based profile (one or many concatenated samples) against the written format.

Usage: check_profile_ncbi.py PROFILE TAXDUMP_FOLDER [--expect cami3_human_gut_short_read_sample_ 36]
Exits non-zero if any sample has an error.
"""
import collections
import sys

from sylph_to_cami_ncbi import LEVEL_OF, RANKS_LINE, Taxonomy

COLUMNS = "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE"
TOLERANCE = 0.01


def check(sample, header, rows, taxonomy):
    errors = []
    if header.get("Version") != "0.9.2":
        errors.append("Version is not 0.9.2")
    if header.get("Ranks") != RANKS_LINE:
        errors.append("Ranks line is wrong")
    if not rows:
        errors.append("no taxa")
    percent, totals, children = {}, collections.Counter(), collections.Counter()
    for taxid, rank, path, names, value in rows:
        parts, value = path.split("|"), float(value)
        if rank not in LEVEL_OF:
            errors.append(f"rank is not one of the CAMI ranks: {taxid} {rank!r}")
            continue
        if taxid not in taxonomy.parent:
            errors.append(f"taxon is not in this taxonomy: {taxid}")
            continue
        missing = [p for p in parts if p and p not in taxonomy.parent]
        if missing:
            errors.append(f"ancestor is not in this taxonomy: {taxid} needs {','.join(missing)}")
            continue
        unnamed = [p for p in parts if p and p not in taxonomy.name]
        if unnamed:
            errors.append(f"taxon has no scientific name in this taxonomy: {','.join(unnamed)}")
            continue
        if taxonomy.rank[taxid] != rank or parts[-1] != taxid or len(parts) != LEVEL_OF[rank] + 1:
            errors.append(f"path does not match taxon or rank: {taxid}")
        own = taxonomy.path(taxid)
        if own is None:
            errors.append(f"taxonomy gives this taxon no CAMI path: {taxid}")
        elif "|".join(own[: len(parts)]) != path:
            errors.append(f"path differs from the taxonomy: {taxid}")
        if "|".join(taxonomy.name[p] if p else "" for p in parts) != names:
            errors.append(f"names differ from the taxonomy: {taxid}")
        if path in percent:
            errors.append(f"duplicate taxon: {path}")
        if not 0 <= value <= 100:
            errors.append(f"percentage out of range: {taxid} {value}")
        percent[path] = value
        totals[LEVEL_OF[rank]] += value
        parent = parts[:-1]
        while parent and not parent[-1]:
            parent.pop()
        if parent:
            children["|".join(parent), len(parts)] += value
    errors += [f"level {r} sums to {t:.4f}" for r, t in totals.items() if t > 100 + TOLERANCE]
    errors += [f"parent missing or smaller than its children: {p}" for (p, _), t in children.items()
               if percent.get(p, -1) < t - TOLERANCE]
    counts = collections.Counter(r[1] for r in rows)
    roots = {r[3]: float(r[4]) for r in rows if "|" not in r[2]}
    print(f"{sample}: {counts['species']} species, {counts['genus']} genera, "
          + ", ".join(f"{n} {v:.2f}%" for n, v in roots.items()) + f", {len(errors)} errors")
    for error in errors[:10]:
        print("   ", error)
    return len(errors)


def main():
    taxonomy = Taxonomy(sys.argv[2])
    samples, header, rows = {}, {}, []
    for line in open(sys.argv[1], encoding="utf-8"):
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        if line.startswith("@@"):
            if line != COLUMNS:
                sys.exit(f"bad column line: {line!r}")
            if "SampleID" not in header:
                sys.exit("a column line comes before any @SampleID line")
            if header["SampleID"] in samples:
                sys.exit(f"sample appears twice: {header['SampleID']}")
            rows = []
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
    failures = sum(check(name, *content, taxonomy) for name, content in samples.items())
    if "--expect" in sys.argv:
        at = sys.argv.index("--expect")
        expected = {f"{sys.argv[at + 1]}{i}" for i in range(int(sys.argv[at + 2]))}
        if set(samples) != expected:
            print("missing:", sorted(expected - set(samples)), "unexpected:", sorted(set(samples) - expected))
            failures += 1
    sys.exit(1 if failures or not samples else 0)


if __name__ == "__main__":
    main()
