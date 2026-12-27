#!/usr/bin/env python3
"""Give every species-level false negative and false positive of a toy TUNING profile one cause.

Usage: attribute_errors.py VARIANT_DIR LABEL GTDB_FOLDER RELEASE OUT.tsv
Causes, tested in this order. FN: (a) expected coverage < 0.05x, (b) no genome of the species in the databases,
(c) a database genome whose GTDB cluster holds the species was detected but carries another NCBI species,
(d) another species of the same genus is a false positive in that sample, (e) other.
FP: (c) as above, (d) a true species of the same genus is in that sample, (e) other.
Coverage = abundance x 5 Gbp / sum(abundance x genome size), with median genome sizes per NCBI species.
"""
import collections
import csv
import glob
import gzip
import re
import statistics
import subprocess
import sys

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from sylph_to_cami_ncbi import ACCESSION, Taxonomy, read_map

folder, label, gtdb, release, out = sys.argv[1:]
HOLDOUT = {9, 12, 10, 15, 11, 13, 14, 16, 17, 18}
FUNGI = "db/refseq-fungi/fungi-refseq-2025-10-11-c200-dbv1.syldb"
csv.field_size_limit(10**9)
tax = Taxonomy("db/ncbi/taxdump_2025-08-01")
taxids = read_map([f"{gtdb}/ncbi_map.tsv", "db/ncbi/refseq_map.tsv", "db/refseq-viral/genomes.tsv"])
memo = {}


def path(t):
    if t not in memo:
        memo[t] = tax.path(t)
    return memo[t]


species = lambda t: (path(t) or ("",) * 9)[8]
name = lambda t: tax.name.get(t, t)

sizes, cluster, homes = collections.defaultdict(list), collections.defaultdict(collections.Counter), collections.defaultdict(set)
for f in glob.glob(f"{gtdb}/*_metadata_{release}.tsv.gz"):
    for row in csv.DictReader(gzip.open(f, "rt"), delimiter="\t", quoting=csv.QUOTE_NONE):
        s, rep = species(row["ncbi_taxid"]), row["gtdb_genome_representative"][3:]
        if s:
            sizes[s].append(int(row["genome_size"]))
            cluster[rep][s] += 1
            homes[s].add(rep)
for line in open("db/ncbi/assembly_summary/assembly_summary.txt"):
    f = line.split("\t")
    s = species(f[5])
    if s and f[25].isdigit():
        sizes[s].append(int(f[25]))
    if s and f[24] == "viral":
        homes[s].add(f[0]); cluster[f[0]][s] += 1
listing = subprocess.run(["tools/env/bin/sylph", "inspect", FUNGI], capture_output=True, text=True).stdout
for acc in set(ACCESSION.findall(listing)):
    s = species(taxids.get(acc, ""))
    if s:
        homes[s].add(acc); cluster[acc][s] += 1
size = {s: statistics.median(v) for s, v in sizes.items()}
by_genus = collections.defaultdict(list)
for s, v in size.items():
    by_genus[path(s)[7]].append(v)
FALLBACK = {"10239": 4e4, "2": 3.5e6, "2157": 2e6, "2759": 3e7}


def genome_size(s):
    if s in size:
        return size[s]
    p = path(s)
    if p and p[7] and by_genus[p[7]]:
        return statistics.median(by_genus[p[7]])
    return next((v for k, v in FALLBACK.items() if p and k in p[:2]), 1e5)


gold, pred, found = {}, collections.defaultdict(dict), collections.defaultdict(set)
for f in glob.glob("data/toy/short_gold/taxonomic_profiles/taxonomic_profile_*.txt"):
    n = int(re.search(r"(\d+)\.txt", f).group(1))
    if n in HOLDOUT:
        continue
    gold[n] = {r[0]: float(r[4]) for r in (l.rstrip("\n").split("\t") for l in open(f)) if len(r) > 4 and r[1] == "species" and float(r[4]) > 0}
for l in open(f"{folder}/{label}.profile"):
    if l.startswith("@SampleID:"):
        n = int(l.rsplit("_", 1)[1])
    r = l.rstrip("\n").split("\t")
    if len(r) == 5 and r[1] == "species" and float(r[4]) > 0:
        pred[n][r[0]] = float(r[4])
for r in csv.DictReader(open(f"{folder}/sylph.tsv"), delimiter="\t", quoting=csv.QUOTE_NONE):
    found[int(r["Sample_file"].rsplit("_", 1)[1])].add(ACCESSION.search(r["Genome_file"]).group())
assert not HOLDOUT & set(pred)

GROUPS = {"2": "bacteria", "2157": "archaea", "2759": "eukaryotes"}


def group(s):
    p = path(s)
    return "other entries" if not p else "viruses" if p[0] == "10239" else GROUPS.get(p[1], "?")


rows, fixed = [], []
for n in sorted(pred):
    g, p = gold[n], pred[n]
    mass = sum(a * genome_size(s) for s, a in g.items())
    cover = lambda s: g[s] * 5e9 / mass
    fn, fp = set(g) - set(p), set(p) - set(g)
    reps_of = collections.defaultdict(set)
    for a in found[n]:
        reps_of[species(taxids.get(a, ""))].add(a)
    genus = lambda s: (path(s) or ("",) * 9)[7]
    fp_genera, true_genera = {genus(s) for s in fp} - {""}, {genus(s) for s in g} - {""}
    for s in fn:
        hit = {species(taxids[a]) for a in homes[s] & found[n]}
        if cover(s) < 0.05: cause, note = "a low coverage", ""
        elif not homes[s]: cause, note = "b no genome in databases", ""
        elif hit: cause, note = "c mapped to other NCBI species", "; ".join(name(x) for x in hit)
        elif genus(s) in fp_genera: cause, note = "d close relative", "; ".join(name(x) for x in fp if genus(x) == genus(s))
        else: cause, note = "e other", ""
        rows.append(("FN", cause, n, group(s), s, name(s), g[s], cover(s), "no genome" if not homes[s] else "", note))
    for s in fp:
        true = {t for a in reps_of[s] for t in cluster[a] if t in g and t != s}
        if true: cause, note = "c mapped to other NCBI species", "; ".join(name(x) for x in true)
        elif genus(s) in true_genera: cause, note = "d close relative", "; ".join(name(x) for x in g if genus(x) == genus(s))
        else: cause, note = "e other", ""
        rows.append(("FP", cause, n, group(s), s, name(s), p[s], float("nan"), "", note[:300]))
    # upper bound: give each case (c) false positive the true name of its cluster
    q = dict(p)
    for s in fp:
        true = sorted({t for a in reps_of[s] for t in cluster[a] if t in g and t not in p}, key=lambda t: -g[t])
        if true: q[true[0]] = q.get(true[0], 0) + q.pop(s)
    f1 = lambda x: 2 * len(set(x) & set(g)) / (len(x) + len(g))
    l1 = lambda x: sum(abs(x.get(t, 0) - g.get(t, 0)) for t in set(x) | set(g)) / 100
    fixed.append((f1(p), f1(q), l1(p), l1(q)))

with open(out, "w") as h:
    h.write("type\tcause\tsample\tgroup\ttaxid\tname\tabundance\texpected_coverage\tdatabase\trelated_species\n")
    for r in sorted(rows, key=lambda r: -r[6]):
        h.write("\t".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in r) + "\n")
k = len(pred)
print(f"{k} samples. Counts are summed over samples. Abundance is percentage points summed over samples, and the mean per sample.")
for kind in ("FN", "FP"):
    print(f"\n{kind}: {sum(r[0] == kind for r in rows)} cases, {sum(r[6] for r in rows if r[0] == kind):.1f} points")
    table = collections.defaultdict(lambda: [0, 0.0, collections.Counter()])
    for r in rows:
        if r[0] == kind:
            t = table[r[1]]; t[0] += 1; t[1] += r[6]; t[2][r[3]] += 1
    for c in sorted(table):
        t = table[c]
        print(f"  {c}: {t[0]} cases, {t[1]:.2f} points ({t[1] / k:.2f} per sample), {dict(t[2])}")
lowb = [r for r in rows if r[0] == "FN" and r[1][0] == "a" and r[8]]
print(f"\nof the FN in (a), {len(lowb)} also have no genome in the databases")
m = [sum(c) / k for c in zip(*fixed)]
print(f"species F1 {m[0]:.3f} -> {m[1]:.3f}, L1 {m[2]:.3f} -> {m[3]:.3f} if every case (c) had the true name (uses the truth, upper bound only)")
for kind in ("FN", "FP"):
    print(f"\n25 largest {kind}")
    for r in sorted((r for r in rows if r[0] == kind), key=lambda r: -r[6])[:25]:
        print(f"  s{r[2]} {r[6]:.2f} cov {r[7]:.1f} [{r[1]}] {r[5]} <- {r[9][:140]}")
