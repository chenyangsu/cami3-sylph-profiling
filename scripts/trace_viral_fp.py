#!/usr/bin/env python3
"""Where do reads that match falsely reported viruses come from? Sample 0 only (first 0.80 Gbp, tuning half).

Usage: trace_viral_fp.py ERRORS_TSV SYLPH_TSV READS_MAPPING.tsv.gz < reads.fq
Tallies the true source taxon of every read with an exact 31-mer of a falsely reported viral genome (both strands).
"""
import collections, csv, gzip, os, re, sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
from sylph_to_cami_ncbi import ACCESSION, Taxonomy, read_map

errors, sylph, mapping = sys.argv[1:]
tax = Taxonomy("db/ncbi/taxdump_2025-08-01")
taxids = read_map(["db/refseq-viral/genomes.tsv"])
files = {r["assembly_accession"]: r["file_name"] for r in csv.DictReader(open("db/refseq-viral/genomes.tsv"), delimiter="\t", quoting=csv.QUOTE_NONE)}
false = {r["taxid"]: r for r in csv.DictReader(open(errors), delimiter="\t", quoting=csv.QUOTE_NONE)
         if r["type"] == "FP" and r["sample"] == "0" and r["group"] == "viruses"}
comp, K, STEP = str.maketrans("ACGT", "TGCA"), 31, 17
index = {}
for r in csv.DictReader(open(sylph), delimiter="\t", quoting=csv.QUOTE_NONE):
    acc = ACCESSION.search(r["Genome_file"]).group()
    if not r["Sample_file"].endswith("_sample_0") or acc not in files:
        continue
    s = tax.path(taxids[acc])
    if not s or s[8] not in false:
        continue
    for rec in gzip.open(f"db/refseq-viral/genomes/{files[acc]}", "rt").read().split(">")[1:]:
        seq = "".join(rec.split("\n")[1:]).upper()
        for x in (seq, seq.translate(comp)[::-1]):
            for i in range(len(x) - K + 1):
                index.setdefault(x[i:i + K], s[8])
print(f"{len(false)} falsely reported viral species in sample 0, {len(index)} indexed 31-mers", file=sys.stderr)
hits = {}
reads = 0
while True:
    head = sys.stdin.readline()
    seq = sys.stdin.readline().rstrip("\n")
    sys.stdin.readline()
    if not sys.stdin.readline():
        break
    reads += 1
    for i in range(0, len(seq) - K + 1, STEP):
        v = index.get(seq[i:i + K])
        if v:
            hits[head[1:].split()[0]] = v
            break
source, seen = collections.defaultdict(collections.Counter), 0
with gzip.open(mapping, "rt") as h:
    next(h)
    for line in h:
        name, _, taxid, _ = line.split("\t")
        if name in hits:
            source[hits[name]][taxid] += 1
            seen += 1
            if seen == len(hits):
                break
print(f"{reads} reads scanned, {len(hits)} match, {seen} traced")
kinds = collections.Counter()
for v in sorted(source, key=lambda v: -float(false[v]["abundance"])):
    total = sum(source[v].values())
    root = collections.Counter()
    for t, c in source[v].items():
        p = tax.path(t.split(".")[0]) if t.split(".")[0] in tax.parent else None
        root["virus" if p and p[0] == "10239" else {"2": "bacteria", "2759": "eukaryote"}.get(p[1] if p else "", "other")] += c
    main = root.most_common(1)[0][0]
    kinds[main] += 1
    top = "; ".join(f"{tax.name.get(t.split('.')[0], t)} {100 * c / total:.0f}%" for t, c in source[v].most_common(3))
    print(f"{float(false[v]['abundance']):.2f}\t{false[v]['name']}\t{total} reads\t" + ", ".join(f"{k} {100 * c / total:.0f}%" for k, c in root.most_common()) + f"\t{top}")
print("main source of the reads, number of falsely reported viruses:", dict(kinds))
