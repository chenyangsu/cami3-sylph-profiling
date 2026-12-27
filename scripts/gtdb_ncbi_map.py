#!/usr/bin/env python3
"""Map every GTDB species representative to one NCBI taxon ID, from GTDB's own metadata files.

The representative's own NCBI species is used when it is a named species. Otherwise the most common named species in
its GTDB species cluster is used, if at least half of the cluster's genomes with a named species agree. Otherwise the
representative's own taxon ID stays.
Usage: gtdb_ncbi_map.py OUT.tsv bac120_metadata.tsv.gz ar53_metadata.tsv.gz
"""
import collections
import csv
import gzip
import re
import sys

UNNAMED = re.compile(r"\b(sp|bacterium|archaeon|uncultured|unclassified|metagenome|cf|aff)\b|^$|^none$", re.I)
strip = lambda accession: re.sub(r"^(RS|GB)_", "", accession)


def species_name(lineage):
    match = re.search(r"s__([^;]*)$", lineage)
    return match.group(1) if match else ""


def main():
    out, *files = sys.argv[1:]
    own, clusters = {}, collections.defaultdict(collections.Counter)
    csv.field_size_limit(10**9)
    for path in files:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
                representative = strip(row["gtdb_genome_representative"])
                name, species = species_name(row["ncbi_taxonomy"]), row["ncbi_species_taxid"]
                named = not UNNAMED.search(name) and species not in ("", "none")
                if named:
                    clusters[representative][species] += 1
                if strip(row["accession"]) == representative:
                    own[representative] = (row["ncbi_taxid"], species if named else "")
    kinds = collections.Counter()
    with open(out, "w") as handle:
        for representative, (taxid, named) in sorted(own.items()):
            votes = clusters[representative]
            if named:
                chosen, kind = named, "own named species"
            elif votes and votes.most_common(1)[0][1] * 2 >= sum(votes.values()):
                chosen, kind = votes.most_common(1)[0][0], "cluster majority"
            else:
                chosen, kind = taxid, "own unnamed taxon"
            kinds[kind] += 1
            handle.write(f"{representative}\t{chosen}\t{kind}\n")
    print(dict(kinds), file=sys.stderr)


if __name__ == "__main__":
    main()
