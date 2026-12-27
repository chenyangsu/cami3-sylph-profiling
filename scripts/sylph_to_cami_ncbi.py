#!/usr/bin/env python3
"""Convert a sylph `profile` TSV (one or more samples) to a CAMI III NCBI-based, cross-domain taxonomic profile.

sylph's Sample_file column must already hold the CAMI SampleID (set with `sylph sketch -S`).
All databases must be profiled in one sylph call, so that Taxonomic_abundance is shared across domains.

Format: https://cami-challenge.org/file-formats/ ("CAMI III format (NCBI-based)", version 0.9.2).
PERCENTAGE is the sum of Taxonomic_abundance (genome abundance, not the share of reads) under a taxon.
A rank with no NCBI taxon is left empty in the path and gets no row, as in the CAMI gold standards.
"""
import argparse
import collections
import csv
import os
import re
import sys

# one path position per entry; positions 0 and 1 hold two rank names each
LEVELS = [("acellular root", "cellular root"), ("realm", "domain"), ("kingdom",), ("phylum",), ("class",),
          ("order",), ("family",), ("genus",), ("species",)]
LEVEL_OF = {rank: i for i, names in enumerate(LEVELS) for rank in names}
RANKS_LINE = ("acellular root,cellular root,other entries|realm,domain|kingdom|phylum|class|order|family|genus|"
              "species|strain")
ACCESSION = re.compile(r"GC[AF]_\d+\.\d+")


class Taxonomy:
    """The parts of an NCBI taxdump that a CAMI path needs."""

    def __init__(self, folder):
        self.parent, self.rank, self.name, self.merged = {}, {}, {}, {}
        for f in self._rows(folder, "nodes.dmp"):
            self.parent[f[0]], self.rank[f[0]] = f[1], f[2]
        for f in self._rows(folder, "names.dmp"):
            if f[3] == "scientific name":
                self.name[f[0]] = f[1]
        for f in self._rows(folder, "merged.dmp"):
            self.merged[f[0]] = f[1]

    @staticmethod
    def _rows(folder, name):
        with open(os.path.join(folder, name), encoding="utf-8") as handle:
            for line in handle:
                yield line.rstrip("\n").removesuffix("\t|").split("\t|\t")

    def path(self, taxid):
        """Taxon IDs at the nine CAMI levels above strain, '' where NCBI has no taxon at that rank."""
        taxid = self.merged.get(taxid, taxid)
        if taxid not in self.parent:
            return None
        path = [""] * len(LEVELS)
        while taxid != "1":
            level = LEVEL_OF.get(self.rank[taxid])
            if level is not None and not path[level]:
                path[level] = taxid
            taxid = self.parent[taxid]
        return tuple(path) if path[0] else None


def read_map(paths):
    """genome accession -> NCBI taxon ID, from tab-separated files whose first two columns hold them."""
    taxids = {}
    for path in paths:
        with open(path) as handle:
            for line in handle:
                accession, taxid = line.rstrip("\n").split("\t")[:2]
                taxids[accession] = taxid
    return taxids


def write_sample(out, sample_id, weights, taxonomy):
    totals = [collections.defaultdict(float) for _ in LEVELS]
    for path, percent in weights.items():
        for level, taxid in enumerate(path):
            if taxid:
                totals[level][path[: level + 1]] += percent
    out.write("#CAMI Submission for Taxonomic Profiling\n")
    out.write(f"@SampleID:{sample_id}\n@Version:0.9.2\n@Ranks:{RANKS_LINE}\n")
    out.write("@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE\n")
    for taxa in totals:
        for path, percent in sorted(taxa.items(), key=lambda item: (-item[1], item[0])):
            names = "|".join(taxonomy.name[t] if t else "" for t in path)
            out.write(f"{path[-1]}\t{taxonomy.rank[path[-1]]}\t{'|'.join(path)}\t{names}\t{min(percent, 100.0):.6f}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sylph_tsv")
    parser.add_argument("taxdump", help="folder with nodes.dmp, names.dmp and merged.dmp")
    parser.add_argument("output")
    parser.add_argument("--map", nargs="+", required=True, help="accession<TAB>taxid files; later files win")
    parser.add_argument("--drop-unplaced", action="store_true",
                        help="leave out genomes whose taxon is not in this taxdump, instead of stopping")
    args = parser.parse_args()

    taxids, taxonomy = read_map(args.map), Taxonomy(args.taxdump)
    samples = collections.defaultdict(lambda: collections.defaultdict(float))
    unplaced = collections.Counter()
    with open(args.sylph_tsv) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            accession = ACCESSION.search(row["Genome_file"]).group()
            path = taxonomy.path(taxids.get(accession, ""))
            if path is None:
                unplaced[accession] += 1
                continue
            samples[row["Sample_file"]][path] += float(row["Taxonomic_abundance"])
    if unplaced:
        message = f"{len(unplaced)} genomes have no NCBI taxon, e.g. {unplaced.most_common(5)}"
        if not args.drop_unplaced:
            raise SystemExit(message)
        print("left out: " + message, file=sys.stderr)

    with open(args.output, "w", encoding="utf-8") as out:
        for sample_id in sorted(samples, key=lambda name: int(name.rsplit("_", 1)[1])):
            write_sample(out, sample_id, samples[sample_id], taxonomy)
    print(f"{len(samples)} samples written to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
