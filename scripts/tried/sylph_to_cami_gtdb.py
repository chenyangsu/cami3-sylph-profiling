#!/usr/bin/env python3
"""Convert a sylph `profile` TSV (one or more samples) to a CAMI III GTDB-based taxonomic profile.

sylph's Sample_file column must already hold the CAMI SampleID (set with `sylph sketch -S`).

Format: https://cami-challenge.org/file-formats/ ("CAMI III format (GTDB-based)", version 0.9.2).
PERCENTAGE is the sum of sylph's Taxonomic_abundance over all genomes under a taxon. That is
genome (cell) abundance, which is what CAMI asks for, and not the share of reads.
"""
import argparse
import collections
import csv
import gzip
import re

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
ACCESSION = re.compile(r"GC[AF]_\d+\.\d+")


def read_taxonomy(path, wanted):
    taxonomy = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            genome, lineage = line.rstrip("\n").split("\t")[:2]
            accession = ACCESSION.search(genome)
            if accession and accession.group() in wanted:
                taxonomy[accession.group()] = lineage.split(";")
    return taxonomy


def write_sample(out, sample_id, abundance, taxonomy):
    totals = [collections.defaultdict(float) for _ in RANKS]
    for accession, percent in abundance.items():
        lineage = taxonomy[accession]
        for depth in range(len(RANKS)):
            totals[depth][tuple(lineage[: depth + 1])] += percent

    out.write("#CAMI Submission for Taxonomic Profiling\n")
    out.write(f"@SampleID:{sample_id}\n@Version:0.9.2\n@Ranks:{'|'.join(RANKS)}\n")
    out.write("@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE\n")
    for rank, taxa in zip(RANKS, totals):
        for path, percent in sorted(taxa.items(), key=lambda item: (-item[1], item[0])):
            joined = "|".join(path)
            # rounding in sylph's output can push a rank total to 100.0001
            out.write(f"{path[-1]}\t{rank}\t{joined}\t{joined}\t{min(percent, 100.0):.6f}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sylph_tsv")
    parser.add_argument("taxonomy", help="gtdb_r226_metadata.tsv.gz from sylph-tax")
    parser.add_argument("output")
    args = parser.parse_args()

    samples = collections.defaultdict(lambda: collections.defaultdict(float))
    with open(args.sylph_tsv) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            accession = ACCESSION.search(row["Genome_file"]).group()
            samples[row["Sample_file"]][accession] += float(row["Taxonomic_abundance"])

    wanted = {accession for genomes in samples.values() for accession in genomes}
    taxonomy = read_taxonomy(args.taxonomy, wanted)
    missing = wanted - set(taxonomy)
    if missing:
        raise SystemExit(f"{len(missing)} genomes have no GTDB R226 lineage, e.g. {sorted(missing)[:3]}")

    with open(args.output, "w") as out:
        for sample_id in sorted(samples, key=lambda name: int(name.rsplit("_", 1)[1])):
            write_sample(out, sample_id, samples[sample_id], taxonomy)


if __name__ == "__main__":
    main()
