#!/usr/bin/env python3
"""Stage 2, step 1: list the RefSeq genomes that can name the GTDB clusters found by sylph in stage 1.

For every GTDB cluster in the stage 1 TSV, take the cluster's genomes that are in CAMI's assembly_summary.txt, at most
MAX per NCBI species, reference genomes first, then by assembly level, then by accession.
Usage: stage2_candidates.py STAGE1_TSV GTDB_FOLDER ASSEMBLY_SUMMARY TAXDUMP OUT.tsv [MAX=3]
OUT columns: accession, taxid, species_taxid, cluster representative, level, organism, url
"""
import collections
import csv
import glob
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sylph_to_cami_ncbi import ACCESSION, Taxonomy

LEVELS = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


def main():
    stage1, gtdb, summary, taxdump, out = sys.argv[1:6]
    limit = int(sys.argv[6]) if len(sys.argv) > 6 else 3
    csv.field_size_limit(10**9)
    clusters = {ACCESSION.search(r["Genome_file"]).group() for r in csv.DictReader(open(stage1), delimiter="\t", quoting=csv.QUOTE_NONE)
                if "gtdb_genomes" in r["Genome_file"]}
    taxonomy, refseq = Taxonomy(taxdump), {}
    for line in open(summary, encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if f[24] in ("bacteria", "archaea"):
            path = taxonomy.path(f[5])
            refseq[f[0]] = (0 if f[4] == "reference genome" else 1, LEVELS.get(f[11], 4), f[0], f[5], path[8] if path else "", f[7], f[19].rstrip("/"))
    by_species = collections.defaultdict(list)
    for path in glob.glob(os.path.join(gtdb, "*_metadata_*.tsv.gz")):
        for row in csv.DictReader(gzip.open(path, "rt", encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE):
            representative = row["gtdb_genome_representative"][3:]
            if representative in clusters:
                genome = refseq.get(row["accession"][3:])
                if genome and genome[4]:
                    by_species[representative, genome[4]].append(genome)
    with open(out, "w", encoding="utf-8") as handle:
        for (representative, species), genomes in sorted(by_species.items()):
            for g in sorted(genomes)[:limit]:
                url = f"{g[6]}/{g[6].rsplit('/', 1)[1]}_genomic.fna.gz"
                handle.write("\t".join((g[2], g[3], species, representative, str(g[1]), g[5], url)) + "\n")
    named = {r for r, _ in by_species}
    several = collections.Counter(r for r, _ in by_species)
    print(f"{len(clusters)} clusters, {len(named)} with a RefSeq genome, {sum(v > 1 for v in several.values())} with more than one "
          f"NCBI species, {sum(min(limit, len(g)) for g in by_species.values())} genomes listed", file=sys.stderr)


if __name__ == "__main__":
    main()
