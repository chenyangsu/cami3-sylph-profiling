# CAMI III human gut, taxonomic profiling with sylph

A taxonomic profiler for the [CAMI III](https://cami-challenge.org/) human gut challenge. It turns a list of
read URLs into a checked, zipped CAMI profile in four steps, with one `sylph profile` call doing the work.

Chen-Yang Su, 2026.

Both tracks of the challenge were submitted from this code on 26 December 2026: 36 short-read samples
(Illumina NovaSeq) and 36 long-read samples (Oxford Nanopore).

This repository holds the code and the method notes, nothing else. The challenge reads, the reference
databases and the submitted profiles are not here. CAMI's data agreement covers challenge use and no
redistribution, and the profiles are with the organisers while the challenge is open (it closes 31 January
2027). Everything needed to rebuild the databases and rerun both tracks from the organisers' own download
links is in `scripts/`.

## What it does

1. Downloads one sample's reads, sketches them with [sylph](https://github.com/bluenote-1577/sylph), deletes
   the reads, moves to the next sample. Only one sample's reads are ever on disk.
2. Profiles every sample against four reference databases **in one call**, so bacteria, archaea, fungi,
   viruses and human compete for the same abundance budget instead of being profiled separately and stitched
   together.
3. Maps each GTDB species representative to an NCBI taxon and writes the CAMI III NCBI-based profile
   (format 0.9.2), with PERCENTAGE as genome (cell) abundance.
4. Checks the profile against the format — ranks, paths, names, duplicate taxa, level sums, parent-child
   sums, missing samples — and zips it. The checker fails loudly rather than producing a file that looks fine.

## Databases

| database | version | size | md5 |
|---|---|---|---|
| `gtdb-r232-c200-dbv2.syl2db` | GTDB R232, prebuilt by the sylph authors | 20,044,737,329 B | `89ad2dbdd532be81c72e78f5d493d78d` |
| `fungi-refseq-2025-10-11-c200-dbv1.syldb` | RefSeq fungi, 11 Oct 2025, prebuilt | 783,659,265 B | `954d655c282c6b71df5675f113ada5ca` |
| `viral-c50.syldb` | all 14,990 viral genomes in CAMI's `assembly_summary.txt`, sketched here | 90,094,376 B | `d2364e02bfbd7da3ebbdb399a954832e` |
| `human-c200.syldb` | GCF_009914755.1 T2T-CHM13v2.0, sketched here | 97,099,779 B | `bbecd4c64252473c233e5b826e416253` |

NCBI taxonomy: `taxdmp_2026-07-01.zip`, the version the challenge specifies. The viral set needs CAMI's own
signed `assembly_summary.txt`, which says which RefSeq genomes the challenge allows; everything else is a
public download.

## Install

Install [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) (or
use conda or mamba), create the environment at `tools/env`, then build the databases:

```sh
micromamba create -y -p tools/env -f environment.osx-arm64.lock   # or environment.linux-64.lock
scripts/build_databases.sh cami_signed_urls.txt
```

`ENV_DIR` points the scripts at the environment if you put it somewhere else. `cami_signed_urls.txt` is one
signed URL per line from the challenge's reference-database page; only CAMI's `assembly_summary.txt` comes
from it, and participants get their own links.

`build_databases.sh` checks the md5 of the prebuilt databases, the GTDB metadata and the human genome, and stops
on a mismatch. It needs about 45 GB of
free disk and roughly an hour on a 100 Mbit line.

## Run

```sh
scripts/run_all.sh read_urls.txt short cami3_human_gut_short_read_sample_ results/short
```

One command per track; pass `long` for the long-read samples. Rerun it to continue where it stopped. The
result is `results/short/submission.profile.zip`, and the command exits non-zero if the format check found
anything.

Expected time for the full challenge set, one machine, one download connection: about 7.4 hours for the 36
short samples and 3.8 hours for the 36 long ones. Every step runs on one thread so that the result is
byte-reproducible; `SKETCH_THREADS=12` brings the pair down to about 8.4 hours in total if that does not
matter to you. Peak memory is 5.3 GB. Only one
sample's reads are on disk at a time, so beyond the 20.9 GB of databases the run needs 19 GB of free space for
the short track, 35 GB for the long track, or 42 GB to keep both tracks' sketches at once. Full measurements
are in [SUBMISSION_METADATA.md](SUBMISSION_METADATA.md).

## Scores on the CAMI III toy data

How the holdout was used, stated plainly. A first set of settings was fixed on the 10 tuning samples and
written down in [LOCKED.md](LOCKED.md), then scored once on the 10 holdout samples: species F1 0.809, L1
0.414. The simpler pipeline that is submitted here was chosen **after** that, on tuning-sample evidence
alone, and its holdout numbers below were measured afterwards for reporting only. So the submitted settings
were **not** fixed before the holdout samples had been looked at, and the holdout is no longer an untouched
test set for them. The long-read flag was chosen on toy long samples 0, 1, 2 and 7 with no holdout at all.

Species level, mean over 10 samples, from `score_toy.py` and confirmed by OPAL 1.0.14:

| submitted pipeline | completeness | purity | F1 | L1 | Bray-Curtis |
|---|---|---|---|---|---|
| tuning (0 1 2 3 4 5 6 7 8 19) | 0.735 | 0.882 | 0.801 | 0.416 | 0.208 |
| holdout (9 to 18), reporting only | 0.729 | 0.876 | 0.795 | 0.452 | 0.226 |

Over all 20 short samples, which is how the CAMI site reports MetaPhlAn:

| species level, 20-sample mean | completeness | purity | F1 | L1 |
|---|---|---|---|---|
| this entry | 0.732 | 0.879 | 0.798 | 0.434 |
| MetaPhlAn 4.2.4, from the CAMI site | 0.232 | 0.881 | 0.367 | 2.122 |

Purity is the same; completeness is three times higher, and the L1 error is five times smaller. Where that
gap sits is visible in our own by-group scores below: viral species F1 is 0.878 here, and viruses carry about
half the gold abundance in these samples. By rank, over the 20 samples: domain F1
1.000, phylum 0.942, class 0.908, order 0.899, family 0.878, genus 0.867, species 0.798. Split by group at
species level: viruses 0.878, bacteria and archaea 0.703, eukaryotes 0.645. Weighted UniFrac error 0.026.

## Limits

- **Prophages are reported as viruses.** When a phage is integrated in a bacterial genome in the sample, its
  reads come from the host chromosome, but the pipeline reports the phage as present. On toy sample 0, 12 of
  14 false-positive viruses were traced this way, read by read, to bacterial source genomes. A rule that drops
  a virus contained in a detected host genome was tried and removed only 4 rows in 10 samples, because the
  prophage sits in the specific source strain and is at most 35% contained in any public genome of the same
  species.
- **Plasmids are not reported at all.** Adding the RefSeq plasmid set overcounts: summing only the 150 true
  source plasmids of the toy data gives about 5 times the gold abundance, because genome abundance for a 5 kb
  plasmid beside a 3 Mb chromosome is not on CAMI's scale. One unidentified plasmid is the single largest
  recall loss in every toy sample.
- **Unnamed GTDB species get an NCBI name from the GTDB mapping, or none.** A cluster whose representative has
  no named NCBI species is reported at its nearest named ancestor. Renaming clusters by their best-matching
  RefSeq genome was tried; it helped on the toy data only because the toy's own source genomes are in the
  public database, and it was worse once they were withheld, so it is not used.
- **Long reads are less sensitive.** On toy long samples 0 and 1, species F1 is 0.676 against 0.792 for the
  same two samples' short reads, with purity holding up (0.864) and completeness falling (0.556). ONT errors
  break 31-mers, and the prebuilt GTDB databases are k=31 only. The long track adds `--min-count-correct 2`,
  which is worth 0.010 F1 on both long individuals tested and is the only setting that differs between the
  two tracks.
- **Reproducibility costs threads.** sylph breaks ties differently when it runs in parallel, and there is no
  seed to set, so both sketching and profiling run on one thread. That makes a rerun from the read archives
  byte identical, which two full runs in two environments confirmed, and it costs about 2.7 hours over 36 short
  samples. Run with more threads and the taxa and every rank-level score to three decimals still match (five
  runs, including one in a linux x86_64 container), but abundances move in the third decimal, with L1 spanning
  0.477 to 0.481.

## Credits

[sylph](https://github.com/bluenote-1577/sylph) (Shaw and Yu, *Nature Biotechnology* 2024) does the profiling,
and its authors also host the prebuilt GTDB and fungal databases. Reference data from
[GTDB](https://gtdb.ecogenomic.org/) R232, NCBI RefSeq, and the NCBI taxonomy. Scored during development with
[OPAL](https://github.com/CAMI-challenge/OPAL), the CAMI organisers' own scorer.

Claude (Anthropic) was used to write the code in this repository.

MIT licence, see [LICENSE](LICENSE). The reference data and the challenge data keep their own terms.

## Layout

```
scripts/run_all.sh            the pipeline
scripts/build_databases.sh    fetch and build the four databases
scripts/sylph_to_cami_ncbi.py sylph TSV to CAMI III NCBI profile
scripts/check_profile_ncbi.py format checker (scripts/test_check_profile.py tests it)
scripts/score_toy.py          quick scores against the toy gold standards
scripts/score_opal.sh         the same with OPAL
scripts/tried/                fixes that were measured and dropped, with why
LOCKED.md                     what was fixed when, and on which samples
SUBMISSION_METADATA.md        software, parameters, databases, timings, determinism
PHASE3_REPORT.md              every measurement behind the choices above
```
