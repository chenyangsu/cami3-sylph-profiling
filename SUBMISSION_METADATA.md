# CAMI III taxonomic profiling — submission metadata

Human gut, taxonomic profiling track, NCBI-based profile, format version 0.9.2.
Prepared 24 December 2026. Numbers below were measured on the machine named at the bottom, not estimated,
unless the line says "estimate".

## Software
| | |
|---|---|
| profiler | sylph 1.1.0 (bioconda `sylph-1.1.0-h3bda9f0_0`, osx-arm64; the same version on linux-64 is `sylph-1.1.0-hb42e459_0`) |
| taxonomy helper | sylph-tax 1.9.2 (installed, not used in the submitted path) |
| conversion and checking | `scripts/sylph_to_cami_ncbi.py`, `scripts/check_profile_ncbi.py`, Python 3.12.16 |
| scoring during development | OPAL 1.0.14 |
| environment | micromamba, conda-forge + bioconda; exact package lists in `environment.osx-arm64.lock` and `environment.linux-64.lock` |

## Parameters
Sketching: `sylph sketch -c 50 -t 1 -k 31`, `-1/-2` for paired short reads, `-r` for long reads.
Profiling: one `sylph profile -t 1` call over all four databases at once, so abundances compete across
domains. No flag is changed from the sylph 1.1.0 defaults: k 31, `-M 10` (minimum 10 k-mers), minimum ANI 95,
`--screen-ani 85` for the two-stage database. Long reads add `--min-count-correct 2`, the one setting that
differs between the tracks: it raises species F1 from 0.674 to 0.684 on toy long samples 2 and 7 and from
0.676 to 0.688 on long samples 0 and 1, with L1 no worse in either pair.
Conversion: PERCENTAGE is the sum of sylph's `Taxonomic_abundance` (genome, i.e. cell, abundance) under each
taxon, not the share of reads. A rank with no NCBI taxon is left empty in TAXPATH and gets no row, as in the
CAMI gold standards. Genomes whose taxon cannot be placed in the taxonomy are dropped (`--drop-unplaced`);
on the toy data that was 0 genomes.

## Reference databases
| database | version / date | bytes | md5 |
|---|---|---|---|
| `gtdb-r232-c200-dbv2.syl2db` | GTDB R232, released 15 April 2026, prebuilt by the sylph authors | 20,044,737,329 | `89ad2dbdd532be81c72e78f5d493d78d` |
| `fungi-refseq-2025-10-11-c200-dbv1.syldb` | RefSeq fungi, 11 Oct 2025, prebuilt | 783,659,265 | `954d655c282c6b71df5675f113ada5ca` |
| `viral-c50.syldb` | all 14,990 viral genomes in CAMI's `assembly_summary.txt`, sketched here at c 50 | 90,094,376 | `d2364e02bfbd7da3ebbdb399a954832e` |
| `human-c200.syldb` | GCF_009914755.1 T2T-CHM13v2.0, sketched here | 97,099,779 | `bbecd4c64252473c233e5b826e416253` |

Source files: `bac120_metadata_r232.tsv.gz` `0ba4237077b65cfc5556e1d8be797485`,
`ar53_metadata_r232.tsv.gz` `0f51fe6f01b4ccbf0d9bab6c07df87af`,
human genome FASTA `5a2c359a054041f405aabb4facaba76d`,
CAMI `assembly_summary.txt` `6a27955e84e45f1ed1ade034f6894161` (150,209 rows).
The two sketches made here depend on the sylph version and are rebuilt by `scripts/build_databases.sh`.

NCBI taxonomy: `taxdmp_2026-07-01.zip` from the NCBI taxdump archive, the version the challenge specifies.
Building the profile against the 2025-08-01 dump instead puts two retired taxa in it, so the version matters.

## Is the output deterministic?
**Yes, from raw reads: every step runs on one thread.**

sylph's output depends on how its parallel work breaks ties, and there is no seed to set. Measured on this
machine, with the same binary (md5 `69cd131f95068b5cb1556500340ab46e`) and the same input:

| | run twice |
|---|---|
| `sylph profile -t 1`, one sample | byte identical |
| `sylph profile -t 1`, 20 samples in one call | byte identical |
| `sylph profile -t 6` | differs |
| `sylph sketch -t 1` | byte identical |
| `sylph sketch -t 12` | differs |

Both steps therefore run on one thread. Profiling costs little: 20 samples take 325 s at `-t 1` against 248 s
at `-t 6`, with identical scores (species completeness 0.732, purity 0.879, F1 0.798, L1 0.434 either way).
Sketching costs more: 395 s a short sample against 121 s at 12 threads, about 2.7 extra hours over 36 samples,
and 45 s against 38 s for a long sample. That is the price of a submission an organiser can reproduce byte for
byte from the read archives, and it is the default (`SKETCH_THREADS` raises it for anyone in a hurry).

Two runs of the whole pipeline from the sample 0 read archive, one in `tools/env` and one in `tools/env-clean`
built from the lock file, gave a byte-identical `profile.tsv` and `submission.profile`; the two sketch files
had the same size and differed only in the input path sylph records inside them.

For the record, what multi-threaded sketching would have cost, measured across five profile runs of toy short
sample 0 (two with the shipped environment, one with a fresh environment from the lock file, one at 2 threads,
one in a linux x86_64 container):

- the set of reported taxa is identical in all five (215 species, same NCBI taxids, same 217 genomes);
- species completeness 0.724, purity 0.856 and F1 0.785 are identical in all five;
- L1 norm error ranges over 0.477, 0.478, 0.478, 0.479, 0.481 and Bray-Curtis over 0.239 to 0.241;
- the largest difference in any single taxon's abundance is 0.052 percentage points.

So even with threaded sketching the entry would be reproducible in what it reports and in every rank-level
score to three decimals. As submitted, with one thread throughout, a rerun from the same read archives
reproduces the profile byte for byte.

## One run, not the best of several
The submitted profiles come from a single run of `scripts/run_all.sh`. No profile was picked from repeated
runs, and no post-hoc filtering, renormalisation or hand editing was applied.

How the toy holdout was used, stated plainly: a first set of settings was fixed on the toy short tuning
samples (0 1 2 7 3 5 4 8 6 19), written down in `LOCKED.md`, and scored once on the holdout samples 9 to 18,
giving species F1 0.809 and L1 0.414. The simpler pipeline submitted here was chosen **after** that, on
tuning-sample evidence alone, and its holdout figures (F1 0.795, L1 0.452) were measured afterwards for
reporting only. The submitted settings were therefore **not** fixed before the holdout samples had been
looked at, and those figures should not be read as an untouched test result. The long-read flag
`--min-count-correct 2` was chosen on toy long samples 0, 1, 2 and 7, with no holdout at all.

## Run time and memory, measured
| step | measurement |
|---|---|
| download, one short sample (4,866 MB) | 302–413 s, depending on the server (12 to 16 MB/s) |
| download, one long sample (4,688 MB) | 287–318 s |
| sketch, one short sample, unpack to sketch | 395 s at 1 thread (the default), 121 s at 12 |
| sketch, one long sample, unpack to sketch | 45 s at 1 thread (the default), 38 s at 12 |
| profile, 20 short samples in one call, 1 thread (the default) | 325 s total, 16.3 s per sample after the databases load; 248 s at 6 threads |
| profile, 1 short sample, databases in page cache | 17.1 s at 1 thread, 14.4 s at 6 |
| peak memory, profile step | 5.25 GB resident for 1 sample, 5.27 GB for 20 samples in one call, both at 1 thread (5.63 GB at 6 threads) |
| peak memory, sketching | 2.9 GB |
| peak temporary disk, one short sample | 14 GB (archive 4.9 GB plus the two mate files) |
| peak temporary disk, one long sample | 12 GB (archive 4.7 GB plus the unpacked reads) |
| convert, check and zip, 20 samples | under 30 s |

Machine: Apple M-series Mac, 18 cores, 48 GB RAM, macOS 15.6 (Darwin 25.6.0), local SSD.

Claude (Anthropic) was used to write the code behind this submission.

## Estimate for the full challenge set
36 short samples (about 175 GB of reads) and 36 long samples (about 170 GB), run as two jobs. Every line is
36 times a measured per-sample figure, not a guess.

| | short track | long track |
|---|---|---|
| download, one connection | 3.3 h | 3.1 h |
| unpack and sketch, 1 thread | 4.0 h | 0.5 h |
| profile, one call, 1 thread | 11 min | 11 min |
| conversion, check, zip | under 1 min | under 1 min |
| wall clock, downloads serial | 7.4 h | 3.8 h |

Both tracks end to end: about 11.2 hours on one machine with one download connection. Sketching at 12 threads
instead would bring that to about 8.4 hours, at the cost of byte reproducibility, and fetching four samples at
a time would cut it further, since downloading and sketching can overlap.

### Disk
The four databases are 20.9 GB and stay. `run_all.sh` keeps one sample's reads on disk at a time and deletes
them after sketching, so the transient peak is **14 GB for a short sample** and **12 GB for a long one**, both
measured. What accumulates is only the sketches: 0.148 GB per short sample (5.3 GB for 36) and 0.635 GB per
long sample (22.9 GB for 36).

Free space needed beyond the databases:

| | peak free space needed |
|---|---|
| short track alone | 19.3 GB |
| long track alone | 34.9 GB |
| both, sketches of the two tracks kept together | 42.2 GB |

This machine had 70 GB free when these numbers were taken (`df -g`, and 75.7 GB of container free space), so
either track, or both, fits without deleting anything.

Peak memory is 5.27 GB, measured on 20 samples in one call at one thread, so the limit is disk and network,
not RAM.
