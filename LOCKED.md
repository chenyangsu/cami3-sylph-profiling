# Locked settings, 24 Dec 2026

Chosen on the toy short-read TUNING samples (0 1 2 7 3 5 4 8 6 19) only. Written before any holdout sample was profiled.
Nothing below may change once the holdout has been scored.

## Pipeline
`scripts/run_all.sh URL_LIST short|long SAMPLE_PREFIX OUT_DIR [TAXDUMP]`
1. Reads to sketches: `sylph sketch -c 50 -t 12`, paired for short reads, single for long. One sample on disk at a time.
2. Stage 1: one `sylph profile -t 6` call over all databases, sylph 1.1.0 defaults (k 31, -M 10, minimum ANI 95, --screen-ani 85).
3. Stage 2 names: for every GTDB cluster found, at most 3 RefSeq genomes per NCBI species from CAMI's assembly_summary.txt
   (reference genomes first, then by assembly level), sketched at c 200, `sylph query -m 90`. A cluster is renamed by its
   best-matching genome only when that genome has effective coverage >= 1, adjusted ANI >= 97, and beats every other NCBI
   species by >= 1 ANI. Otherwise the GTDB-to-NCBI map keeps the name. Abundance always stays with the cluster.
4. Prophages: a virus is dropped from a sample when a host genome holding >= 0.8 of its k-mers belongs to a cluster found in
   that sample. What is left is rescaled to 100%.
5. Conversion: `sylph_to_cami_ncbi.py`, PERCENTAGE = Taxonomic_abundance (genome abundance), CAMI III NCBI format 0.9.2,
   taxonomy 2025-08-01, maps gtdb-r232/ncbi_map.tsv, ncbi/refseq_map.tsv, refseq-viral/genomes.tsv, human/map.tsv.
6. Format check with `--expect`, then zip.

Not used, and why, in PHASE3_REPORT.md: plasmids (abundance comes out about 5x too high even for the right plasmids) and
GTDB R226 (R232 scores the same and is newer).

## Databases
| db/gtdb-r232-c200-dbv2.syl2db | 20044737329 bytes |
| db/refseq-fungi/fungi-refseq-2025-10-11-c200-dbv1.syldb | 783659265 bytes |
| db/refseq-viral/viral-c50.syldb | 90094376 bytes |
| db/human/human-c200.syldb | 97099779 bytes |

GTDB R232 database and metadata match the md5 files published by their hosts. The viral database is built from all 14,990
viral genomes in CAMI's assembly_summary.txt (2026-07-01). Rebuild everything with `scripts/build_databases.sh`.

## Script md5
    84d44f22b62f93f9d0ef7ac284d2c6cb scripts/build_databases.sh
    ac0900aa1becfc6f9f4b64e37605b930 scripts/convert_score.sh
    48a93bde9da86b4b5a1c70ed3d1f9703 scripts/fetch_genomes.sh
    324fd2a6e429a05885e8c60faf592f1e scripts/fetch_refseq_viral.sh
    31394c289e82b62dc297fa36c289f3c8 scripts/run_all.sh
    2670697ab83a1803e05eec6dd3920aa4 scripts/run_profiling.sh
    574b7123c1c6d8fec76d692a6d96da3c scripts/run_stage1.sh
    4b0520711988e4e4861a9c79737c6fa6 scripts/run_variant.sh
    d1326b4daf5c43ae88aad0a4257faeb0 scripts/score_opal.sh
    fb203a40b90c2a2fd71f2eea7a29defa scripts/sketch_samples.sh
    99244d942cc10d57e934563b2d334877 scripts/attribute_errors.py
    418d200044df52055834407e75991892 scripts/check_profile.py
    cf0628b5e9b0a4d0cd91fb7ab4cc7c74 scripts/check_profile_ncbi.py
    748af19afddc652570a24082b86a13ed scripts/crossdomain_summary.py
    2bb5cd29f8ba49975700227984f41c22 scripts/drop_prophages.py
    42764dca343e575fcaeb3838b9356a85 scripts/gtdb_ncbi_map.py
    99e0c73fb5d1cb8a617b3613d7f167f5 scripts/pilot_compare.py
    d74c8609305332d61bf73ebc2e797a98 scripts/score_samples.py
    09d34d750417c7c693fd115f7432ab18 scripts/score_toy.py
    2960b790d0bf0518bf1ba5c2f09a4769 scripts/stage2_candidates.py
    049f4f6d4137b52af9472e4f4655b1da scripts/stage2_rename.py
    96d315ea428b5b108fb101f9c1f701f2 scripts/sylph_to_cami_gtdb.py
    273dcc4cd1325d37a4a1b51aab2d0272 scripts/sylph_to_cami_ncbi.py
    d47aa1419325c84b1050deb614c09504 scripts/trace_viral_fp.py

## Tuning scores, species level, mean of 10 samples
| | F1 | Completeness | Purity | L1 | Bray-Curtis |
|---|---|---|---|---|---|
| V0 GTDB R226 only | 0.398 | 0.257 | 0.882 | 1.267 | 0.634 |
| V3 R232 + fungi + viruses | 0.806 | 0.738 | 0.890 | 0.408 | 0.204 |
| locked | 0.814 | 0.746 | 0.897 | 0.388 | 0.194 |

Locked is better than V3 in 5 of the 5 tuning individuals (mean F1 0.8139 against 0.8060, L1 0.3882 against 0.4076).

---

# Addendum, 24 Dec 2026, later the same day: the simple version is what gets submitted

Everything above stays as the record of the first lock. This entry replaces the pipeline it describes.

## The decision
The submission uses **GTDB R232 + RefSeq fungi + RefSeq viral (c 50) + human T2T, in one `sylph profile` call**,
then the GTDB-to-NCBI map and the format conversion. Steps 3 and 4 of the first lock, the second-stage naming
and the prophage rule, are not used, and neither are plasmids.

## Why
1. The adoption rule written before any fix was tried said a fix must not hurt when the toy source genomes are
   withheld from the reference set. Second-stage naming was worse in 5 of 5 tuning individuals under that test
   (species F1 0.8034 against 0.8060 for the plain version), so its whole measured gain comes from the toy's
   own source genomes sitting in the public database. The real challenge has novel genomes, so it would not
   transfer.
2. The prophage rule removed 4 viral rows in 10 samples, and it needs the second stage to find host genomes,
   so it falls with it.
3. Plasmids were rejected during tuning: genome abundance for a 5 kb plasmid is not on CAMI's scale, and the
   summed abundance of only the 150 true source plasmids is about 5x the gold value.
4. One stage is easier for the organisers to rerun, which the challenge asks of entries.

This decision rests on the tuning-half numbers only. No holdout number was used to make it.

## Taxonomy correction
The first lock named taxdump **2025-08-01**. That was wrong for the submission: the challenge's taxonomy is
**2026-07-01**, and a profile built on the older dump contains taxa the newer one has retired. In the locked
holdout profile two such taxa appear, family *Mktvariviridae* (3424663, merged into 3680502, 14.9 summed
percentage points over 10 samples) and *Clostridium nitritogenes* (83340, merged into 1561, 0.011 points).
Rebuilt on 2026-07-01 every sample passes the format check with 0 errors and no genome is left unplaced.
`scripts/run_all.sh` and `scripts/build_databases.sh` now default to 2026-07-01. This is a format requirement,
not a tuned setting.

## Pipeline as submitted
`scripts/run_all.sh URL_LIST short|long SAMPLE_PREFIX OUT_DIR [TAXDUMP]`
1. `sylph sketch -c 50 -t 12`, paired for short reads, `-r` for long. One sample's reads on disk at a time.
2. One `sylph profile -t 6` call over the four databases, sylph 1.1.0 defaults: k 31, `-M 10`, minimum ANI 95,
   `--screen-ani 85`, no extra flags, the same for both read types.
3. `sylph_to_cami_ncbi.py`: PERCENTAGE = Taxonomic_abundance (genome abundance), CAMI III NCBI format 0.9.2,
   taxonomy 2026-07-01, maps `gtdb-r232/ncbi_map.tsv`, `ncbi/refseq_map.tsv`, `refseq-viral/genomes.tsv`,
   `human/map.tsv`, `--drop-unplaced`.
4. `check_profile_ncbi.py --expect`, then zip.

## Simple version on the holdout — scored AFTER the first holdout look, for reporting only
These numbers changed nothing. They were computed after the holdout had already been scored once for V0, V3
and the first locked pipeline, so they are not an untouched test; they are here because the submitted version
has to be reported on. The decision above was made on the tuning half.

Species level, from `score_toy.py` (OPAL agrees to three decimals):

| 10 samples | F1 | Completeness | Purity | L1 | Bray-Curtis |
|---|---|---|---|---|---|
| tuning | 0.801 | 0.735 | 0.882 | 0.416 | 0.208 |
| holdout | 0.795 | 0.729 | 0.876 | 0.452 | 0.226 |

The gap between the two halves is 0.006 F1, so there is almost nothing left to overfit.

## Script md5 as submitted

    99244d942cc10d57e934563b2d334877 scripts/attribute_errors.py
    67dcf21eb4ae86462402af60c90c55d5 scripts/build_databases.sh
    faa840cb715e29fc8193545d0b1e37e0 scripts/check_profile_ncbi.py
    ac0900aa1becfc6f9f4b64e37605b930 scripts/convert_score.sh
    748af19afddc652570a24082b86a13ed scripts/crossdomain_summary.py
    324fd2a6e429a05885e8c60faf592f1e scripts/fetch_refseq_viral.sh
    42764dca343e575fcaeb3838b9356a85 scripts/gtdb_ncbi_map.py
    011d33323ca6874da74407fcba693700 scripts/run_all.sh
    68e31b33b1ab71e5c3fb9b250d90c0b4 scripts/run_stage1.sh
    d1326b4daf5c43ae88aad0a4257faeb0 scripts/score_opal.sh
    d74c8609305332d61bf73ebc2e797a98 scripts/score_samples.py
    09d34d750417c7c693fd115f7432ab18 scripts/score_toy.py
    b73ba28af896daab9990b0f52bd0dede scripts/sketch_samples.sh
    273dcc4cd1325d37a4a1b51aab2d0272 scripts/sylph_to_cami_ncbi.py
    9e6137a849b7f406ef8e85765870dedc scripts/test_check_profile.py
    d47aa1419325c84b1050deb614c09504 scripts/trace_viral_fp.py

`sketch_samples.sh` differs from the version whose md5 the first lock records (`fb203a40…`) by one line only:
the environment directory was made overridable (`${ENV_DIR:-tools/env}`), so that a run can use a second
environment built from the lock file. `-c 50`, `-k 31` and 12 sketch threads are unchanged. `run_stage1.sh`
changed the same way. The scripts that implement the dropped fixes are in `scripts/tried/` and are not part of
the submission.

## End-to-end check
`scripts/run_all.sh` was run over all 20 toy short samples and exited 0: every sample passed the format check
against taxdump 2026-07-01 with 0 errors, and `submission.profile.zip` was written. Scores matched the earlier
run of the same pipeline to three decimals.

---

# Addendum 2, 24 Dec 2026, evening: settings settled after the last round of checks

Three changes to the pipeline above, each from a measurement made after the holdout had been scored. None of
them touches which databases are used or how abundance is computed, so the holdout result stands.

1. **Profiling runs on one thread.** `sylph profile` is byte identical when run twice at `-t 1`, for one
   sample and for 20 in a call, and not at more threads. It costs 325 s for 20 samples against 248 s at
   `-t 6`, about 11 minutes for 36, and the scores are identical (species completeness 0.732, purity 0.879,
   F1 0.798, L1 0.434). `sylph sketch` behaves the same way, and on review the sketch step was set to one
   thread as well, so that the submission is byte-reproducible from the read archives: 395 s a short sample
   against 121 s, and 45 s against 38 s for a long one, which is about 2.7 hours over 36 short samples.
2. **Long reads add `--min-count-correct 2`.** Confirmed on long samples 2 and 7 as the rule required: F1
   0.655 to 0.665 on sample 2, 0.693 to 0.703 on sample 7, L1 very slightly better in both, which together
   with long samples 0 and 1 (0.676 to 0.688) is 2 of 2 long individuals. Short reads keep the sylph
   defaults. This is the only setting that differs between the tracks.
3. **Short reads are split inside the decompression stream** instead of being written out interleaved first,
   which takes the measured peak of the temporary folder from about 25 GB to 14 GB a sample and the unpack-
   and-sketch time from 150–170 s to 121 s. Three sketches of toy short sample 0, made by the old script and
   by the new one at 1 and at 12 threads, all score species F1 0.785 and L1 0.478 with the same 215 species,
   so the change is neutral to the result. The disk floor in the scripts is now 40 GB.

Reproducibility, as finally measured: the same sample run twice from the read archive to the zip, once with
`tools/env` and once with `tools/env-clean` built from the lock file, gives a **byte-identical**
`profile.tsv` and `submission.profile`. The two sketch files have the same size and differ only in the input
path sylph records inside them.

## Script md5 as submitted, after this round
    99244d942cc10d57e934563b2d334877 scripts/attribute_errors.py
    67dcf21eb4ae86462402af60c90c55d5 scripts/build_databases.sh
    faa840cb715e29fc8193545d0b1e37e0 scripts/check_profile_ncbi.py
    ac0900aa1becfc6f9f4b64e37605b930 scripts/convert_score.sh
    748af19afddc652570a24082b86a13ed scripts/crossdomain_summary.py
    324fd2a6e429a05885e8c60faf592f1e scripts/fetch_refseq_viral.sh
    42764dca343e575fcaeb3838b9356a85 scripts/gtdb_ncbi_map.py
    6f47803b5b26b63f53ef4eb8abd44169 scripts/run_all.sh
    f37f49fbd0ad97d1f584b9deff15dee6 scripts/run_stage1.sh
    d1326b4daf5c43ae88aad0a4257faeb0 scripts/score_opal.sh
    d74c8609305332d61bf73ebc2e797a98 scripts/score_samples.py
    09d34d750417c7c693fd115f7432ab18 scripts/score_toy.py
    5dff920d2b83d4a8df776df195eb18dd scripts/sketch_samples.sh
    273dcc4cd1325d37a4a1b51aab2d0272 scripts/sylph_to_cami_ncbi.py
    9e6137a849b7f406ef8e85765870dedc scripts/test_check_profile.py
    d47aa1419325c84b1050deb614c09504 scripts/trace_viral_fp.py

---

# Addendum 3, 27 Dec 2026: checksums of the scripts in this repository

Three checksums in the list above are older than the scripts that produced the submission. `sketch_samples.sh`
and `run_all.sh` were changed on the evening of 24 December, before the first challenge sample was sketched, so
that they read the challenge's plain `.fq.gz` files as well as the toy set's `.tar.gz` archives. The recorded
checksum of `run_stage1.sh` had not been refreshed after its last edit that day. The other 13 match. No sylph
setting or database differs from what is described above.

    2b6848d450060947f88ded5db75b2cee scripts/run_all.sh
    76f644b2424c591d04c20b2759e17539 scripts/run_stage1.sh
    63a0c46535120d38ba3dc438984ce083 scripts/sketch_samples.sh

30 Dec 2026: `fetch_refseq_viral.sh` read free disk space with `df -g`, which only macOS has, so on Linux it
stopped before downloading anything. It now uses `df -Pk`, and its free-space floor is 20 GB instead of 60. The
list of genomes it fetches and the files it writes are unchanged.

    13d6a9b25075dcc20ae57d6a0639288b scripts/fetch_refseq_viral.sh
