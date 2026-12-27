# Phase 3: fixes tried, what was locked, and the holdout

Written 24 December 2026, before the challenge samples were run. Every measurement here is on the public
CAMI III toy data, and lines about what had not been run yet are true of that date.

24 December 2026. Every number here was measured on the CAMI III toy human gut data in this folder. Settings
were fixed on the ten **tuning** samples (0 1 2 7 3 5 4 8 6 19) and written into `LOCKED.md` before any of the
ten **holdout** samples (9 12 10 15 11 13 14 16 17 18) was profiled.

The adoption rule, written before any fix was tried: keep a fix if it improves mean species F1 or lowers mean
species L1 without making the other worse by more than 0.005, in at least 4 of the 5 tuning individuals, and
if it still does not hurt when the toy's own source genomes are withheld from the reference set. The last
clause is there because the real challenge has novel genomes.

Starting point, V3 from phase 2 (GTDB R232 + RefSeq fungi + RefSeq viral at c 50), tuning half, species level:
F1 0.8060, completeness 0.738, purity 0.890, L1 0.4076.

## A. The four fixes

### A1. Naming each GTDB cluster by its best-matching RefSeq genome — measured, then dropped

For every GTDB cluster the first stage found, at most three RefSeq genomes per NCBI species were taken from
CAMI's `assembly_summary.txt` (reference genomes first, then by assembly level), sketched at c 200, and
queried with `sylph query -m 90`. A cluster is renamed by its best match only when that genome has effective
coverage ≥ 1, adjusted ANI ≥ 97, and beats every other NCBI species by ≥ 1 ANI. Abundance always stays with
the cluster; only the name changes.

| rule | species F1 | species L1 | better in |
|---|---|---|---|
| V3, no renaming | 0.8060 | 0.4076 | — |
| best ANI hit, no margin | 0.740 | 0.52 | 0 of 5 |
| ANI ≥ 97, margin 1, coverage ≥ 1 | **0.8107** | **0.3889** | 5 of 5 |
| the same, toy source genomes withheld | 0.8034 | 0.4108 | 0 of 5 |

5,882 candidate genomes over 215 clusters were fetched (7.3 GB); 204 clusters had at least one RefSeq genome
and 150 had more than one NCBI species competing. 152 of those files are themselves toy source genomes.
Withholding exactly those 152 is what the last row measures, and the gain disappears. The naive rule is far
worse than doing nothing: bacterial species F1 falls to 0.531 (0.398 withheld) against 0.701 for the GTDB map,
so GTDB's own species assignment beats a best-hit rule.

This passes the letter of the adoption rule, because the withheld loss (0.0026 F1) is inside the 0.005
tolerance, and it was kept in the first lock. The later decision was to drop it anyway: a fix whose entire
measured gain comes from the test data's source genomes being in the reference set is not a fix.

### A2. Dropping integrated prophages — measured, ineffective

A virus is dropped from a sample when a host genome holding at least `--contain` of its k-mers belongs to a
cluster found in that sample. 148 clusters had a host genome at coverage ≥ 1; 182 virus-in-host pairs were
found. At containment 0.8 the rule drops **4 viral rows across the 10 tuning samples**, which is no measurable
change in any score.

Why it fails is concrete. The large false-positive viruses are at most 32–35% contained in any available
reference genome of their host species:

| virus | largest containment in a reference host | 
|---|---|
| *Lactobacillus* phage KC5a (GCF_000868065) | 0.33 |
| *Oengusvirus oengus* (GCF_002958055) | no host genome in the reference set |
| *Brigitvirus brigit* (GCF_900604395) | no host genome in the reference set |
| GCF_002958125 | 0.35 |

The prophage is in the specific source strain, and public strains of the same species do not carry it. No
containment threshold separates these from true free phages, so none was tuned. Read-level tracing (phase 2)
had already shown what is happening: in sample 0, 12 of 14 false viruses have reads that come entirely from
bacterial source genomes (KC5a 100% from *Lactobacillus* sp. RTP31084st1, brigit 100% from *Faecalibacterium*
sp. Marseille-Q4896, oengus 99% from *Faecalibacterium* sp. AF10-46).

### A3. Plasmids — rejected

The single largest recall loss in all ten tuning samples is one unidentified plasmid (46.68 summed percentage
points). Adding RefSeq plasmids does not recover it; it overcounts everything else.

| rule | sample 0 plasmid total | gold | mean absolute error, 10 samples |
|---|---|---|---|
| every plasmid hit | 66.20% | 2.14% | 61.5 points |
| header says plasmid, not a gene or integron, containment ≥ 0.95, ≥ 500 k-mers | — | — | 9.08 points |
| only the 150 true source plasmids, summed | 9.92% | 2.14% | — |
| the same, sample 8 | 23.98% | 3.88% | — |

The third row is the one that settles it. Even with perfect plasmid identification — counting only the
plasmids that really are in the sample — the abundance comes out about five times too high, because sylph's
genome abundance for a 5 kb plasmid beside a 3 Mb chromosome is not on the scale CAMI used. This is a
calibration problem, not a false-positive problem, and any scale factor would have to be fitted to the toy
truth. Plasmids are not reported.

### A4. The human genome — kept

Adding T2T-CHM13v2.0 lifts eukaryote species F1 from 0.603 to 0.679 and is better in 4 of 5 tuning
individuals. It only works together with `db/human/map.tsv`, because CAMI's `assembly_summary.txt` has no
human row, so without it the converter dropped every human hit instead of reporting taxon 9606.

### A5. Combined

The first lock (V3 + all four fixes) scored species F1 0.8139 and L1 0.3882 on the tuning half, better than V3
in 5 of 5 individuals.

## B. The holdout, scored once

Scored with both `score_toy.py` and OPAL 1.0.14, which agree to three decimals on every shared metric. No
setting was changed after this.

| 10 holdout samples, species | F1 | completeness | purity | L1 | Bray-Curtis |
|---|---|---|---|---|---|
| V0, GTDB R226 only | 0.3925 | 0.254 | 0.866 | 1.3192 | 0.660 |
| V3 | 0.8011 | 0.733 | 0.885 | 0.4413 | 0.221 |
| first locked pipeline | 0.8086 | 0.740 | 0.892 | 0.4136 | 0.207 |

Locked beat V3 in 5 of 5 holdout individuals. Tuning 0.8139 against holdout 0.8086 means overfitting cost
about 0.005 F1.

By rank, first locked pipeline on the holdout (completeness / purity / F1 / L1): domain 1.000 / 1.000 / 1.000 /
0.035; kingdom 1.000 / 0.946 / 0.972 / 0.108; phylum 0.897 / 0.968 / 0.930 / 0.109; class 0.905 / 0.978 /
0.939 / 0.110; order 0.870 / 0.984 / 0.923 / 0.060; family 0.850 / 0.991 / 0.915 / 0.073; genus 0.831 / 0.961 /
0.891 / 0.169; species 0.740 / 0.892 / 0.809 / 0.414. Split by group at species level: bacteria and archaea
0.602 / 0.874 / 0.712, eukaryotes 0.569 / 0.665 / 0.612, viruses 0.872 / 0.917 / 0.894.
OPAL weighted UniFrac error 0.146 / 0.026 / 0.025 for V0 / V3 / locked, unweighted 0.761 / 0.373 / 0.372.

## C. The decision: submit the simple version

Added after the holdout was scored. The submitted pipeline is **V3 plus the human genome**, with no second
stage, no prophage rule and no plasmids. The reasons are in `LOCKED.md`; the short version is that A1 fails
the withheld-genome clause of the adoption rule, A2 depends on A1 and does nothing anyway, and one stage is
easier for the organisers to rerun. The reasoning uses tuning-half numbers only.

The simple version's own scores, computed after the first holdout look and therefore reported rather than
tested:

| species level | completeness | purity | F1 | L1 | Bray-Curtis |
|---|---|---|---|---|---|
| tuning, 10 samples | 0.735 | 0.882 | 0.801 | 0.416 | 0.208 |
| holdout, 10 samples | 0.729 | 0.876 | 0.795 | 0.452 | 0.226 |
| all 20 samples | 0.732 | 0.879 | 0.798 | 0.434 | 0.217 |

Dropping the two stages costs 0.014 species F1 on the holdout (0.8086 → 0.795), and 0.009 of that is the
naming gain that would not have transferred. By rank over all 20 samples: domain F1 1.000, kingdom 0.969,
phylum 0.942, class 0.908, order 0.899, family 0.878, genus 0.867, species 0.798. Species by group: viruses
0.878, bacteria and archaea 0.703, eukaryotes 0.645.

OPAL over the same 20 samples confirms it: species completeness 0.7321, purity 0.8792, F1 0.7983, L1 0.4339,
Bray-Curtis 0.2170, Jaccard 0.6648, 187.0 true positives, 25.9 false positives, 68.7 false negatives per
sample; genus F1 0.8669; family F1 0.8780; weighted UniFrac error 0.0259, unweighted 0.3731.

### Against the published baseline

The CAMI site reports MetaPhlAn 4.2.4 as a 20-sample average, so this is the same quantity on the same
samples and the same OPAL columns:

| species, mean of 20 | completeness | purity | F1 | L1 |
|---|---|---|---|---|
| this entry | 0.732 | 0.879 | 0.798 | 0.434 |
| MetaPhlAn 4.2.4 (CAMI site) | 0.232 | 0.881 | 0.367 | 2.122 |

Purity is the same to within 0.002. Completeness is 3.2 times higher and the L1 error is 4.9 times smaller.
Most of that is viruses and fungi, where a marker-gene method has little to match against: this entry's
viral species F1 alone is 0.878 over 133.6 true viral species per sample.

## D. Taxonomy version — a format requirement, found late

A profile built with taxdump 2025-08-01 is not valid against the challenge's 2026-07-01 taxonomy. Two taxa in
the locked holdout profile are absent from the newer dump: family *Mktvariviridae* (3424663, merged into
3680502, 14.9 summed percentage points over 10 samples) and *Clostridium nitritogenes* (83340, merged into
1561, 0.011 points). The checker raised a `KeyError` on the first, which was a bug in the checker as well as a
real finding; it now reports both as listed errors, and `scripts/test_check_profile.py` covers that case along
with a good profile, a duplicated taxon and a missing sample (6 tests, all passing).

Rebuilt on 2026-07-01, all 20 samples pass with 0 errors and 0 unplaced genomes. The newer taxonomy also moves
*Prevotella* (16.84 → 2.36 summed points) to *Segatella* (0.06 → 14.54) and retires the viral class
Malgrandaviricetes and the order Petitvirales (12.82 points each). Scored against the toy gold, which was
built on an older taxonomy, the 2026-07-01 profile reads 0.798 against 0.809; that difference is the gold
standard's age, not a loss, and the challenge's own scoring will use 2026-07-01 for both sides.

## E. Long reads

The locked pipeline on toy long samples 0 and 1: species F1 0.676, completeness 0.556, purity 0.864, L1 0.455,
against F1 0.792 for the same two individuals' short reads. Purity holds, sensitivity does not, which is what
ONT error rates do to exact 31-mers.

| setting, long samples 0 and 1 | species F1 | completeness | purity | L1 |
|---|---|---|---|---|
| locked, no extra flag | 0.676 | 0.556 | 0.864 | 0.455 |
| `-M 5` | 0.676 | — | — | 0.455 |
| `-M 3` | 0.676 | — | — | 0.455 |
| `--min-count-correct 2` | 0.688 | 0.576 | 0.856 | 0.455 |
| `-m 92` | 0.692 | 0.609 | 0.802 | 0.589 |
| `-m 90` | 0.673 | — | — | 0.797 |

`k=21` is not available: the prebuilt GTDB databases are k=31 only, and rebuilding GTDB at k=21 is a 100 GB
job this machine cannot hold. `--min-count-correct 2` is the only candidate that improves F1 without
worsening L1, so it was taken to the confirmation samples the rule asks for.

Confirmation on long samples 2 and 7, which are the second long individual:

| long sample | base F1 | base L1 | with `--min-count-correct 2` |
|---|---|---|---|
| 2 | 0.655 | 0.408 | F1 0.665, L1 0.407 |
| 7 | 0.693 | 0.397 | F1 0.703, L1 0.396 |
| individual 2+7 | 0.674 | 0.403 | F1 0.684, L1 0.402 |

Both samples improve by 0.010 F1 with L1 very slightly better, and so did long samples 0 and 1 (0.676 to
0.688, L1 unchanged). That is 2 of 2 long individuals and 4 of 4 long samples, so **the flag is adopted for
the long track only**; `run_all.sh` sets it when the read type is `long` and short reads keep the sylph
defaults. Purity is unharmed (0.909 to 0.911) and the gain is mostly viral completeness (0.692 to 0.711).

## F. Reproducibility, and the thread-count finding

The plan was a byte-for-byte comparison of two runs, one with the shipped environment and one with a fresh
environment built from the lock file. The first attempt failed for a reason worth recording, and the fix was
cheap.

**sylph's output depends on how its parallel work breaks ties, and there is no seed.** At 6 threads, two
profile runs on the same sketch, with the identical binary (md5 `69cd131f95068b5cb1556500340ab46e`) on the
same machine, give different abundances. Tested directly:

| | run twice on the same input |
|---|---|
| `sylph profile -t 1`, one sample | byte identical |
| `sylph profile -t 1`, 20 samples in one call | byte identical |
| `sylph profile -t 6` | differs |
| `sylph sketch -t 1` | byte identical |
| `sylph sketch -t 12` | differs |

So the profile step now runs on **one thread**. It costs 325 s for 20 samples against 248 s at 6 threads, about
10 minutes for 36, and the scores are unchanged: species completeness 0.732, purity 0.879, F1 0.798, L1 0.434,
genus F1 0.867, identical to the 6-thread run on all 20 samples. Peak memory is 5.25 GB for one sample and
5.27 GB for 20 in a call.

Sketching was left at 12 threads at first, on the grounds that one thread was too slow. Measured rather than
guessed, it is 395 s a short sample against 121 s, and 45 s against 38 s for a long one, so one thread adds
about 2.7 hours over 36 short samples and 7 minutes over 36 long ones. On review the sketch step was set to one
thread as well, making the whole submission byte-reproducible from the read archives; `SKETCH_THREADS=12`
restores the faster behaviour for anyone who does not need that. The figures below were taken before that
change and record what threaded sketching would have cost.

What the sketch nondeterminism costs was measured across five profile runs of toy short sample 0:

| run | reported species | completeness | purity | F1 | L1 | Bray-Curtis |
|---|---|---|---|---|---|---|
| `tools/env`, 6 threads | 215 | 0.724 | 0.856 | 0.785 | 0.477 | 0.239 |
| the same, rerun | 215 | 0.724 | 0.856 | 0.785 | 0.478 | 0.239 |
| `tools/env-clean` from the lock file, 6 threads | 215 | 0.724 | 0.856 | 0.785 | 0.479 | 0.239 |
| `tools/env`, 2 threads | 215 | 0.724 | 0.856 | 0.785 | 0.481 | 0.241 |
| linux x86_64 container, 6 threads | 215 | 0.724 | 0.856 | 0.785 | 0.478 | 0.239 |

All five report the same 215 species taxids (one unique checksum over the five lists) and the same 217
genomes. Completeness, purity and F1 are identical. The largest difference in any single taxon's abundance is
0.052 percentage points, and L1 spans 0.004.

A sixth check at the level of the whole pipeline: `scripts/run_all.sh` was run again over all 20 toy short
samples from the existing sketches, independently of the run the tables above report. All 20 samples passed
the format check with 0 errors, and the scores came back at species completeness 0.732, purity 0.879, F1 0.798,
L1 0.434, Bray-Curtis 0.217, genus F1 0.867 — the same to three decimals, with viral species F1 moving by
0.001 (0.878 to 0.879) and one sample reporting 229 species instead of 230.

### Two full runs from raw reads

The run the plan actually asked for was done twice over, from the sample 0 read archive to the zipped
submission, once with `tools/env` and once with `tools/env-clean` built from `environment.osx-arm64.lock`,
both sketching at one thread:

| | result |
|---|---|
| `profile.tsv` | byte identical |
| `submission.profile` | byte identical |
| the sketch files | same size (158,606,742 B); the only difference is the input path sylph stores in them (`results/repro_a/tmp/R1.fq` against `results/repro_b/tmp/R1.fq`) |

Both passed the format check with 0 errors and scored species completeness 0.724, purity 0.856, F1 0.785,
L1 0.478 — the same as the sketch made in the earlier run with the old script. A third sketch of the same
sample, made with the rewritten split at 12 threads, scores identically again. So the rewritten read splitting
changes nothing about the result.

### Reading the reads without writing them twice

The first version of the pipeline unpacked each short archive to an interleaved `all.fq` and then split it
into mates, which meant the archive plus three read files on disk at once, about 25 GB for one sample. The
splitting now happens inside the decompression stream: `tar | pigz -dc | tee` feeds two FIFOs that two `seqtk`
processes read, so only the two mate files are ever written. Measured peak of the temporary folder: **14 GB
for a short sample** (archive 4.9 GB plus the mates) and **12 GB for a long sample**. The mate-name check is
unchanged and still aborts the run: tested on a deliberately mismatched pair, which produced no sketch.
Unpacking and sketching one short sample takes 121 s at 12 threads, faster than the 150–170 s the original
version took, because the interleaved file is never written or read back.

The linux run used `environment.linux-64.lock` inside `mambaorg/micromamba` under x86_64 emulation on the
colima instance that was already running on this machine, which also demonstrates that the linux lock file
resolves and installs sylph 1.1.0. It is not evidence about native x86_64 timing.

## What is not finished

1. **Nothing was run against the real challenge reads.** No data agreement has been accepted and no challenge
   read file has been touched.
2. **k=21 databases were not tried** for the long track, because rebuilding GTDB at k=21 needs about 100 GB.
   That is the obvious next thing if long-read sensitivity matters.
3. **The 6-thread profile runs in section F stay in the record** as the measurements that found the
   nondeterminism, even though the pipeline now profiles on one thread.
