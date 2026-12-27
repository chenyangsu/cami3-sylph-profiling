# Fixes that were tried and dropped

Kept so the work can be repeated, not used by `scripts/run_all.sh`. Each was measured on the toy short
tuning samples (0 1 2 7 3 5 4 8 6 19); the numbers are in `../../PHASE3_REPORT.md`.

- `stage2_candidates.py`, `stage2_rename.py` — renamed each detected GTDB cluster by its best-matching
  RefSeq genome. Dropped: the whole gain came from toy source genomes being in the public database. With
  those genomes withheld it was worse in 5 of 5 tuning individuals, so it would not transfer to the
  challenge's novel genomes.
- `drop_prophages.py` — dropped a virus whose k-mers are contained in a detected host genome. Dropped:
  it removed only 4 viral rows in 10 samples, because the big false viruses sit in the specific source
  strain and are at most 35% contained in any public genome of the same host species. It also needed the
  second stage above.
- `fetch_genomes.sh` — fetched the second-stage candidate genomes. Dropped with the stage.
- Plasmids (no script left; `build_databases.sh` can still fetch `plasmids.zip`) — adding RefSeq plasmids
  overcounted abundance about five-fold even when only the 150 true source plasmids were summed, because
  sylph's genome abundance for a 5 kb plasmid is not on CAMI's scale. No containment or k-mer threshold
  fixed the calibration, so plasmids are not reported at all.
- `run_variant.sh`, `run_profiling.sh` — the phase 2 variant drivers, replaced by `run_all.sh`.
- `sylph_to_cami_gtdb.py`, `check_profile.py` — the GTDB-based profile format, dropped when the challenge
  turned out to want the NCBI-based one.
- `pilot_compare.py` — the phase 1 pilot comparison.
- `phage_plasmid_rules/filter_viral_rows.py` — three rules for the one short sample where phage P1 reaches
  83.5% of the profile: keep only the highest-ANI row per viral species, drop rows with more reassigned than
  retained k-mers, or both. Measured against a bar fixed beforehand on the ten tuning samples. The first
  cannot be tested (no toy viral species has two rows), the second is worse (species L1 0.4169 to 0.4263,
  better in 2 of 10 samples, F1 0.8013 to 0.7753, and 82% of the dropped rows were true viruses), the third
  is identical to the second. None passed, so the locked method stands.
- `long_short_match/match_long_to_short.py` — a check rather than a fix: pairs each long-read profile with
  its nearest short-read profile by Bray-Curtis. All 36 pick their own sample number, which is how the two
  submissions were checked against each other.
