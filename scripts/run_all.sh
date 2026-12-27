#!/bin/bash
# CAMI III taxonomic profiling, read URLs to a checked, zipped submission.
# Usage: run_all.sh URL_LIST short|long SAMPLE_PREFIX OUT_DIR [TAXDUMP]
# Rerun to continue; finished steps are kept. Set ALLOW_HOLDOUT=yes to profile toy holdout samples.
#
# The simple pipeline, locked 24 December 2026: one sylph call over four reference databases,
# then the GTDB-to-NCBI map. Fixes that were tried and dropped are in scripts/tried/.
set -euo pipefail
urls=$1 tech=$2 prefix=$3 out=$4 taxdump=${5:-db/ncbi/taxdump_2026-07-01}
cd "$(dirname "$0")/.."
export PATH="$PWD/${ENV_DIR:-tools/env}/bin:$PATH"
PY="$PWD/${ENV_DIR:-tools/env}/bin/python"
GTDB=db/gtdb-r232
DATABASES="db/gtdb-r232-c200-dbv2.syl2db db/refseq-fungi/fungi-refseq-2025-10-11-c200-dbv1.syldb db/refseq-viral/viral-c50.syldb db/human/human-c200.syldb"
# Long reads only: counting a k-mer as present from 2 observations instead of 1 raises species F1 from
# 0.674 to 0.684 on long samples 2 and 7 and from 0.676 to 0.688 on long samples 0 and 1, with L1 no worse
# in either pair. Short reads keep the sylph defaults.
PROFILE_FLAGS=""
if [[ $tech == long ]]; then PROFILE_FLAGS="--min-count-correct 2"; fi
# The sample number comes from the file name, never from the line order, and the samples are profiled in
# numeric order so that the profile reads 0, 1, 2 ... and not 0, 1, 10, 11.
# The challenge files are cami3_human_gut_<tech>_read_sample_N.fq.gz; the toy sets are
# sample_N_reads.tar.gz. One expression reads the sample number out of either.
samples=$(sed -E 's#\?.*$##; s#.*sample_([0-9]+)(_reads)?\.(fq|tar)\.gz.*#\1#' "$urls" | sort -n -u | tr '\n' ' ')
count=$(wc -w <<<"$samples" | tr -d ' ')
[ "$count" = "$(sort -u "$urls" | grep -c .)" ] || { echo "the URL list has repeated or unreadable sample numbers" >&2; exit 2; }
# The list holds signed download links: keep it private, and keep it out of every log this script writes.
if [ "$(stat -f '%Lp' "$urls" 2>/dev/null || stat -c '%a' "$urls")" != 600 ]; then
  chmod 600 "$urls" && echo "note: $urls was not mode 600, it is now"
fi
# The real challenge sets are samples 0 to 35. A short or missing list is nearly always a truncated
# download of the link list, which would otherwise produce a quietly incomplete submission.
case $prefix in
  cami3_human_gut_short_read_sample_|cami3_human_gut_long_read_sample_)
    [ "$samples" = "$(seq 0 35 | tr '\n' ' ')" ] || {
      echo "the list must hold exactly samples 0 to 35 for $prefix; it holds $count: $samples" >&2; exit 2; }
    ;;
esac
mkdir -p "$out"

echo "[1/4] sketching reads"
scripts/sketch_samples.sh "$urls" "$tech" "$prefix" "$out" >> "$out/sketch.log"

echo "[2/4] profiling against all databases in one call"
# Reuse an existing profile only when it covers this list and no sketch has changed since it was written.
reuse=no
if [ -s "$out/profile.tsv" ]; then
  reuse=yes
  in_profile=$(awk 'NR>1{print $1}' "$out/profile.tsv" | sed -E 's/.*_sample_([0-9]+).*/\1/' | sort -n -u | tr '\n' ' ')
  [ "$in_profile" = "$samples" ] || { echo "the existing profile covers $in_profile, redoing it"; reuse=no; }
  if [ -n "$(find -L "$out/sketches" -name '*.sylsp' -newer "$out/profile.tsv" -print -quit)" ]; then
    echo "a sketch is newer than the profile, redoing it"; reuse=no
  fi
fi
[ "$reuse" = yes ] || scripts/run_stage1.sh "$out/profile.tsv" "$out/sketches" "$samples" \
  $PROFILE_FLAGS $DATABASES

echo "[3/4] converting to the CAMI profile"
$PY scripts/sylph_to_cami_ncbi.py "$out/profile.tsv" "$taxdump" "$out/submission.profile" --drop-unplaced \
  --map "$GTDB/ncbi_map.tsv" db/ncbi/refseq_map.tsv db/refseq-viral/genomes.tsv db/human/map.tsv \
  > "$out/submission.summary"

echo "[4/4] checking the format"
status=0
$PY scripts/check_profile_ncbi.py "$out/submission.profile" "$taxdump" --expect "$prefix" "$count" \
  | tee -a "$out/submission.summary" || status=${PIPESTATUS[0]}
(cd "$out" && rm -f submission.profile.zip && zip -q submission.profile.zip submission.profile)
if (( status )); then
  echo "FORMAT CHECK FAILED (exit $status): do not submit $out/submission.profile.zip" >&2
  exit $status
fi
echo "done: $out/submission.profile.zip"
