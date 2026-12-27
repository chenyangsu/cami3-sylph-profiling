#!/bin/bash
# Profile every sample of a CAMI III read set with sylph and GTDB R226, one sample on disk at a time.
# Usage: run_profiling.sh URL_LIST short|long SAMPLE_PREFIX DATABASE OUT_DIR
#   URL_LIST       one .../sample_N_reads.tar.gz URL per line
#   SAMPLE_PREFIX  e.g. cami3_human_gut_short_read_sample_
# Finished sketches are kept, so a stopped run continues where it left off.
set -euo pipefail
urls=$1 tech=$2 prefix=$3 database=$4 out=$5
root=$(cd "$(dirname "$0")/.." && pwd)
export PATH="$root/tools/env/bin:$PATH"
SKETCH_THREADS=12   # sylph 1.1.0 output changes slightly with the sketch thread count, so keep it fixed
MIN_FREE_GB=${MIN_FREE_GB:-40}   # one sample needs about 21 GB while it is unpacked
mkdir -p "$out/sketches" "$out/tmp"

while read -r url; do
  n=$(sed -E 's/.*sample_([0-9]+)_reads.*/\1/' <<<"$url")
  id=$prefix$n
  if compgen -G "$out/sketches/$id.*sylsp" >/dev/null; then echo "$id: already sketched"; continue; fi
  rm -rf "$out/tmp"/*
  free=$(df -g "$out" | awk 'NR==2{print $4}')
  if (( free < MIN_FREE_GB )); then echo "stopping: only $free GB free, need $MIN_FREE_GB" >&2; exit 1; fi
  curl -sSf --retry 5 --retry-all-errors -C - -o "$out/tmp/reads.tar.gz" "$url"
  tar xzOf "$out/tmp/reads.tar.gz" --include '*reads.fq.gz' | pigz -dc > "$out/tmp/all.fq"
  rm "$out/tmp/reads.tar.gz"
  if [[ $tech == short ]]; then
    seqtk seq -1 "$out/tmp/all.fq" > "$out/tmp/R1.fq" & p1=$!
    seqtk seq -2 "$out/tmp/all.fq" > "$out/tmp/R2.fq"
    wait $p1
    # pairs must line up: same names once the trailing /1 or /2 is removed
    cmp <(awk 'NR%4==1{print substr($1,1,length($1)-2)}' "$out/tmp/R1.fq") \
        <(awk 'NR%4==1{print substr($1,1,length($1)-2)}' "$out/tmp/R2.fq")
    input=(-1 "$out/tmp/R1.fq" -2 "$out/tmp/R2.fq")
  else
    input=(-r "$out/tmp/all.fq")
  fi
  sylph sketch -t $SKETCH_THREADS "${input[@]}" -S "$id" -d "$out/tmp/sketch" 2>>"$out/sylph.log"
  mv "$out/tmp/sketch"/* "$out/sketches/"
  echo "$id: sketched $(date '+%F %T')"
done < "$urls"
rm -rf "$out/tmp"

sylph profile -t $SKETCH_THREADS "$database" "$out/sketches"/*.sylsp -o "$out/sylph.tsv" 2>>"$out/sylph.log"
python "$root/scripts/sylph_to_cami_gtdb.py" "$out/sylph.tsv" \
  "$root/db/sylph-tax/gtdb_r226_metadata.tsv.gz" "$out/submission.profile"
python "$root/scripts/check_profile.py" "$out/submission.profile" --expect "$prefix" "$(grep -c . "$urls")"
(cd "$out" && zip -q -o submission.profile.zip submission.profile)
