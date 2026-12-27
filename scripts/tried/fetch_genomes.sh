#!/bin/bash
# Download genomes from NCBI, at most 6 transfers at once. Rerun to resume.
# Usage: fetch_genomes.sh LIST.tsv OUT_DIR      the URL is the last column of LIST.tsv
set -uo pipefail
list=$1 out=$2
mkdir -p "$out"
if awk -F'\t' '{print $NF}' "$list" | grep -qvE '^https://ftp\.ncbi\.nlm\.nih\.gov/genomes/[A-Za-z0-9_./-]+$'; then echo "unexpected URL in $list" >&2; exit 1; fi
for pass in 1 2 3 4 5; do
  (( $(df -Pk "$out" | awk 'NR==2{print int($4/1048576)}') < ${MIN_FREE_GB:-60} )) && { echo "stopping: disk" >&2; exit 1; }
  # check only files that have not passed gzip -t before
  awk -F'\t' '{n=split($NF,a,"/"); print a[n]}' "$list" | sort -u > "$out/.wanted"
  touch "$out/.passed"
  comm -23 "$out/.wanted" <(sort -u "$out/.passed") | while read -r f; do [ -e "$out/$f" ] && printf '%s\0' "$f"; done |
    (cd "$out" && xargs -0 -P 10 -n 20 sh -c 'for f; do if gzip -t "$f" 2>/dev/null; then echo "$f"; else rm -f "$f"; fi; done' sh) >> "$out/.passed"
  awk -F'\t' -v o="$out" 'BEGIN{while((getline l < (o "/.passed"))>0) ok[l]=1} {n=split($NF,a,"/"); if(!(a[n] in ok) && !seen[a[n]]++) printf "url = \"%s\"\noutput = \"%s/%s\"\n",$NF,o,a[n]}' "$list" > "$out/.todo"
  n=$(grep -c '^url' "$out/.todo"); echo "pass $pass: $n to fetch $(date +%T)"
  (( n == 0 )) && { exit 0; }
  curl -sSf --parallel --parallel-max 6 --retry 5 --retry-delay 2 --connect-timeout 30 -K "$out/.todo" 2>&1 | sort | uniq -c | sort -rn | head -5
done
echo "some genomes are still missing" >&2; exit 1
