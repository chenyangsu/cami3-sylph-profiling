#!/bin/bash
# Score one or more toy profiles with OPAL, the organisers' own scorer.
# Usage: score_opal.sh GOLD_FOLDER OUT_DIR SAMPLE_PREFIX "0 1 2 ..." LABEL=PROFILE [LABEL=PROFILE ...]
# Gold files are taxonomic_profile_N.txt with SampleID N; the prefix is added so that they match the submissions.
set -euo pipefail
gold=$1 out=$2 prefix=$3 samples=$4; shift 4
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$out/input"
keep=" $samples "
: > "$out/input/gold.profile"
for n in $samples; do
  sed -E "s/^@SampleID:.*/@SampleID:$prefix$n/" "$(find "$gold" -name "taxonomic_profile_$n.txt" | head -1)" >> "$out/input/gold.profile"
done
labels=() files=()
for pair in "$@"; do
  label=${pair%%=*} file=${pair#*=}
  awk -v keep="$keep" '/^@SampleID:/{n=$0; sub(/.*_/,"",n); on=index(keep," " n " ")>0; if(on && c)print c}
       /^#CAMI/{c=$0; next} on{print}' "$file" > "$out/input/$label.profile"
  labels+=("$label") files+=("$out/input/$label.profile")
done
"$root/tools/opal-env/bin/python" "$root/tools/opal-env/bin/opal.py" -g "$out/input/gold.profile" "${files[@]}" \
  -l "$(IFS=,; echo "${labels[*]}")" -o "$out/opal" > "$out/opal.log" 2>&1
awk -F'\t' 'NR==1 || $2=="species" || $2=="genus"' "$out/opal/results.tsv" | head -60
