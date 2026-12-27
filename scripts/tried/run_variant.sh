#!/bin/bash
# Profile the TUNING samples of the toy set with one sylph call, convert, check and score.
# Usage: run_variant.sh LABEL "0 1 2 ..." r226|r232 "EXTRA_DATABASES" ["EXTRA SYLPH OPTIONS"]
# Refuses holdout samples (9 12 10 15 11 13 14 16 17 18).
set -euo pipefail
label=$1 samples=$2 release=$3 extra=$4 options=${5:-}
cd "$(dirname "$0")/.."
export PATH="$PWD/tools/env/bin:$PATH"
sketches=()
for n in $samples; do
  case " 0 1 2 7 3 5 4 8 6 19 " in *" $n "*) ;; *) echo "sample $n is holdout, refusing" >&2; exit 2;; esac
  sketches+=(results/toy_short/sketches/cami3_toy_human_gut_short_read_sample_$n.paired.sylsp)
done
out=results/toy_tuning/n$(wc -w <<<"$samples" | tr -d ' ')/$label
mkdir -p "$out"
start=$SECONDS
sylph profile -t 6 $options db/gtdb-$release-c200-dbv2.syl2db $extra "${sketches[@]}" -o "$out/sylph.tsv" 2> "$out/sylph.log"
echo "$label: sylph $((SECONDS - start)) s" > "$out/summary.txt"
python scripts/sylph_to_cami_ncbi.py "$out/sylph.tsv" db/ncbi/taxdump_2025-08-01 "$out/$label.profile" --drop-unplaced \
  --map db/gtdb-$release/ncbi_map.tsv db/ncbi/refseq_map.tsv db/refseq-viral/genomes.tsv 2>> "$out/summary.txt"
python scripts/check_profile_ncbi.py "$out/$label.profile" db/ncbi/taxdump_2025-08-01 >> "$out/summary.txt"
python scripts/score_toy.py data/toy/short_gold "$out/$label.profile" >> "$out/summary.txt"
cat "$out/summary.txt"
