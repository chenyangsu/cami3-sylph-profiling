#!/bin/bash
# Convert a sylph TSV to a CAMI profile, check it and score it against the toy gold standards.
# Usage: convert_score.sh IN.tsv LABEL OUT_DIR GTDB_FOLDER GOLD_FOLDER [TAXDUMP]
set -euo pipefail
in=$1 label=$2 out=$3 gtdb=$4 gold=$5 taxdump=${6:-db/ncbi/taxdump_2025-08-01}
cd "$(dirname "$0")/.."
mkdir -p "$out"
tools/env/bin/python scripts/sylph_to_cami_ncbi.py "$in" "$taxdump" "$out/$label.profile" --drop-unplaced \
  --map "$gtdb/ncbi_map.tsv" db/ncbi/refseq_map.tsv db/refseq-viral/genomes.tsv db/human/map.tsv > "$out/$label.summary" 2>&1
tools/env/bin/python scripts/check_profile_ncbi.py "$out/$label.profile" "$taxdump" >> "$out/$label.summary"
tools/env/bin/python scripts/score_toy.py "$gold" "$out/$label.profile" >> "$out/$label.summary"
sed -n '/^rank/,$p' "$out/$label.summary"
