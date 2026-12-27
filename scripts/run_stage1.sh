#!/bin/bash
# One sylph call over all databases. One thread by default: sylph's output is byte-identical
# run to run at -t 1 and not at more, and 36 samples still take about 10 minutes. Usage: run_stage1.sh OUT.tsv SKETCH_FOLDER "0 1 2 ..." DATABASE [DATABASE ...]
# Toy holdout samples are refused unless ALLOW_HOLDOUT=yes.
set -euo pipefail
out=$1 folder=$2 samples=$3; shift 3
cd "$(dirname "$0")/.."
sketches=()
for n in $samples; do
  if [[ $folder == *toy* && ${ALLOW_HOLDOUT:-no} != yes ]]; then
    case " 0 1 2 7 3 5 4 8 6 19 " in *" $n "*) ;; *) echo "sample $n is holdout, refusing" >&2; exit 2;; esac
  fi
  sketches+=($(ls "$folder"/*_sample_"$n".*sylsp))
done
mkdir -p "$(dirname "$out")"
# Write to a temporary name and move it into place only when sylph succeeds, so a profile that was
# interrupted is never mistaken for a finished one.
"${ENV_DIR:-tools/env}/bin/sylph" profile -t "${THREADS:-1}" "$@" "${sketches[@]}" -o "$out.partial" \
  2> "${out%.tsv}.log"
mv "$out.partial" "$out"
