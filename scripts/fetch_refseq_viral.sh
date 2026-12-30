#!/bin/bash
# Download every viral genome listed in the CAMI III RefSeq assembly_summary.txt (NCBI, at most 6 transfers at once).
# Rerun to resume: only files that are missing or fail gzip -t are fetched.
set -uo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
summary=$root/db/ncbi/assembly_summary/assembly_summary.txt
out=$root/db/refseq-viral
mkdir -p "$out/genomes"
{ printf 'assembly_accession\ttaxid\tspecies_taxid\torganism_name\tseq_rel_date\tfile_name\n'
  awk -F'\t' -v OFS='\t' '$25=="viral"{p=$20; sub(/\/$/,"",p); n=split(p,a,"/"); print $1,$6,$7,$8,$15,a[n]"_genomic.fna.gz"}' "$summary"; } > "$out/genomes.tsv"
awk -F'\t' '$25=="viral"{p=$20; sub(/\/$/,"",p); n=split(p,a,"/")
  if (p ~ /^https:\/\/ftp\.ncbi\.nlm\.nih\.gov\/genomes\/[A-Za-z0-9_.\/#,()+-]+$/) {u=p; gsub(/#/,"%23",u); f=a[n]; gsub(/#/,"%23",f); print a[n]"_genomic.fna.gz\t" u "/" f "_genomic.fna.gz"}
  else print "skipped odd path: " p > "/dev/stderr"}' "$summary" > "$out/urls.tsv"
for pass in 1 2 3 4 5; do
  free=$(df -Pk "$out" | awk 'NR==2{print int($4/1048576)}')    # -Pk works on both macOS and Linux
  (( free < ${MIN_FREE_GB:-20} )) && { echo "stopping: $free GB free, need ${MIN_FREE_GB:-20}"; exit 1; }
  (cd "$out/genomes" && find . -name '*.fna.gz' -print0 | xargs -0 -P 8 -n 50 sh -c 'for f; do gzip -t "$f" 2>/dev/null || rm -f "$f"; done' sh)
  while IFS=$'\t' read -r f u; do [ -s "$out/genomes/$f" ] || printf 'url = "%s"\noutput = "%s"\n' "$u" "$out/genomes/$f"; done < "$out/urls.tsv" > "$out/todo.cfg"
  n=$(grep -c '^url' "$out/todo.cfg"); echo "pass $pass: $n to fetch $(date +%T)"
  (( n == 0 )) && break
  curl -sSf --parallel --parallel-max 6 --retry 5 --retry-delay 2 --connect-timeout 30 -K "$out/todo.cfg" 2>&1 | sort | uniq -c | sort -rn | head -10
done
cut -f6 "$out/genomes.tsv" | tail -n +2 | sed "s#^#$out/genomes/#" > "$out/genomes.list"
rm -f "$out/todo.cfg"
