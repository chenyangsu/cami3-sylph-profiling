#!/bin/bash
# Rebuild the four reference databases and the taxonomy this entry needs, from public files.
# Usage: build_databases.sh [CAMI_SIGNED_URL_FILE]
#   one signed URL per line, from https://cami-challenge.org/reference-databases/ (only assembly_summary.txt
#   is taken from there; it is the file that says which RefSeq genomes the challenge allows)
# Needs about 45 GB of free disk and roughly 1 hour on a 100 Mbit line.
set -euo pipefail
cd "$(dirname "$0")/.."
export PATH="$PWD/${ENV_DIR:-tools/env}/bin:$PATH"
signed=${1:-}

get() {  # get URL PATH [MD5]
  if [ -s "$2" ]; then echo "have $2"
  else curl -sSf --retry 8 --retry-all-errors -C - -o "$2" "$1"; fi
  if [ -n "${3:-}" ]; then
    sum=$(md5 -q "$2" 2>/dev/null || md5sum "$2" | cut -d' ' -f1)
    [ "$sum" = "$3" ] || { echo "md5 of $2 is $sum, expected $3" >&2; exit 1; }
  fi
}

mkdir -p db/ncbi/assembly_summary db/ncbi/taxdump_2026-07-01 db/gtdb-r232 db/refseq-viral db/refseq-fungi db/human

echo "== NCBI taxonomy, the version the challenge uses =="
get https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_archive/taxdmp_2026-07-01.zip \
    db/ncbi/taxdump_2026-07-01/taxdmp_2026-07-01.zip
unzip -o -q db/ncbi/taxdump_2026-07-01/taxdmp_2026-07-01.zip nodes.dmp names.dmp merged.dmp delnodes.dmp \
    -d db/ncbi/taxdump_2026-07-01

echo "== GTDB R232 =="
get https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/bac120_metadata_r232.tsv.gz \
    db/gtdb-r232/bac120_metadata_r232.tsv.gz 0ba4237077b65cfc5556e1d8be797485
get https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/ar53_metadata_r232.tsv.gz \
    db/gtdb-r232/ar53_metadata_r232.tsv.gz 0f51fe6f01b4ccbf0d9bab6c07df87af
get https://storage.googleapis.com/sylph-stuff/gtdb-r232-c200-dbv2.syl2db \
    db/gtdb-r232-c200-dbv2.syl2db 89ad2dbdd532be81c72e78f5d493d78d
python scripts/gtdb_ncbi_map.py db/gtdb-r232/ncbi_map.tsv \
    db/gtdb-r232/bac120_metadata_r232.tsv.gz db/gtdb-r232/ar53_metadata_r232.tsv.gz

echo "== RefSeq fungi (prebuilt by the sylph authors) =="
get https://storage.googleapis.com/sylph-stuff/fungi-refseq-2025-10-11-c200-dbv1.syldb \
    db/refseq-fungi/fungi-refseq-2025-10-11-c200-dbv1.syldb 954d655c282c6b71df5675f113ada5ca

echo "== human T2T-CHM13v2.0 =="
get https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz \
    db/human/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz 5a2c359a054041f405aabb4facaba76d
printf 'GCF_009914755.1\t9606\thuman T2T-CHM13v2.0\n' > db/human/map.tsv
[ -s db/human/human-c200.syldb ] || \
  sylph sketch -t 4 -c 200 -g db/human/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz -o db/human/human-c200

echo "== CAMI assembly_summary.txt, then every RefSeq viral genome in it =="
if [ -n "$signed" ]; then
  grep assembly_summary "$signed" | head -1 | \
    xargs -I{} curl -sSf -C - -o db/ncbi/assembly_summary/assembly_summary.txt "{}"
elif [ ! -s db/ncbi/assembly_summary/assembly_summary.txt ]; then
  echo "assembly_summary.txt is missing: pass a file of signed CAMI URLs" >&2; exit 1
fi
cut -f1,6 db/ncbi/assembly_summary/assembly_summary.txt > db/ncbi/refseq_map.tsv
scripts/fetch_refseq_viral.sh
[ -s db/refseq-viral/viral-c50.syldb ] || \
  sylph sketch -t 12 -c 50 --gl db/refseq-viral/genomes.list -o db/refseq-viral/viral-c50

cat <<'NOTE'

Built. The sketches of the viral and human genomes are made here, so their md5s depend on the sylph
version and thread count and are not checked; the four downloaded databases and the GTDB metadata are.
Expected sizes: gtdb-r232-c200-dbv2.syl2db 20,044,737,329 B; fungi 783,659,265 B; viral-c50 90,094,376 B;
human-c200 97,099,779 B. assembly_summary.txt is a signed CAMI download and changes when they refresh it.
NOTE
