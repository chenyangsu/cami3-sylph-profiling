#!/bin/bash
# Reduce every sample of a CAMI III read set to a sylph sketch, one sample on disk at a time.
# Usage: sketch_samples.sh URL_LIST short|long SAMPLE_PREFIX OUT_DIR
#   URL_LIST       one .../sample_N_reads.tar.gz URL per line
#   SAMPLE_PREFIX  e.g. cami3_human_gut_short_read_sample_
# A stopped run continues where it left off: a sample is skipped only when a finished sketch is in place, because
# sylph writes into tmp/ and the file is moved into sketches/ only after it is complete. A sample whose download
# fails is reported by number and skipped; the others still run, and the script exits non-zero at the end.
# Download URLs are never written to the log. Sketches use -c 50, which any database with a higher -c works with.
# Short reads are interleaved in the archive and are split into R1 and R2 while the archive is being decompressed,
# so the whole interleaved file is never written. Stop with MIN_FREE_GB if the disk gets tight.
set -euo pipefail
urls=$1 tech=$2 prefix=$3 out=$4
root=$(cd "$(dirname "$0")/.." && pwd)
export PATH="$root/${ENV_DIR:-tools/env}/bin:$PATH"
SKETCH_C=50
SKETCH_THREADS=${SKETCH_THREADS:-1}    # sylph's sketch output changes with the thread count, so the default is one
                                       # thread, where it is byte identical run to run; 12 is about 3x faster
MIN_FREE_GB=${MIN_FREE_GB:-40}
# GNU tar (Linux) and bsdtar (macOS) name this differently, and GNU tar matches a bare pattern literally,
# so the member has to be selected explicitly for whichever tar is installed. --exclude keeps macOS
# resource-fork entries out when an archive was packed on a Mac.
if tar --version 2>/dev/null | grep -q GNU; then
  member=(--wildcards '*reads.fq.gz' --exclude '._*')
else
  member=(--include '*reads.fq.gz' --exclude '._*')
fi
failed=""
tmp="$out/tmp"
mkdir -p "$out/sketches" "$tmp"

while read -r url || [ -n "$url" ]; do
  n=$(sed -E 's#\?.*$##; s#.*sample_([0-9]+)(_reads)?\.(fq|tar)\.gz.*#\1#' <<<"$url")
  id=$prefix$n
  if compgen -G "$out/sketches/$id.*sylsp" >/dev/null; then echo "$id: already sketched"; continue; fi
  rm -rf "$tmp/sketch"        # a sketch left half-written by an interrupted run is never reused
  rm -f "$tmp/reads.tar.gz" "$tmp/reads.fq.gz" "$tmp/all.fq" "$tmp/R1.fq" "$tmp/R2.fq" "$tmp/p1" "$tmp/p2"
  free=$(df -Pk "$out" | awk 'NR==2{print int($4/1048576)}')
  if (( free < MIN_FREE_GB )); then echo "stopping: only $free GB free, need $MIN_FREE_GB" >&2; exit 1; fi
  start=$SECONDS
  # curl's own message can quote the URL, so it goes to a file that is not the log and is then thrown away
  # A CAMI read file is a plain gzipped fastq; the toy sets are tar archives of one.
  case $url in *.tar.gz*) got_tar=yes; dl=$tmp/reads.tar.gz;; *) got_tar=no; dl=$tmp/reads.fq.gz;; esac
  code=0
  curl -sSf --retry 5 --retry-all-errors -C - -o "$dl" "$url" 2>"$tmp/curl.err" || code=$?
  if (( code )); then
    echo "$id: DOWNLOAD FAILED (curl exit $code). The link may have expired. Other samples are unaffected." >&2
    rm -f "$dl" "$tmp/curl.err"
    failed="$failed $n"
    continue
  fi
  rm -f "$tmp/curl.err"
  got=$SECONDS size=$(wc -c < "$dl")
  # unpacked stream: straight out of the gzip, or out of the one member of the archive
  if [ "$got_tar" = yes ]; then unpack=(tar xzOf "$dl" "${member[@]}"); else unpack=(cat "$dl"); fi
  if [[ $tech == short ]]; then
    # Split the interleaved stream into the two mates as it is decompressed. Two seqtk readers take the
    # stream through a pair of FIFOs, so the interleaved file is never written: the peak is the archive
    # plus the two mate files, not the archive plus three read files.
    rm -f "$tmp/p1" "$tmp/p2"; mkfifo "$tmp/p1" "$tmp/p2"
    seqtk seq -1 "$tmp/p1" > "$tmp/R1.fq" & mate1=$!
    seqtk seq -2 "$tmp/p2" > "$tmp/R2.fq" & mate2=$!
    "${unpack[@]}" | pigz -dc | tee "$tmp/p1" > "$tmp/p2"
    wait $mate1 $mate2
    rm -f "$tmp/p1" "$tmp/p2"
    # cmp is happy with two empty files, so check that reads actually came out
    [ -s "$tmp/R1.fq" ] && [ -s "$tmp/R2.fq" ] || { echo "$id: the archive produced no reads" >&2; exit 1; }
    # pairs must line up: same names once the trailing /1 or /2 is removed
    cmp <(awk 'NR%4==1{print substr($1,1,length($1)-2)}' "$tmp/R1.fq") \
        <(awk 'NR%4==1{print substr($1,1,length($1)-2)}' "$tmp/R2.fq")
    input=(-1 "$tmp/R1.fq" -2 "$tmp/R2.fq")
  else
    "${unpack[@]}" | pigz -dc > "$tmp/all.fq"
    [ -s "$tmp/all.fq" ] || { echo "$id: the archive produced no reads" >&2; exit 1; }
    input=(-r "$tmp/all.fq")
  fi
  peak=$(du -sk "$tmp" | cut -f1)      # archive plus the unpacked reads, the largest the folder gets
  rm -f "$dl"
  mkdir -p "$tmp/sketch"
  sylph sketch -c $SKETCH_C -t $SKETCH_THREADS "${input[@]}" -S "$id" -d "$tmp/sketch" 2>>"$out/sylph.log"
  mv "$tmp/sketch"/*.sylsp "$out/sketches/"
  rm -f "$tmp/all.fq" "$tmp/R1.fq" "$tmp/R2.fq"
  echo "$id: $((size / 1000000)) MB, download $((got - start)) s, sketch $((SECONDS - got)) s," \
       "peak tmp $((peak / 1048576)) GB, $free GB free at the start, $(date '+%F %T')"
done < "$urls"

if [ -n "${failed// /}" ]; then
  echo "samples not sketched because their download failed:$failed" >&2
  echo "rerun the same command once the links work again; finished samples are skipped" >&2
  exit 3
fi
