#!/bin/bash
# runlens.sh tag bin [dbpal args...]
#
# Runs whole lengths from a queue file: results/<tag>.queue holds one "B1,B2 L [binary]" per line
# and is popped from the top, so it can be edited at any time.  For lengths that cannot be split with
# --part (the table method: bases with a common factor) and for any other whole-length queue; split
# lengths use runq.sh.  The binary on a line overrides bin (e.g. ./dbpal4 beyond ~10^54).
# Stops when the queue is empty or when results/<tag>.stop exists (checked between lengths, so the
# current length finishes).  A length that writes no log record (failed or killed) goes back to the
# top of the queue, and the queue is abandoned (exit 1, results/<tag>.failed).
# Output: results/<tag>.progress (start/end lines), results/<tag>.tsv (hits), results/<tag>.jsonl
# (log records, one per finished length), results/<tag>.err (verbose dbpal output).
#
# Example (bases 10,12 lengths 50 and 51, then bases 10,14 length 47):
#   printf "10,12 50\n10,12 51\n10,14 47\n" > results/b10v1.queue
#   nohup tools/runlens.sh b10v1 ./dbpal4 > /dev/null 2>&1 &
cd "${DBPAL_DIR:-$(dirname "$0")/..}" || exit 1
tag=$1; bin=$2; shift 2
extra=("$@")
q=results/$tag.queue
while [ ! -e results/$tag.stop ]; do
  line=$(head -1 $q 2>/dev/null)
  [ -z "$line" ] && break
  tail -n +2 $q > $q.tmp && mv $q.tmp $q
  read -r bases L b _ <<< "$line"
  [ -z "$b" ] && b=$bin
  echo "$(date '+%F %T') start $bases L=$L ($b)" >> results/$tag.progress
  before=$(cat results/$tag.jsonl 2>/dev/null | wc -l)
  $b search -b $bases --Lmin $L --Lmax $L -v --out results/$tag.tsv --log results/$tag.jsonl "${extra[@]}" 2>> results/$tag.err
  rc=$?  # (before $(date) resets $?)
  echo "$(date '+%F %T') end $bases L=$L rc=$rc" >> results/$tag.progress
  if [ "$(cat results/$tag.jsonl 2>/dev/null | wc -l)" -le "$before" ]; then
    # no log record: the length failed or was killed; put it back and abandon the queue
    { echo "$line"; cat $q 2>/dev/null; } > $q.tmp && mv $q.tmp $q
    touch results/$tag.failed
    echo "$(date '+%F %T') $bases L=$L wrote no log record: requeued, QUEUE ABANDONED (see $tag.err)" >> results/$tag.progress
    exit 1
  fi
done
echo "$(date '+%F %T') QUEUE DONE" >> results/$tag.progress
