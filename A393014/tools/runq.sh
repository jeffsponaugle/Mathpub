#!/bin/bash
# runq.sh B1,B2 L n tag bin [dbpal args...]
#
# Runs parts of one length, split n ways with --part, from a queue file: results/<tag>.queue holds
# one part number per line and is popped from the top, so it can be edited at any time to rebalance
# work between machines (move lines from one machine's queue to another's).  Stops when the queue
# is empty or when results/<tag>.stop exists (checked between parts, so the current part finishes).
# A part that writes no log record (failed or killed) goes back to the top of the queue, and the
# queue is abandoned (exit 1, results/<tag>.failed), so a broken binary cannot pop every part.
# Output: results/<tag>.progress (start/end lines), results/<tag>.tsv (hits), results/<tag>.jsonl
# (log records, one per finished part, with the plan), results/<tag>.err (verbose dbpal output).
#
# Every machine must plan identically: same dbpal planner and the same dbpal args (e.g. --mem);
# compare `bin plan -b B1,B2 --Lmin L --Lmax L --part 0/n [args]` across machines first.
#
# Example (bases 2,3, length 121 in 64 parts, 4-limb build, 24 GB plan budget):
#   seq 0 17 > results/L121.queue
#   nohup tools/runq.sh 2,3 121 64 L121 ./dbpal4 --mem 24 > /dev/null 2>&1 &
cd "${DBPAL_DIR:-$(dirname "$0")/..}" || exit 1
bases=$1; L=$2; n=$3; tag=$4; bin=$5; shift 5
q=results/$tag.queue
while [ ! -e results/$tag.stop ]; do
  i=$(head -1 $q 2>/dev/null)
  [ -z "$i" ] && break
  tail -n +2 $q > $q.tmp && mv $q.tmp $q
  echo "$(date '+%F %T') start part $i/$n" >> results/$tag.progress
  before=$(cat results/$tag.jsonl 2>/dev/null | wc -l)
  $bin search -b $bases --Lmin $L --Lmax $L --part $i/$n --algo v2 -v --out results/$tag.tsv --log results/$tag.jsonl "$@" 2>> results/$tag.err
  rc=$?  # (before $(date) resets $?)
  echo "$(date '+%F %T') end part $i/$n rc=$rc" >> results/$tag.progress
  if [ "$(cat results/$tag.jsonl 2>/dev/null | wc -l)" -le "$before" ]; then
    # no log record: the part failed or was killed.  Put it back and abandon this queue (a broken
    # binary or plan would otherwise pop every part in seconds); results/<tag>.failed marks it.
    { echo "$i"; cat $q 2>/dev/null; } > $q.tmp && mv $q.tmp $q
    touch results/$tag.failed
    echo "$(date '+%F %T') part $i/$n wrote no log record: requeued, QUEUE ABANDONED (see $tag.err)" >> results/$tag.progress
    exit 1
  fi
done
echo "$(date '+%F %T') QUEUE DONE" >> results/$tag.progress
