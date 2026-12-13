#!/bin/bash
# Brute-force chunk worker for the full check of all x <= 140729946996736.
#
# usage: scripts/bfworker.sh KIND LO HI CHUNK [THREADS]      (run from ~/A076495)
#   KIND  gpu (cuda/gsieve) or cpu (bin/bfsieve)
#   Chunks [LO + i*CHUNK, LO + (i+1)*CHUNK - 1] (the last one ends at HI) are claimed
#   with mkdir in runs/bf/claims (atomic), so a GPU and a CPU worker on the same
#   machine share the range.  Results: runs/bf/out/<chunk>.txt ("n count min_x hash").
#   A finished chunk is never redone; a failed one releases its claim and the worker stops.
#   Stop after the current chunk: touch runs/bf/STOP
set -u
cd "$(dirname "$0")/.."
kind=$1 LO=$2 HI=$3 CH=$4 THR=${5:-18}
mkdir -p runs/bf/claims runs/bf/out
log=runs/bf/worker.log
echo "$(date '+%F %T') $(hostname) $kind start [$LO, $HI] chunk $CH" >> $log
i=0
while :; do
  lo=$(( LO + i * CH ))
  [ $lo -gt $HI ] && break
  hi=$(( lo + CH - 1 ))
  [ $hi -gt $HI ] && hi=$HI
  name=$(printf "c%05d_%d_%d" $i $lo $hi)
  i=$(( i + 1 ))
  [ -e runs/bf/STOP ] && { echo "$(date '+%F %T') $kind STOP file" >> $log; exit 0; }
  [ -s runs/bf/out/$name.txt ] && continue
  mkdir runs/bf/claims/$name 2> /dev/null || continue
  t0=$(date +%s)
  if [ $kind = gpu ]; then
    ./cuda/gsieve --lo $lo --hi $hi --nmax 1000 > runs/bf/out/$name.part 2> runs/bf/out/$name.err
  else
    ./bin/bfsieve --lo $lo --hi $hi --nmax 1000 --threads $THR > runs/bf/out/$name.part 2> runs/bf/out/$name.err
  fi
  rc=$?
  if [ $rc -eq 0 ] && grep -q '^# n count' runs/bf/out/$name.part; then
    mv runs/bf/out/$name.part runs/bf/out/$name.txt
    echo "$(date '+%F %T') $kind done $name $(( $(date +%s) - t0 ))s" >> $log
  else
    echo "$(date '+%F %T') $kind FAILED $name rc=$rc" >> $log
    rmdir runs/bf/claims/$name
    exit 1
  fi
done
echo "$(date '+%F %T') $kind finished" >> $log
