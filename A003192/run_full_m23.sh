#!/bin/bash
# Runs without any pruning (-full: the exact dynamic program alone, with no bound at all), on
# math2 and math3 (2026-11-14), everything in memory.  They must give the values found with
# pruning.  A 9 x 9 board comes first as a test (47 / 42); a wrong value there stops the script.
#   bash run_full_m23.sh open     on math2: 11 x 11 paths, 76
#   bash run_full_m23.sh closed   on math3: 11 x 11 closed tours, 70; then 12 x 12, 86
# The memory of the solver is sampled once a minute into logs/mem_full_MODE.log.
cd ~/src/math/A003192
MODE=$1
case "$MODE" in open|closed) ;; *) echo "usage: bash run_full_m23.sh open|closed"; exit 2;; esac
run() {   # cols rows kind expected
  local name=${1}x${2}_${3}_full
  echo "$(date -u)  $name (must give $4)"
  numactl --interleave=all ./uk $1 $2 $3 -full > results/$name.txt 2> logs/$name.log
  echo "  exit code $?: $(cat results/$name.txt)"
  grep -q "max = $4 " results/$name.txt
}
( while sleep 60; do echo "$(date -u +%H:%M:%S) $(ps -o rss= -C uk | awk '{s += $1} END {printf "%.1f GiB", s / 1048576}')"; done ) > logs/mem_full_$MODE.log &
ML=$!
echo "start $(date -u)"
if [ "$MODE" = open ]; then
  run 9 9 open 47 && run 11 11 open 76
else
  run 9 9 closed 42 && { run 11 11 closed 70; run 12 12 closed 86; }
fi
kill $ML
echo "largest memory sample of the solver: $(sort -k2 -n logs/mem_full_$MODE.log | tail -1)"
echo "end $(date -u)"
