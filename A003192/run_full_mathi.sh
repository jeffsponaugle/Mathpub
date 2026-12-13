#!/bin/bash
# Runs without any pruning (-full: the exact dynamic program alone, with no bound at all) on
# mathi (2026-11-14), everything in memory: 13 x 13 closed tours, which must give 106
# (A157416's a(13), found with pruning).  About 28 billion states in the widest row at about
# 25 bytes each, so some 0.7 TB of mathi's 4 TB.  A 9 x 9 board comes first as a test (42); a
# wrong value there stops the script.  The memory of the solver is sampled once a minute into
# logs/mem_full_closed13.log.
#   bash run_full_mathi.sh
cd ~/src/math/A003192
run() {   # cols rows kind expected
  local name=${1}x${2}_${3}_full
  echo "$(date -u)  $name (must give $4)"
  numactl --interleave=all ./uk $1 $2 $3 -full > results/$name.txt 2> logs/$name.log
  echo "  exit code $?: $(cat results/$name.txt)"
  grep -q "max = $4 " results/$name.txt
}
( while sleep 60; do echo "$(date -u +%H:%M:%S) $(ps -o rss= -C uk | awk '{s += $1} END {printf "%.1f GiB", s / 1048576}')"; done ) > logs/mem_full_closed13.log &
ML=$!
echo "start $(date -u)"
run 9 9 closed 42 && run 13 13 closed 106
kill $ML
echo "largest memory sample of the solver: $(sort -k2 -n logs/mem_full_closed13.log | tail -1)"
echo "end $(date -u)"
