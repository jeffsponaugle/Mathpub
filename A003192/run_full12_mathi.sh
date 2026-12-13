#!/bin/bash
# The 12 x 12 paths without any pruning (-full: the exact dynamic program alone, with no bound
# at all) on mathi, everything in memory; started 2026-11-25 at the user's request.  It must
# give 94 (A003192's a(12), found with pruning).  About 88 billion states in the widest row at
# about 25 bytes each, so some 2.0 TiB of mathi's 3.9 TiB, and about 2.3e13 leaves: 4.5 to 6
# days on this machine.  A 9 x 9 board comes first as a test (47); a wrong value there stops
# the script.  The memory of the solver is sampled once a minute into logs/mem_full_open12.log.
#   bash run_full12_mathi.sh
cd ~/src/math/A003192
run() {   # cols rows kind expected
  local name=${1}x${2}_${3}_full
  echo "$(date -u)  $name (must give $4)"
  numactl --interleave=all ./uk $1 $2 $3 -full > results/$name.txt 2> logs/$name.log
  echo "  exit code $?: $(cat results/$name.txt)"
  grep -q "max = $4 " results/$name.txt
}
( while sleep 60; do echo "$(date -u '+%m-%d %H:%M:%S') $(ps -o rss= -C uk | awk '{s += $1} END {printf "%.1f GiB", s / 1048576}')"; done ) > logs/mem_full_open12.log &
ML=$!
echo "start $(date -u)"
run 9 9 open 47 && run 12 12 open 94
kill $ML
echo "largest memory sample of the solver: $(sort -k3,3 -n logs/mem_full_open12.log | tail -n 1)"
echo "end $(date -u)"
