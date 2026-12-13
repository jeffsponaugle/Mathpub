#!/bin/bash
# Symmetry-free reruns (-nosym: every pattern is stored as it is, instead of together with its
# mirror image), on math2 and math3 (2026-11-13).  All other runs share the mirror-symmetry code,
# so comparing the layers of the two row steps cannot catch a fault there; these runs do not use
# it.  Everything stays in memory (no layer files).  Every question must be answered no:
#   bash run_nosym_m23.sh open     on math2: 13 x 13 paths with >= 114 moves?  then 12 x 12 with >= 95?
#   bash run_nosym_m23.sh closed   on math3: 14 x 14 closed tours with >= 127 moves?  then 13 x 13
#                                  with >= 107?  and 12 x 12 with >= 87?
# The memory of the solver is sampled once a minute into logs/mem_nosym_MODE.log.
cd ~/src/math/A003192
MODE=$1
case "$MODE" in open|closed) ;; *) echo "usage: bash run_nosym_m23.sh open|closed"; exit 2;; esac
run() {   # binary  cols  rows  kind  target
  local name=${2}x${3}_${4}_T${5}_nosym
  echo "$(date -u)  $name"
  numactl --interleave=all ./$1 $2 $3 $4 -nosym -T $5 > results/$name.txt 2> logs/$name.log
  echo "  exit code $?: $(cat results/$name.txt)"
}
( while sleep 60; do echo "$(date -u +%H:%M:%S) $(ps -o rss= -C uk,uk14 | awk '{s += $1} END {printf "%.1f GiB", s / 1048576}')"; done ) > logs/mem_nosym_$MODE.log &
ML=$!
echo "start $(date -u)"
if [ "$MODE" = open ]; then
  run uk 13 13 open 114
  run uk 12 12 open 95
else
  run uk14 14 14 closed 127
  run uk 13 13 closed 107
  run uk 12 12 closed 87
fi
kill $ML
echo "largest memory sample of the solver: $(sort -k2 -n logs/mem_nosym_$MODE.log | tail -1)"
echo "end $(date -u)"
