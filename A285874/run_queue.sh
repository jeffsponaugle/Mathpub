#!/bin/bash
# One machine's share of the work: SEEDS=1 on the M4 Max, SEEDS=2 on the M5 Pro.
# Start:  SEEDS=1 HASH=8192 nohup caffeinate -i ./run_queue.sh > runs/queue.out 2>&1 &
# Stop:   pkill -f run_queue.sh; pkill -f extend.sh; pkill -x perft; pkill -x naive
#
# Runs jobs_quick.txt, then (with NAIVE=1) the A285877 a(7) per-first-move cross-check by
# perft and by naive, then jobs_long.txt.
# Env:     SEEDS and HASH, passed to extend.sh; NAIVE=1 to include the naive check.
# Output:  the run logs (see extend.sh); runs/nopawns_d7_divide_fast.txt and
#          runs/nopawns_d7_divide_naive.txt.
# Failure modes: stops if a quick job fails. The naive check is skipped once its output
#          has a total line, and a failed perft or naive run there is not detected.
#          Restarting is safe; everything resumes or skips what is done.
cd "$(dirname "$0")" || exit 1
./extend.sh jobs_quick.txt || exit 1
if [ "${NAIVE:-0}" = 1 ] && ! grep -q "^total:" runs/nopawns_d7_divide_naive.txt 2>/dev/null; then
  nice -n 10 ./perft --variant nopawns --depth 7 --divide --hash "${HASH:-8192}" > runs/nopawns_d7_divide_fast.txt
  nice -n 10 ./naive "rnbqkbnr/8/8/8/8/8/8/RNBQKBNR w KQkq - 0 1" 7 "$(getconf _NPROCESSORS_ONLN)" > runs/nopawns_d7_divide_naive.txt
fi
./extend.sh jobs_long.txt
