#!/bin/bash
# Studio queue: seed-1 confirmations, the independent naive-engine check of A285877 a(7),
# then the full A285874 a(13) verification run.
#
# Usage:   nohup caffeinate -i ./studio_chain.sh > runs/studio_chain.out 2>&1 &
# Output:  the run logs of jobs_confirm.txt (see extend.sh);
#          runs/nopawns_d7_divide_{fast,naive}.txt; then verify_a13.sh's run.
# Failure modes: each step starts even if the previous one failed. The two divide steps
#          are skipped once their files have a total line. A failed run there leaves a
#          file without one, so it is retried on the next start.
cd "$(dirname "$0")" || exit 1
SEEDS=1 HASH=24576 ./extend.sh jobs_confirm.txt
while pgrep -x perft > /dev/null; do sleep 30; done
grep -q "^total:" runs/nopawns_d7_divide_fast.txt 2>/dev/null ||
  nice -n 10 ./perft --variant nopawns --depth 7 --divide --hash 8192 > runs/nopawns_d7_divide_fast.txt
grep -q "^total:" runs/nopawns_d7_divide_naive.txt 2>/dev/null ||
  nice -n 10 ./naive "rnbqkbnr/8/8/8/8/8/8/RNBQKBNR w KQkq - 0 1" 7 24 > runs/nopawns_d7_divide_naive.txt
./verify_a13.sh
