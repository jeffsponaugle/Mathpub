#!/bin/bash
# Computes A285874 a(12) twice, with independent Zobrist keys and different task splits,
# then prints both results. Resumable: rerun after an interruption and finished tasks
# are read back from the checkpoints instead of recomputed.
#
# Start:  nohup caffeinate -i ./run_a12.sh > runs/run_a12.out 2>&1 &
# Stop:   pkill -f run_a12.sh; pkill -x perft
#
# Output:  runs/norooks_d12_seed{1,2}.{log,ckpt}; the two "perft(12) = ..." lines at the end.
# Failure modes: stops at the first failed run (the second run then does not start). The
#          8 GB table must fit in free memory; otherwise the run is about 10x slower.
cd "$(dirname "$0")" || exit 1
# run ARGS...: perft for A285874 a(12) with the common options (8 GB table, nice 10,
# progress every 300 s) plus ARGS, which give the split ply, seed and checkpoint.
run() { nice -n 10 ./perft --variant norooks --depth 12 --hash 8192 --report 300 "$@"; }
run --split 5 --seed 1 --ckpt runs/norooks_d12_seed1.ckpt >> runs/norooks_d12_seed1.log 2>&1 || exit 1
run --split 4 --seed 2 --ckpt runs/norooks_d12_seed2.ckpt >> runs/norooks_d12_seed2.log 2>&1 || exit 1
grep -h "perft(12)" runs/norooks_d12_seed1.log runs/norooks_d12_seed2.log
