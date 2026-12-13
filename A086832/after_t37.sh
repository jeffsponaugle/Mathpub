#!/bin/bash
# math1: after its share of the width-37 sweep, run a(38) (512 GiB: one worker on both sockets)
cd "$(dirname "$0")"
while pgrep -f "[t]able.py run 74 --kmin 37" > /dev/null; do sleep 30; done
T=$(nproc)
WI="A086832_G0=16 OMP_NUM_THREADS=$T numactl --interleave=all ./a086832_16t"
WS="A086832_G0=16 OMP_NUM_THREADS=$T OMP_SCHEDULE=static OMP_PLACES=cores OMP_PROC_BIND=close ./a086832_16t"
TI=$(eval "$WI 32 0 32749" | awk '{print $5}')
TS=$(eval "$WS 32 0 32749" | awk '{print $5}')
if awk -v a="$TS" -v b="$TI" 'BEGIN { exit !(a < b) }'; then W=$WS; else W=$WI; fi
echo "n=32 interleave ${TI}s, static ${TS}s -> $W" > bench_numa38.txt
exec python3 run.py 38 --w 16 --extra 2 --hmax 13 --credit-bits 183 --workers "$W" > log38.txt 2>&1
