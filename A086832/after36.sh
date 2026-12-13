#!/bin/bash
# usage: after36.sh PART  -- wait for campaign.sh to finish, pick the faster two-socket setup,
# then run part PART of n=37 with one worker spanning both sockets (256 GiB > one NUMA node)
cd "$(dirname "$0")"
PART=$1
while pgrep -f campaign.sh > /dev/null; do sleep 30; done
WI='A086832_G0=16 OMP_NUM_THREADS=64 numactl --interleave=all ./a086832_16n'
WS='A086832_G0=16 OMP_NUM_THREADS=64 OMP_SCHEDULE=static OMP_PLACES=cores OMP_PROC_BIND=close ./a086832_16n'
TI=$(eval "$WI 32 0 32749" | awk '{print $5}')
TS=$(eval "$WS 32 0 32749" | awk '{print $5}')
if awk -v a="$TS" -v b="$TI" 'BEGIN { exit !(a < b) }'; then W=$WS; else W=$WI; fi
echo "n=32 interleave ${TI}s, static ${TS}s -> $W" > bench_numa.txt
exec python3 run.py 37 --w 16 --extra 2 --hmax 13 --part "$PART" --workers "$W" > "log37_${PART%/*}.txt" 2>&1
