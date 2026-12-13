#!/bin/bash
# usage: tabrun2.sh PART KMIN KMAX D -- one worker spanning both sockets (array larger than one NUMA node);
# picks interleaved vs static first-touch placement by a quick benchmark
cd "$(dirname "$0")"
PART=$1; KMIN=$2; KMAX=$3; D=$4
T=$(nproc)
WI="A086832_G0=16 OMP_NUM_THREADS=$T numactl --interleave=all ./a086832_16t"
WS="A086832_G0=16 OMP_NUM_THREADS=$T OMP_SCHEDULE=static OMP_PLACES=cores OMP_PROC_BIND=close ./a086832_16t"
TI=$(eval "$WI 32 0 32749" | awk '{print $5}')
TS=$(eval "$WS 32 0 32749" | awk '{print $5}')
if awk -v a="$TS" -v b="$TI" 'BEGIN { exit !(a < b) }'; then W=$WS; else W=$WI; fi
echo "n=32 interleave ${TI}s, static ${TS}s -> $W" > bench_numa.txt
exec python3 table.py run "$D" --kmin "$KMIN" --kmax "$KMAX" --w 16 --part "$PART" --workers "$W" > "logtab_${KMIN}_${KMAX}.txt" 2>&1
