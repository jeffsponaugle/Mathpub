#!/bin/bash
# usage: campaign.sh PART N1 [N2 ...]   (PART = 0/2 or 1/2); one NUMA-pinned worker per socket
cd "$(dirname "$0")"
PART=$1; shift
W0='A086832_G0=16 OMP_NUM_THREADS=32 OMP_PROC_BIND=close OMP_PLACES=threads numactl --cpunodebind=0 --membind=0 ./a086832_16'
W1='A086832_G0=16 OMP_NUM_THREADS=32 OMP_PROC_BIND=close OMP_PLACES=threads numactl --cpunodebind=1 --membind=1 ./a086832_16'
for N in "$@"; do
    python3 run.py "$N" --w 16 --extra 2 --hmax 13 --part "$PART" --workers "$W0|$W1" > "log$N.txt" 2>&1
done
