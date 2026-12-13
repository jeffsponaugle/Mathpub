#!/bin/bash
# usage: launch37.sh NODE PART   -- one NUMA-local worker (whole socket) running part PART of n=37
cd "$(dirname "$0")"
NODE=$1; PART=$2
T=$(numactl --hardware | awk -v n="$NODE" '$1=="node" && $2==n && $3=="cpus:" {print NF-3}')
W="A086832_G0=16 OMP_NUM_THREADS=$T OMP_PROC_BIND=close OMP_PLACES=threads numactl --cpunodebind=$NODE --membind=$NODE ./a086832_16"
exec python3 run.py 37 --w 16 --extra 2 --hmax 13 --part "$PART" --workers "$W" > "log37_${PART%/*}.txt" 2>&1
