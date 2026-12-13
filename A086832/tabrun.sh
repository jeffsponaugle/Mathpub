#!/bin/bash
# usage: tabrun.sh PART KMIN KMAX D  -- table sweeps for widths KMIN..KMAX, one NUMA-pinned worker per socket
cd "$(dirname "$0")"
PART=$1; KMIN=$2; KMAX=$3; D=$4
mk() {
    local T=$(numactl --hardware | awk -v n="$1" '$1=="node" && $2==n && $3=="cpus:" {print NF-3}')
    echo "A086832_G0=16 OMP_NUM_THREADS=$T OMP_PROC_BIND=close OMP_PLACES=threads numactl --cpunodebind=$1 --membind=$1 ./a086832_16t"
}
exec python3 table.py run "$D" --kmin "$KMIN" --kmax "$KMAX" --w 16 --part "$PART" --workers "$(mk 0)|$(mk 1)" > "logtab_${KMIN}_${KMAX}.txt" 2>&1
