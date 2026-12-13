#!/bin/bash
# math1: at the next prime boundary, restart the a(38) driver with the larger credit (8-bit moduli <= 251)
cd "$(dirname "$0")"
N0=$(grep -c "^38 0 " residues.txt)
while [ "$(grep -c "^38 0 " residues.txt)" -le "$N0" ]; do sleep 5; done
pkill -f "[r]un.py 38"; sleep 1; pkill -f "[a]086832_16t 38"; sleep 2
W="A086832_G0=16 OMP_NUM_THREADS=$(nproc) OMP_SCHEDULE=static OMP_PLACES=cores OMP_PROC_BIND=close ./a086832_16t"
exec python3 run.py 38 --w 16 --extra 2 --hmax 13 --credit-bits 356 --workers "$W" > log38b.txt 2>&1
