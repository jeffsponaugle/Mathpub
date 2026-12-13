#!/bin/bash
# math2/math3: after their width-37 share, n=38 residues modulo small coprime moduli (8-bit, 256 GiB)
cd "$(dirname "$0")"
PART=$1
while pgrep -f "[t]able.py run 74 --kmin 37" > /dev/null; do sleep 30; done
W="A086832_G0=16 OMP_NUM_THREADS=$(nproc) OMP_SCHEDULE=static OMP_PLACES=cores OMP_PROC_BIND=close ./a086832_8"
exec python3 run.py 38 --w 8 --moduli 128,127,125,121,113,109,107,103,101,97,89,83,81,79,73,71,67,61,59,53,49,47,43,41,37,31,29,23,19,17,13 --part "$PART" --workers "$W" > log38_8.txt 2>&1
