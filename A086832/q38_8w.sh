#!/bin/bash
# math2/math3: n=38 residues modulo the primes 131..251 (carry-aware 8-bit build, 256 GiB)
cd "$(dirname "$0")"
W="A086832_G0=16 OMP_NUM_THREADS=$(nproc) OMP_SCHEDULE=static OMP_PLACES=cores OMP_PROC_BIND=close ./a086832_8w"
exec python3 run.py 38 --w 8 --moduli 251,241,239,233,229,227,223,211,199,197,193,191,181,179,173,167,163,157,151,149,139,137,131 --part "$1" --workers "$W" > log38_8w.txt 2>&1
