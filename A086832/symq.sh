#!/bin/bash
# after the a(38) helper run, compute the up-to-symmetry counts for n = $1..$2
cd "$(dirname "$0")"
while pgrep -f "[r]un.py 38" > /dev/null; do sleep 30; done
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_SCHEDULE=static A086832_G0=16
exec python3 symrun.py "$1" "$2" > "sym$1_$2.log" 2>&1
