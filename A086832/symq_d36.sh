#!/bin/bash
# math3: after n = 33..34, compute only D(36) (math2 does R90 and R180)
cd "$(dirname "$0")"
while pgrep -f "[s]ymrun.py 33 34" > /dev/null; do sleep 30; done
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_SCHEDULE=static
exec python3 symrun.py 36 36 --only D > sym36_D.log 2>&1
