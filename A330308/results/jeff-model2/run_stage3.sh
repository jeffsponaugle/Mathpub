#!/bin/sh
# Overnight plan (Oct 16 2026): when stage 2 (all four sums to 1e15, run_1e15.sh) is done,
# keep the sequential scan of all four sums going from the same checkpoint toward 1e16 --
# the sum of p^p (A330309 a(14)) can only be extended this way.
cd "$(dirname "$0")"
while ! grep -q "stage 2 exit" run.log; do sleep 60; done
./a330308 scan 1e16 -S a330308.state -i 300 > scan_1e15_1e16.txt 2> scan_1e15_1e16.log
echo "stage 3 exit $? $(date)" >> run.log
