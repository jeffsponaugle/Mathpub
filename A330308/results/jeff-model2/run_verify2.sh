#!/bin/sh
# Verification of A330309 a(14) = 4466753957477359 (Oct 19 2026): independent recomputation of
# the four sums over [1e15+1, 2.2e15] (IFMA kernel, p^p re-checked against the reference on
# every 256th prime); the other pieces run on jeff-model1 and jeff-model3.  Then the paused hunt resumes.
cd "$(dirname "$0")"
./a330308 totals 1000000000000001 2.2e15 -X 256 -S vt2.state -i 300 > vt2_1e15_2.2e15.txt 2> vt2_1e15_2.2e15.log
echo "vt2 exit $? $(date)" >> run.log
./a330308 scan 2e16 -P 0 -S s123d.state -i 300 -r 13 > scan_s123_1e16b.txt 2> scan_s123_1e16b.log
echo "s123d resume exit $? $(date)" >> run.log
