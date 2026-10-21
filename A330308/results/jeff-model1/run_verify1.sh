#!/bin/sh
# Verification of A330309 a(14) = 4466753957477359 (Oct 19 2026): independent recomputation of
# the four sums over [0, 1e15] with the scalar p^p code (this machine has no AVX-512); the other
# pieces run on jeff-model2 and jeff-model3.  Then Lucy at p, then the paused hunt resumes.
cd "$(dirname "$0")"
./a330308 totals 0 1e15 -S vt1.state -i 300 -t 96 > vt1_0_1e15.txt 2> vt1_0_1e15.log
echo "vt1 exit $? $(date)" >> run.log
./a330308 scan 4e16 -P 0 -S s123f.state -i 300 -r 13 -t 96 > scan_s123_2e16b.txt 2> scan_s123_2e16b.log
echo "s123f resume exit $? $(date)" >> run.log
