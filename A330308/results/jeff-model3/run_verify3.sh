#!/bin/sh
# Verification of A330309 a(14) = 4466753957477359 (Oct 19 2026): independent recomputation of
# the four sums over [2.2e15+1, 4466753957477359] (IFMA kernel, p^p re-checked against the reference
# on every 256th prime); the other pieces run on jeff-model1 and jeff-model2.  Then the paused
# sequential scan of all four sums resumes from its checkpoint (lo = 5703674500000001).
cd "$(dirname "$0")"
./a330308 totals 2200000000000001 4466753957477359 -X 256 -S vt3.state -i 300 > vt3_2.2e15_p.txt 2> vt3_2.2e15_p.log
echo "vt3 exit $? $(date)" >> run.log
./a330308 scan 1e16 -S a330308.state -i 300 > scan_all4_resume.txt 2> scan_all4_resume.log
echo "all4 resume exit $? $(date)" >> run.log
