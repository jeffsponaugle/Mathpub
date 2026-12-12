#!/bin/sh
# vm_run.sh -- the heavier n = 17 runs of the A003034 cross-check, for a many-core VM.
# Run on jeff-model3 (44 vCPUs) on 2026-11-09 after Jeff made it available; the log is
# results/vm_run.log.  To repeat:
#
#   scp a003034_verify.c vm_run.sh Jeff.Sponaugle@jeff-model3:a003034_verify/
#   ssh Jeff.Sponaugle@jeff-model3 'cd a003034_verify && nohup sh vm_run.sh > vm_run.log 2>&1 &'
#
# What it runs (THREADS defaults to all cores):
#   pure  = only the Euler bound + frame rules (no extra bounds at all)
#   fast  = all extra bounds
# Measured on jeff-model3 (44 threads): fast (17,9/10/11) 1.6 / 9.7 / 60 s;
# pure (17,9) 3.5e9 nodes / 21 s, (17,10) 2.6e10 / 135 s, (17,11) 1.7e11 / 831 s.
set -e
THREADS=${THREADS:-$(nproc)}
cc -O2 -Wall -o a003034_verify a003034_verify.c -lpthread
mkdir -p results
./a003034_verify -selftest -t "$THREADS" | tail -3
for T in 9 10 11; do
  ./a003034_verify 17 $T -t "$THREADS" -fast -key 3,0,7 > results/n17_T${T}_fast_vm.out
  head -2 results/n17_T${T}_fast_vm.out
done
for T in 9 10 11; do
  ./a003034_verify 17 $T -t "$THREADS" > results/n17_T${T}_pure_vm.out
  head -2 results/n17_T${T}_pure_vm.out
done
echo done
