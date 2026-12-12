#!/bin/sh
# vm_run2.sh -- extra n = 17 runs that switch off one frame rule at a time, at full size.
# (vm_run.sh covers the bounds: "fast" against "pure".)  Run after vm_run.sh, same folder.
#
#   nokey  : L is any line (no "L maximises the key" rule), one rotation/reflection per orbit
#   allrot : every rotation and reflection of the class sizes around L is searched, key 3,0,7
# Both use the extra bounds (-fast); expected: the same classes as every other run.
set -e
THREADS=${THREADS:-$(nproc)}
mkdir -p results
for T in 10 11; do
  ./a003034_verify 17 $T -t "$THREADS" -fast -key 0,0,0 > results/n17_T${T}_fast_nokey_vm.out
  head -2 results/n17_T${T}_fast_nokey_vm.out
  ./a003034_verify 17 $T -t "$THREADS" -fast -key 3,0,7 -allrot > results/n17_T${T}_fast_allrot_vm.out
  head -2 results/n17_T${T}_fast_allrot_vm.out
done
echo done2
