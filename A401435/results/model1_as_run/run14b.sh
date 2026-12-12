#!/bin/bash
# After the a(14) count and its -T check, on jeff-model1:
#  1. bottom rows at n = 14: transfer matrix against brute force (the build that made the count)
#  2. the build with counts in rings (dev/): selftest, then a(14) modulo the prime 2^61 - 1 and modulo 2^64,
#     side by side, one socket each; both must be residues of the a(14) found by the count
#  3. the full transpose matrix for n = 14 (-S) modulo the prime: needs every layer in memory, which fits
#     this machine only with 8 bytes per count
cd ~/src/math/A401435 || exit 1
export MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000
P=2305843009213693951
hdr() { echo "# jeff-model1 (2 x AMD EPYC 7B13, 96 vCPU, 94 GiB RAM, Debian 13, gcc 14.2.0), $(date -u +%Y-%m-%dT%H:%M:%SZ)"; echo "# MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000 $*"; }
( while sleep 10; do
    a=$(awk '/MemAvailable/ {print $2}' /proc/meminfo); line="$(date -u +%H:%M:%S) MemAvailable_kB $a"
    for p in $(pgrep -x a401435); do line="$line | pid $p $(grep -E 'VmRSS|VmHWM' /proc/$p/status 2>/dev/null | tr -s ' \t\n' ' ')"; done
    echo "$line" >> results/n14b_mem.log
    if [ "$a" -lt 3000000 ]; then echo "$(date -u +%H:%M:%S) watchdog: MemAvailable $a kB, stopping a401435" >> results/n14b_mem.log; pkill -TERM -x a401435; fi
  done ) &
WD=$!
{ hdr "timeout 2400 python3 verify/bottom_rows.py 14 8 96"; time timeout 2400 python3 verify/bottom_rows.py 14 8 96; echo "# exit status $?  $(date -u +%Y-%m-%dT%H:%M:%SZ)"; } > results/bottom_rows_n14.log 2>&1
cd dev || exit 1
{ hdr "make test   (build with counts in rings)"; time make test; echo "# exit status $?  $(date -u +%Y-%m-%dT%H:%M:%SZ)"; } > results/selftest_model1.log 2>&1
{ hdr "./a401435 -t 96 -m 20 -v 13   (build with counts in rings, ordinary 128-bit counts)"; time ./a401435 -t 96 -m 20 -v 13; echo "# exit status $?  $(date -u +%Y-%m-%dT%H:%M:%SZ)"; } > results/n13_model1.log 2>&1
{ hdr "./a401435 -t 96 -m 20 -v -T -W 128 13"; time ./a401435 -t 96 -m 20 -v -T -W 128 13; echo "# exit status $?  $(date -u +%Y-%m-%dT%H:%M:%SZ)"; } > results/n13_transpose_w128.log 2>&1
( { hdr "taskset -c 0-23,48-71 ./a401435 -t 48 -m 44 -v -M $P 14"; time taskset -c 0-23,48-71 ./a401435 -t 48 -m 44 -v -M $P 14; echo "# exit status $?  $(date -u +%Y-%m-%dT%H:%M:%SZ)"; } > results/n14_mod_p61.log 2>&1 ) &
J1=$!
( { hdr "taskset -c 24-47,72-95 ./a401435 -t 48 -m 44 -v -W 64 14"; time taskset -c 24-47,72-95 ./a401435 -t 48 -m 44 -v -W 64 14; echo "# exit status $?  $(date -u +%Y-%m-%dT%H:%M:%SZ)"; } > results/n14_mod_2e64.log 2>&1 ) &
J2=$!
wait $J1 $J2
{ hdr "./a401435 -t 96 -m 100 -v -S -M $P 14"; time ./a401435 -t 96 -m 100 -v -S -M $P 14; echo "# exit status $?  $(date -u +%Y-%m-%dT%H:%M:%SZ)"; } > results/n14_matrix_mod_p61.log 2>&1
kill $WD
touch results/n14b.done
