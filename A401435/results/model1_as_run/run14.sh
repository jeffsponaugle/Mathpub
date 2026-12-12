#!/bin/bash
# a(14) of A401435 on jeff-model1: the count, then the transpose check (-T), one after the other.
# The allocator settings only change where glibc gets its memory from (every block of 64 KB or more straight
# from the kernel), which keeps the process about as large as the tables; they do not touch the counting.
cd ~/src/math/A401435 || exit 1
export MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000
T=96; M=84
hdr() { echo "# jeff-model1 (2 x AMD EPYC 7B13, 96 vCPU, 94 GiB RAM, Debian 13, gcc 14.2.0), $(date -u +%Y-%m-%dT%H:%M:%SZ)"; echo "# MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000 $*"; }
# sampler and watchdog: memory every 10 s; stop the run rather than let the kernel run out (no swap here)
( while sleep 10; do
    p=$(pgrep -x a401435 | head -1); a=$(awk '/MemAvailable/ {print $2}' /proc/meminfo)
    if [ -n "$p" ]; then
      echo "$(date -u +%H:%M:%S) pid $p $(grep -E 'VmRSS|VmHWM' /proc/$p/status | tr -s ' \t\n' ' ') MemAvailable_kB $a" >> results/n14_mem.log
      if [ "$a" -lt 3000000 ]; then echo "$(date -u +%H:%M:%S) watchdog: MemAvailable $a kB, stopping pid $p" >> results/n14_mem.log; kill -TERM "$p"; fi
    fi
  done ) &
WD=$!
{ hdr ./a401435 -t $T -m $M -v 14; time ./a401435 -t $T -m $M -v 14; echo "# exit status $?  $(date -u +%Y-%m-%dT%H:%M:%SZ)"; } > results/n14.log 2>&1
{ hdr ./a401435 -t $T -m $M -v -T 14; time ./a401435 -t $T -m $M -v -T 14; echo "# exit status $?  $(date -u +%Y-%m-%dT%H:%M:%SZ)"; } > results/n14_transpose.log 2>&1
kill $WD
touch results/n14.done
