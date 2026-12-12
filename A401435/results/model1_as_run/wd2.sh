#!/bin/bash
# second watchdog for run14b.sh: stop a401435 while 6 GB are still available (the machine has no swap)
cd ~/src/math/A401435 || exit 1
while pgrep -f run14b.sh > /dev/null; do
  a=$(awk "/MemAvailable/ {print \$2}" /proc/meminfo)
  if [ "$a" -lt 6000000 ]; then echo "$(date -u +%H:%M:%S) watchdog 2: MemAvailable $a kB, stopping a401435" >> results/n14b_mem.log; pkill -TERM -x a401435; sleep 20; fi
  sleep 2
done
