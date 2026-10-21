#!/bin/bash
# watch.sh SECONDS: wait until a new hit / alert / error / mismatch appears or SECONDS pass, then print health
cd /Users/jbs/src/math/A263541
t0=$(date +%s)
nh0=$(awk '/hits/{f=1;next} f' status.txt | wc -l)
while [ $(( $(date +%s) - t0 )) -lt $1 ]; do
  nh=$(awk '/hits/{f=1;next} f' status.txt | wc -l)
  if [ "$nh" -gt "$nh0" ] || grep -qE "ALERT|^ERR" status.txt || ! grep -q "mismatches: 0" vstatus.txt; then echo "EVENT"; break; fi
  sleep 15
done
./health.sh
