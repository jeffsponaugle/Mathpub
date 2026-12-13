#!/bin/zsh
# laptop GPU: continue [3e18, 6.5e18) after the last completed window (retries if a run aborts)
cd /Users/jbs/src/math/A385316
for try in 1 2 3 4 5; do
  gpu/p3gt 3000000000000000000 6500000000000000000 -w 42 -v 26 -r 4 -s 2 -o runs/g3 >> runs/g3.log 2>&1 && break
  sleep 10
done
