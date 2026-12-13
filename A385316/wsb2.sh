#!/bin/bash
# block-2 spot check of one exhaustive run: wait until its chain script has ended, then recount with wincheck
# the first and last window, NSAMPLE random full windows and every window holding a value with >= 5
# representations, skipping windows that PREV_OUTS already report as MATCH
# usage: wsb2.sh WAITPAT THREADS NSAMPLE RUN PREV_OUTS      (output: runs/wspot_<RUN>_final_1125.txt)
cd ~/p3s
while pgrep -f "$1" > /dev/null; do sleep 60; done
sleep 30
WSPOT_RECMIN=5 WSPOT_SKIP=$5 python3 wspot.py $3 $2 runs/$4.win > runs/wspot_${4}_final_1125.txt 2>&1
echo "exit $?" >> runs/wspot_${4}_final_1125.txt
