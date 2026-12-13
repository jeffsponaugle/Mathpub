#!/bin/bash
# block-3 spot check of one exhaustive run: wait until its restart script has ended, then recount with wincheck
# the first and last window, NSAMPLE random full windows and every window holding a value with >= 5 representations
# usage: wsb3.sh WAITPAT THREADS NSAMPLE RUN      (output: runs/wspot_<RUN>_b3.txt)
cd ~/p3s
while pgrep -f "$1" > /dev/null; do sleep 60; done
sleep 30
WSPOT_RECMIN=5 python3 wspot.py $3 $2 runs/$4.win > runs/wspot_${4}_b3.txt 2>&1
echo "exit $?" >> runs/wspot_${4}_b3.txt
