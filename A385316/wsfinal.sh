#!/bin/bash
# final spot check of finished exhaustive runs (hot windows not checked before + first/last), then the first
# windows of the runs that follow them
# usage: wsfinal.sh WAITPAT THREADS TAG "DONE_RUNS" PREV_OUTS "NEXT_RUNS"
cd ~/p3s
while pgrep -f "$1" > /dev/null; do sleep 60; done
WSPOT_RECMIN=5 WSPOT_SKIP=$5 python3 wspot.py 0 $2 $(for r in $4; do echo runs/$r.win; done) > runs/wspot_${3}_final_1124.txt 2>&1
sleep 600
WSPOT_RECMIN=5 python3 wspot.py 1 $2 $(for r in $6; do echo runs/$r.win; done) > runs/wspot_${3}_next_1124.txt 2>&1
