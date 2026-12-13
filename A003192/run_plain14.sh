#!/bin/bash
# 14-wide layers for paths once more, from nothing, with the older row step (-nosplit), on this
# machine: layers 1..4 (a 10-row board needs exactly these), then the question "14 x 10: 93 moves
# or more?" (the answer must be no: 14 x 10 = 92).  The layer files go to /fast and are compared,
# count and checksum, with the split-step ones on math1.
cd ~/src/math/A003192
date
numactl --interleave=all ./uk14 14 10 open -nosplit -T 93 -cache /fast/a003192/w14_plain > results/14x10_open_T93_plainstep.txt 2> logs/14x10_open_T93_plainstep.log
echo "exit code $?"
date
