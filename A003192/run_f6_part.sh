#!/bin/bash
# math2 / math3: layer 6 of width 14 (open paths, mirror symmetry), part I of 2, with the older
# row step (-nosplit), from the split-step layer 5 copied from math1 into /big/a003192/w14.
# The two parts must add up (addparts.py) to the split step's layer 6, whose header is in
# logs/math1/layerhdr_w14_split.txt:
#     w14 open sym F6  n=30142643299  check=0d7d03b479833d5d
# Memory: about 385 GiB (layer 5: 216 GiB; a table for half of layer 6: 169 GiB).
# usage: run_f6_part.sh I        (I = 0 on math2, 1 on math3)
cd ~/src/math/A003192
I=$1
F=/big/a003192/w14/top_w14_open_sym_F5.bin
while [ ! -f $F ]; do sleep 30; done
echo "start $(date -u)"
numactl --interleave=all ./uk14 14 14 open -nosplit -step 5 -part $I/2 -cache /big/a003192/w14 -io 1 \
  > results/w14_F6_part${I}of2_plainstep.txt 2> logs/w14_F6_part${I}of2_plainstep.log
echo "part $I/2: exit code $?"
echo "end $(date -u)"
