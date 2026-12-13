#!/bin/bash
# 14 x 14 closed tours (A157416 a(14) = 126) once more with each row step, keeping the layer
# files, on math2 and math3 in the hours before they had to be shut down (2026-11-12):
#   bash run_closed14_m23.sh split   on math2: the split step, as in the original run, with an optimal tour (-w)
#   bash run_closed14_m23.sh plain   on math3: the older step (-nosplit) from nothing, and the question
#                                    "a closed tour of 127 moves or more?" (must be no: a(14) = 126)
# The layer headers of the two runs (count and checksum, from layerhdr.py) are compared afterwards;
# the original run's counts were 45849, 36241069, 1019100215, 4283672546, 6034580204, 6499919840.
cd ~/src/math/A003192
MODE=$1
D=/big/a003192/w14c_$MODE
mkdir -p $D
echo "start $(date -u)"
if [ "$MODE" = split ]; then
  numactl --interleave=all ./uk14 14 14 closed -w -cache $D -io 1 \
    > results/14x14_closed_split_cached.txt 2> logs/14x14_closed_split_cached.log
elif [ "$MODE" = plain ]; then
  numactl --interleave=all ./uk14 14 14 closed -nosplit -T 127 -cache $D -io 1 \
    > results/14x14_closed_T127_plainstep.txt 2> logs/14x14_closed_T127_plainstep.log
else
  echo "usage: bash run_closed14_m23.sh split|plain"; exit 2
fi
echo "exit code $?"
python3 layerhdr.py $D > logs/layerhdr_w14c_$MODE.txt 2>&1
cat logs/layerhdr_w14c_$MODE.txt
echo "end $(date -u)"
