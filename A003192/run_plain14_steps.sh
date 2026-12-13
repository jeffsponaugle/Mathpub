#!/bin/bash
# The two largest 14-wide layers for paths once more with the older row step (-nosplit), each
# made from the split-step layer below it (links into the a(14) run's directory), and compared,
# count and checksum, with the split-step file.  With layers 1..4 recomputed from nothing on
# mathi this checks every layer of the a(14) run by the older row step.
cd ~/src/math/A003192
while tmux has-session -t =uk13c 2>/dev/null; do sleep 60; done
S=/mnt/big/a003192_scratch/w14
date
# layer 5 from layer 4, then the question "14 x 11: 102 moves or more?" (must be no: 14 x 11 = 101)
D=/mnt/big/a003192_scratch/w14_plain5
mkdir -p $D
for f in F1 F2 F3 F4 PM0 PM1 PM2 PM3 PM4; do ln -sf $S/top_w14_open_sym_$f.bin $D/; done
numactl --interleave=all ./uk14 14 11 open -nosplit -T 102 -cache $D -lowmem -io 1 > results/14x11_open_T102_plainstep.txt 2> logs/14x11_open_T102_plainstep.log
echo "layer 5: exit code $?"
python3 cmpcache.py $D $S > logs/math1/cmpcache_w14_plain5.log 2>&1
echo "comparison: exit code $?"
date
# layer 6 from layer 5, then the question "14 x 14: 136 moves or more?" (the a(14) question)
D=/mnt/big/a003192_scratch/w14_plain6
mkdir -p $D
for f in F1 F2 F3 F4 F5 PM0 PM1 PM2 PM3 PM4 PM5; do ln -sf $S/top_w14_open_sym_$f.bin $D/; done
numactl --interleave=all ./uk14 14 14 open -nosplit -T 136 -cache $D -lowmem -io 1 > results/14x14_open_T136_plainstep.txt 2> logs/14x14_open_T136_plainstep.log
echo "layer 6: exit code $?"
python3 cmpcache.py $D $S > logs/math1/cmpcache_w14_plain6.log 2>&1
echo "comparison: exit code $?"
date
