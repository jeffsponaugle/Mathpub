#!/bin/sh
# Stage 1: [0, 1e14] (ends exactly at 1e14 so the sums can be compared with lucy 1e14).
# Stage 2: resume from the checkpoint to 1e15.
cd "$(dirname "$0")"
./a330308 scan 1e14 -S a330308.state -i 300 > scan_0_1e14.txt 2> scan_0_1e14.log
echo "stage 1 exit $? $(date)" >> run.log
./a330308 scan 1e15 -S a330308.state -i 300 > scan_1e14_1e15.txt 2> scan_1e14_1e15.log
echo "stage 2 exit $? $(date)" >> run.log
