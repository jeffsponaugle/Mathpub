#!/bin/sh
# Overnight plan (Oct 16 2026): when [6e14, 3e15] (run_model1.sh) is done, scan the sums of
# p, p^2, p^3 over [6e15, 1e16] and then [2e16, 4e16], each seeded by Lucy at its start.
# jeff-model3 covers [3e15, 6e15] and then [1e16, 2e16].
cd "$(dirname "$0")"
while ! grep -q "s123b exit" run.log; do sleep 60; done
./a330308 scan 6e15 1e16 -P 0 -L -S s123e.state -i 300 -r 13 -t 96 > scan_s123_6e15.txt 2> scan_s123_6e15.log
echo "s123e exit $? $(date)" >> run.log
./a330308 scan 2e16 4e16 -P 0 -L -S s123f.state -i 300 -r 13 -t 96 > scan_s123_2e16.txt 2> scan_s123_2e16.log
echo "s123f exit $? $(date)" >> run.log
