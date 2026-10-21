#!/bin/sh
# Swap (Oct 16 2026): jeff-model2 takes over the p, p^2, p^3 ranges from jeff-model3 --
# finish [5465361000000000, 6e15] from model3's checkpoint (s123c.state), then [1e16, 2e16]
# seeded by Lucy at 1e16.
cd "$(dirname "$0")"
./a330308 scan 6e15 -P 0 -S s123c.state -i 300 -r 13 > scan_s123_5e15_6e15.txt 2> scan_s123_5e15_6e15.log
echo "s123c to 6e15 exit $? $(date)" >> run.log
./a330308 scan 1e16 2e16 -P 0 -L -S s123d.state -i 300 -r 13 > scan_s123_1e16.txt 2> scan_s123_1e16.log
echo "s123d exit $? $(date)" >> run.log
