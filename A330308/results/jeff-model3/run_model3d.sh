#!/bin/sh
# Swap (Oct 16 2026, at Jeff's request): the sequential scan of all four sums -- the only way to
# extend the sum of p^p (A330309) -- moves here from jeff-model2, resuming its checkpoint
# (lo = 1058065000000001); jeff-model2 takes over the p, p^2, p^3 ranges.
cd "$(dirname "$0")"
./a330308 scan 1e16 -S a330308.state -i 300 > scan_all4_1e15_1e16.txt 2> scan_all4_1e15_1e16.log
echo "all4 to 1e16 exit $? $(date)" >> run.log
