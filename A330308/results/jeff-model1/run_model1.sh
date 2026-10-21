#!/bin/sh
# Sums of p, p^2, p^3 only (A174106, A174862, A330308) over [6e14, 3e15], seeded by
# Lucy-Hedgehog at 6e14 (independent of the other machines), resumable via s123b.state.
# Coverage plan (Oct 15 2026): jeff-model3 does [1e14, 6e14] and then [3e15, ...];
# jeff-model2 does all four sums sequentially from 1e14.
cd "$(dirname "$0")"
./a330308 scan 6e14 3e15 -P 0 -L -S s123b.state -i 300 -r 13 -t 96 > scan_s123_6e14.txt 2> scan_s123_6e14.log
echo "s123b exit $? $(date)" >> run.log
