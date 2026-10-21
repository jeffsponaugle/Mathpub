#!/bin/sh
# Overnight plan (Oct 16 2026): finish the p, p^2, p^3 scan from 3e15 at exactly 6e15
# (jeff-model1 takes [6e15, 1e16]), then [1e16, 2e16] seeded by Lucy at 1e16.
cd "$(dirname "$0")"
OLD=$1
while kill -0 "$OLD" 2>/dev/null; do sleep 2; done      # interrupted scan: wait for its final checkpoint
./a330308 scan 6e15 -P 0 -S s123c.state -i 300 -r 13 > scan_s123_3e15b.txt 2> scan_s123_3e15b.log
echo "s123c to 6e15 exit $? $(date)" >> run.log
./a330308 scan 1e16 2e16 -P 0 -L -S s123d.state -i 300 -r 13 > scan_s123_1e16.txt 2> scan_s123_1e16.log
echo "s123d exit $? $(date)" >> run.log
