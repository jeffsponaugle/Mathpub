#!/bin/sh
# 1. finish the Lucy-seeded p, p^2, p^3 scan from 1e14 at exactly 6e14 (model1 took [6e14, 3e15])
# 2. p, p^2, p^3 from 3e15 upward, seeded by Lucy at 3e15
cd "$(dirname "$0")"
./a330308 scan 6e14 -P 0 -S s123.state -i 300 -r 13 > scan_s123_resume.txt 2> scan_s123_resume.log
echo "s123 to 6e14 exit $? $(date)" >> run.log
./a330308 scan 3e15 1e16 -P 0 -L -S s123c.state -i 300 -r 13 > scan_s123_3e15.txt 2> scan_s123_3e15.log
echo "s123c exit $? $(date)" >> run.log
