#!/usr/bin/env bash
# r3 sieve on the whole machine while gwprp 86483 is stopped; resumes it at the end
cd ~/src/math/A248757
nice -n 19 ./a248757 -S -s 2000000 -e 3000000 -B 2e11 -t 96 -c runs/r3_all.ckpt -o runs/r3_all.txt >> runs/r3_all.log 2>&1
rc=$?
echo "[$(date -u '+%F %T')] sieve exited with status $rc - resuming gwprp 86483" >> runs/r3_all.log
kill -CONT 86483
