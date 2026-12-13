#!/bin/sh
# a(6)/a(7) search, next step after a(5) was found in the 9e15 stage: extend the chunk files
# from 9e15 to just past 1e16 (chunks 523868..582076; N = 582077 * 2^34 = 10000006715015168),
# then join for 7 and 8 passes.  Pass A skips chunk files already on disk, so a stopped run
# picks up where it left off.  Progress: extend_a6.log
cd ~/Primewalks
FROM=523868; TO=582077; N=$((TO * 17179869184))
echo "$(date -u '+%F %T') pass A: chunks $FROM..$((TO - 1)) for N = $N"
./passwalk_par3 -d window -A chunks_w13 -f $FROM -T $TO $N 3 13 44 34 20 23 >> run_A_1e16.log 2>&1 || { echo "pass A failed"; exit 1; }
for K in 7 8; do
  date > join_1e16_K$K.log
  ./passwalk_par3 -d window -K $K -J chunks_w13 $N 3 13 44 34 20 23 >> join_1e16_K$K.log 2>&1 || { echo "join failed"; exit 1; }
  echo "$(date -u '+%F %T') $(tail -2 join_1e16_K$K.log | head -1)"
done
