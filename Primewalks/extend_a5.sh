#!/bin/sh
# Extend the a(5) search past 2e15, 1e15 at a time: pass A for the new chunks, then a
# join targeting 6 passes.  Stops after the first join that finds a point passed 6 times
# (then also joins for 7 and 8 passes), or on any error.  Progress: extend_a5.log
# Usage: extend_a5.sh [E0]   start with the stage for N = E0e15 (default 3).  Pass A skips
# chunk files already on disk, so a stopped stage picks up where it left off.
cd ~/Primewalks
E0=${1:-3}
FROM=$(python3 -c "print(($E0 - 1) * 10**15 // 2**34)")
for E in $(seq $E0 10); do
  N=${E}e15
  TO=$(python3 -c "print(int($N) // 2**34)")
  echo "$(date -u '+%F %T') pass A: chunks $FROM..$((TO - 1)) for N = $N"
  ./passwalk_par3 -d window -A chunks_w13 -f $FROM -T $TO $N 3 13 44 34 20 23 >> run_A_$N.log 2>&1 || { echo "pass A failed"; exit 1; }
  date > join_${N}_K6.log
  ./passwalk_par3 -d window -K 6 -J chunks_w13 $N 3 13 44 34 20 23 >> join_${N}_K6.log 2>&1 || { echo "join failed"; exit 1; }
  echo "$(date -u '+%F %T') $(tail -2 join_${N}_K6.log | head -1)"
  if ! grep -q "no point passed 6 times" join_${N}_K6.log; then
    for K in 7 8; do ./passwalk_par3 -d window -K $K -J chunks_w13 $N 3 13 44 34 20 23 > join_${N}_K$K.log 2>&1; done
    echo "6-pass point found (see join_${N}_K6.log); stopping"; exit 0
  fi
  FROM=$TO
done
