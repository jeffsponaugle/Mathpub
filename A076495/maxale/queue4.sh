#!/bin/bash
# Studio queue 4: after queue 3 (a(5) parts and the squares cross-check), time and validate
# Max Alekseyev's sigma_linear_eq.sage (copy with Sean Sullivan's C < 0 fix, ~/maxale/fixed).
# Log: ~/maxale/queue4.log; results in ~/maxale/out/.
set -u
M=~/maxale
O=$M/out
mkdir -p $O
log() { echo "$(date '+%F %T') $*" >> $M/queue4.log; }
while ! grep -q "queue3 finished" ~/A076495/runs/studio/queue3.log 2>/dev/null; do sleep 60; done
export PATH=$HOME/miniforge3/envs/sage/bin:$PATH
ulimit -s 65520
cd $M/fixed

# 1. timing for c = 2518 (the first open index), all k, all 24 cores
for U in 10^16 10^18; do
  log "start bench c=2518 U=$U"
  sage ../bench.sage 24 2518 $U 1,2,3,4,5,6,7,8 > $O/bench_2518_$U.txt 2>&1
  log "end   bench c=2518 U=$U: $(grep -c BENCH $O/bench_2518_$U.txt) k done, $(tail -1 $O/bench_2518_$U.txt | cut -c1-80)"
done

# 2. validation against our b-file, n = 1001..2517 except the three values >= 1e15,
#    24 single-core processes
awk '$1 > 1000 && $2 + 0 < 1e15' $M/b076495_ext.txt > $O/val_input.txt
rm -f $O/val_shard_*
awk -v d=$O '{ print > (d "/val_shard_" (NR % 24)) }' $O/val_input.txt
log "start validation: $(wc -l < $O/val_input.txt) values of n in 24 shards"
for f in $O/val_shard_*; do sage ../validate.sage 1 $f > $f.out 2> $f.err & done
wait
cat $O/val_shard_*.out | sort -n -k2 > $O/validation_1001_2517.txt
log "end   validation: $(grep -c ' OK$' $O/validation_1001_2517.txt) OK, $(grep -c MISMATCH $O/validation_1001_2517.txt) mismatch, $(wc -l < $O/val_input.txt) expected"

# 3. timing at 10^20, then the three large values (a(2050) ~ 2.3e15, a(2262) ~ 1.4e17, a(1510) ~ 1.5e20)
log "start bench c=2518 U=10^20"
sage ../bench.sage 24 2518 10^20 1,2,3,4,5,6,7,8 > $O/bench_2518_10^20.txt 2>&1
log "end   bench c=2518 U=10^20: $(grep -c BENCH $O/bench_2518_10^20.txt) k done"
awk '$1 > 1000 && $2 + 0 >= 1e15' $M/b076495_ext.txt > $O/val_big.txt
log "start validation of the large values: $(tr '\n' ' ' < $O/val_big.txt)"
sage ../validate.sage 24 $O/val_big.txt > $O/validation_big.txt 2>&1
log "end   validation of the large values: $(grep -c ' OK$' $O/validation_big.txt) OK, $(grep -c MISMATCH $O/validation_big.txt) mismatch"
log "queue4 finished"
