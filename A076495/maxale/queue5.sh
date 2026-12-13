#!/bin/bash
# Studio queue 5 (after queue 4), Max Alekseyev's tool, fixed copy:
#  1. validation against our b-file for n <= 1000 (the range Sean checked), 24 shards;
#  2. the odd-x slice of a(2518) (k = 2, x odd: Q = 1, S = 2) on all 24 cores at U = 10^22,
#     10^24, 10^26, to see how the slice that dominates the a(2518) search grows.
# Log ~/maxale/queue5.log; results in ~/maxale/out/.
set -u
M=~/maxale
O=$M/out
mkdir -p $O
log() { echo "$(date '+%F %T') $*" >> $M/queue5.log; }
export PATH=$HOME/miniforge3/envs/sage/bin:$PATH
ulimit -s 65520
cd $M/fixed

awk '$1 <= 1000 && $2 > 0' $M/b076495_ext.txt > $O/val_le1000.txt
rm -f $O/val1k_shard_*
awk -v d=$O '{ print > (d "/val1k_shard_" (NR % 24)) }' $O/val_le1000.txt
log "start validation n <= 1000: $(wc -l < $O/val_le1000.txt) values in 24 shards"
for f in $O/val1k_shard_*; do sage ../validate.sage 1 $f > $f.out 2> $f.err & done
wait
cat $O/val1k_shard_*.out | sort -n -k2 > $O/validation_1_1000.txt
log "end   validation n <= 1000: $(grep -c ' OK$' $O/validation_1_1000.txt) OK," \
    "$(grep -c MISMATCH $O/validation_1_1000.txt) mismatch ($(grep MISMATCH $O/validation_1_1000.txt | awk '{print $2}' | tr '\n' ' '))," \
    "$(grep -c ERROR $O/validation_1_1000.txt) errors, $(wc -l < $O/val_le1000.txt) expected"

for E in 22 24 26; do
  U=$(python3 -c "print(10**$E)")
  echo "2 2518 $U 1 2" > $O/m0_1e$E.job
  log "start odd slice k=2 c=2518 U=10^$E on 24 cores"
  t0=$(date +%s)
  sage ../split.sage 24 $O/m0_1e$E.job > $O/m0_1e$E.out 2>&1
  log "end   odd slice U=10^$E: wall $(( $(date +%s) - t0 )) s; $(grep '^JOB' $O/m0_1e$E.out); $(grep -c '^SOL' $O/m0_1e$E.out) solutions"
done
log "queue5 finished"
