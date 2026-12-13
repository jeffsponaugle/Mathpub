#!/bin/bash
# Studio queue 6 (after ~/maxale/queue5.sh): our own `lpfw --band` for all n <= 10^4 up to
# 2361183095096696897536 = 2^35 * 68719472477, the largest of the five values settled with Max
# Alekseyev's tool (a(4258); also 5722, 7018 and the smaller 5826, 6546).  An independent check
# of those five values, and of every other n <= 10^4 up to that bound.
# (K = 1 is covered by bfsieve --filter-k 1 to 10^8, as before.)
cd "$(dirname "$0")/.."
L=runs/studio/queue6.log
log() { echo "$(date '+%F %T') $*" >> $L; }
while ! grep -q "queue5 finished" ~/maxale/queue5.log 2> /dev/null; do sleep 60; done
R=runs/studio/lpfw_band_a4258_n1e4
log "start $R"
./bin/lpfw --N 2361183095096696897536 --nmax 10000 --band --threads 24 > $R.txt 2> $R.err
log "end   $R: exit $? $(tail -1 $R.err)"
log "queue6 finished"
