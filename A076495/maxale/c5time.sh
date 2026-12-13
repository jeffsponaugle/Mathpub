#!/bin/bash
# Timing of the fixed copy of Max Alekseyev's tool (~/maxale/fixed) for a(5): sigma(x) = k*x + 5,
# k = 1..16 as in Sean Sullivan's run, all cores, for U = 10^E1, 10^E2, ... in turn.  Stops when the
# next step, extrapolated from the last two, would take longer than LIMIT seconds.
# Waits first for this host's a(5) 10^32 parts (kdfs).
#   usage: setsid -f nohup ~/maxale/c5time.sh TAG LIMIT E1 [E2 ...] > /dev/null 2>&1 < /dev/null
# Log ~/maxale/c5time.log; per-k times in ~/maxale/out/c5_1eE.txt.
set -u
M=~/maxale
O=$M/out
mkdir -p $O
log() { echo "$(date '+%F %T') $*" >> $M/c5time.log; }
TAG=$1; LIMIT=$2; shift 2
log "start (10^E for E in $*), waiting for the 10^32 parts (work.${TAG}_32.log)"
while ! grep -q "worker finished" ~/A076495/runs/k3/work.${TAG}_32.log 2> /dev/null; do sleep 60; done
export PATH=$HOME/miniforge3/envs/sage/bin:$PATH
cd $M/fixed
NP=$(nproc)
K=$(seq -s, 1 16)
prev=0
for E in "$@"; do
  f=$O/c5_1e$E.txt
  log "start c=5 U=10^$E, k=1..16, $NP cores"
  t0=$(date +%s)
  setsid sage ../bench.sage $NP 5 10^$E $K > $f 2>&1 &
  pid=$!
  wait $pid
  rc=$?
  kill -9 -- -$pid 2> /dev/null
  t=$(( $(date +%s) - t0 ))
  log "end   c=5 U=10^$E: exit $rc, wall $t s, $(grep -c '^BENCH' $f) of 16 k done," \
      "$(grep '^BENCH' $f | grep -vc ': \[\] (') with solutions"
  [ $rc -ne 0 ] && { log "sage failed, stopping"; break; }
  if [ $prev -gt 0 ] && [ $t -ge 30 ] && [ $(( t * t / prev )) -gt $LIMIT ]; then
    log "next step would take about $(( t * t / prev )) s (> $LIMIT), stopping"
    break
  fi
  prev=$(( t > 0 ? t : 1 ))
done
log "c5time finished"
