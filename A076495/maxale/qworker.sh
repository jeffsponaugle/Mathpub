#!/bin/bash
# Worker for the shared queue on atom2: pop a job, run it here with split.sage on NCPU cores
# (the tool's own map_reduce), copy the output back to atom2's done/, repeat until the queue is
# empty.  Each sage run gets its own session, killed afterwards with any idle map_reduce workers.
#   usage: setsid-or-nohup qworker.sh QNAME W NCPU      (log ~/maxale/qrun/QNAME/worker.log)
set -u
QN=$1; W=$2; NCPU=$3
HUB=jbs@10.1.30.37
L=~/maxale/qrun/$QN
mkdir -p $L
PY=$HOME/miniforge3/envs/sage/bin/python
export PATH=$HOME/miniforge3/envs/sage/bin:$PATH
[ "$(uname)" = Darwin ] && ulimit -s 65520
# onhub CMD: run CMD on atom2.  tohub FILE PATH: copy FILE to PATH (relative to the home directory) on atom2.
if [ "$(hostname -s)" = atom2 ]; then
  onhub() { bash -c "$1"; }
  tohub() { cp "$1" "$HOME/$2"; }
else
  onhub() { ssh -n -o BatchMode=yes -o ConnectTimeout=30 $HUB "$1"; }
  tohub() { scp -q -o BatchMode=yes -o ConnectTimeout=30 "$1" "$HUB:$2"; }
fi
log() { echo "$(date '+%F %T') $W $*" >> $L/worker.log; }
log "start, $NCPU cores"
while true; do
  ok=0
  for try in $(seq 30); do
    if job=$(onhub "~/maxale/qpop.sh $QN $W"); then ok=1; break; fi
    sleep 60
  done
  [ $ok = 1 ] || { log "hub unreachable for 30 min, stopping"; exit 1; }
  [ -z "$job" ] && break
  for try in $(seq 10); do onhub "cat ~/maxale/q/$QN/jobs/$job.job" > $L/$job.job && break; sleep 60; done
  n=$(grep -c . $L/$job.job)
  t0=$(date +%s)
  log "$job: start ($n slices)"
  (cd ~/maxale/fixed && exec $PY -c 'import os, sys; os.setsid(); os.execvp(sys.argv[1], sys.argv[1:])' \
      sage ../split.sage $NCPU $L/$job.job) > $L/$job.out 2> $L/$job.err &
  pid=$!
  wait $pid
  rc=$?
  kill -9 -- -$pid 2> /dev/null
  nj=$(grep -c "^JOB" $L/$job.out)
  for try in $(seq 10); do tohub $L/$job.out maxale/q/$QN/done/$job.out && break; sleep 60; done
  if [ $rc -ne 0 ] || [ "$nj" -ne "$n" ]; then
    log "$job: FAILED rc=$rc, $nj of $n slices"
    onhub "echo '$job $W rc=$rc $nj/$n' >> ~/maxale/q/$QN/failed"
  else
    log "$job: end, $(grep -c '^SOL' $L/$job.out) solutions, wall $(( $(date +%s) - t0 )) s"
  fi
done
log "queue empty, stopping"
