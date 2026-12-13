#!/bin/bash
# sle worker for a shared job queue (the a(5) runs).  Pops a job, runs it here with sle on NT threads,
# stores the output, and repeats until the queue is empty.  Jobs named x_* run with -X (Max's exact tree,
# fastest on the odd slices of sigma(x) = 3x + c), all others in default mode.
#   hub mode:   sleworker.sh hub QNAME W NT SLE     queue ~/maxale/q/QNAME on atom2, popped with
#               ~/maxale/qpop.sh; outputs go to its done/
#   local mode: sleworker.sh local QNAME W NT SLE   queue ~/sle/q/QNAME on this machine, filled by
#               m5relay.sh on the laptop (for the M5, which cannot reach atom2); waits for more jobs
#               until the file NOMORE appears there
# Start with nohup ... > /dev/null 2>&1 &.  Log: ~/sle/qrun/QNAME/worker.log.  A file STOP in
# ~/sle/qrun/QNAME stops the worker between jobs.
set -u
MODE=$1; QN=$2; W=$3; NT=$4; SLE=$5
HUB=jbs@10.1.30.37
L=~/sle/qrun/$QN; mkdir -p $L
log() { echo "$(date '+%F %T') $W $*" >> $L/worker.log; }
if [ "$MODE" = hub ]; then
  if [ "$(hostname -s)" = atom2 ]; then
    onhub() { bash -c "$1"; }
    tohub() { cp "$1" "$HOME/$2"; }
  else
    onhub() { ssh -n -o BatchMode=yes -o ConnectTimeout=30 $HUB "$1"; }
    tohub() { scp -q -o BatchMode=yes -o ConnectTimeout=30 "$1" "$HUB:$2"; }
  fi
  pop() { onhub "~/maxale/qpop.sh $QN $W"; }
  getjob() { onhub "cat ~/maxale/q/$QN/jobs/$1.job"; }
  putout() { tohub "$1" "maxale/q/$QN/done/$(basename "$1")"; }
  fail() { onhub "echo '$1' >> ~/maxale/q/$QN/failed"; }
elif [ "$MODE" = local ]; then
  LQ=~/sle/q/$QN; mkdir -p $LQ/jobs $LQ/done; touch $LQ/queue
  pop() {
    lockf -k $LQ/lock bash -c 'Q=$1; job=$(head -1 $Q/queue)
      if [ -n "$job" ]; then tail -n +2 $Q/queue > $Q/queue.tmp && mv $Q/queue.tmp $Q/queue
        echo "$job $2 $(date "+%F %T")" >> $Q/claimed; echo "$job"; fi' _ $LQ $W
  }
  getjob() { cat $LQ/jobs/$1.job; }
  putout() { cp "$1" $LQ/done/.tmp.$$ && mv $LQ/done/.tmp.$$ "$LQ/done/$(basename "$1")"; }
  fail() { echo "$1" >> $LQ/failed; }
else
  echo "usage: sleworker.sh hub|local QNAME W NT SLE"; exit 1
fi
log "start ($MODE), $NT threads, $SLE"
while true; do
  [ -f $L/STOP ] && { log "STOP file, stopping"; exit 0; }
  ok=0
  for try in $(seq 30); do
    if job=$(pop); then ok=1; break; fi
    sleep 60
  done
  [ $ok = 1 ] || { log "queue unreachable for 30 min, stopping"; exit 1; }
  if [ -z "$job" ]; then
    if [ "$MODE" = local ] && [ ! -f $LQ/NOMORE ]; then sleep 15; continue; fi
    break
  fi
  for try in $(seq 10); do getjob $job > $L/$job.job && [ -s $L/$job.job ] && break; sleep 60; done
  n=$(grep -c . $L/$job.job)
  case $job in x_*) opt=-X ;; *) opt= ;; esac
  t0=$(date +%s)
  log "$job: start ($n slices $opt)"
  $SLE -t $NT $opt $L/$job.job > $L/$job.out 2> $L/$job.err
  rc=$?
  nj=$(grep -c "^JOB" $L/$job.out)
  for try in $(seq 10); do putout $L/$job.out && break; sleep 60; done
  putout $L/$job.err
  if [ $rc -ne 0 ] || [ "$nj" -ne "$n" ]; then
    log "$job: FAILED rc=$rc, $nj of $n slices"
    fail "$job $W rc=$rc $nj/$n"
  else
    log "$job: end, $(grep -c '^SOL' $L/$job.out) solutions, wall $(( $(date +%s) - t0 )) s"
  fi
done
log "queue empty, stopping"
