#!/bin/bash
# Relay for the M5, which cannot reach atom2's queue (no host key there); it runs on a machine that reaches
# both (the Studio, or the laptop).  Once ~/sle/run52.done
# exists on the M5, it keeps one job waiting in the M5's local queue (~/sle/q/QNAME, run by
# "sleworker.sh local"), popping it from atom2's queue as worker "m5", and copies the M5's finished
# outputs to atom2's done/.  When atom2's queue is empty it writes NOMORE on the M5, and it stops once the
# M5 worker has stopped and every output is copied.  If the laptop sleeps, the M5 finishes the job it has
# and the one waiting, then idles until the relay runs again.
#   usage: nohup m5relay.sh QNAME [DIR] > /dev/null 2>&1 &     state and relay.log in DIR (default, on
#          the laptop: runs/maxale/QNAME)
set -u
QN=$1
M5=jbs@10.1.1.212; HUB=jbs@10.1.30.37
D=${2:-$(cd "$(dirname "$0")/../.." && pwd)/runs/maxale/$QN}; mkdir -p $D/relay/out $D/relay/copied
log() { echo "$(date '+%F %T') $*" >> $D/relay.log; }
s() { ssh -n -o BatchMode=yes -o ConnectTimeout=20 "$@"; }
log "relay start"
until s $M5 'test -f ~/sle/run52.done' 2>/dev/null; do sleep 120; done
log "M5 is free (run52.done)"
nomore=0
while true; do
  # deliver a job popped earlier
  if [ -s $D/relay/pending ]; then
    job=$(cat $D/relay/pending)
    if s $HUB "cat ~/maxale/q/$QN/jobs/$job.job" > $D/relay/$job.job 2>/dev/null && [ -s $D/relay/$job.job ] \
       && scp -q -o BatchMode=yes -o ConnectTimeout=20 $D/relay/$job.job $M5:sle/q/$QN/jobs/ \
       && s $M5 "echo $job >> ~/sle/q/$QN/queue"; then
      log "$job -> M5"; : > $D/relay/pending
    fi
  fi
  # copy finished outputs back to atom2
  for f in $(s $M5 "ls ~/sle/q/$QN/done/ 2>/dev/null" 2>/dev/null); do
    [ -f $D/relay/copied/$f ] && continue
    if scp -q -o BatchMode=yes -o ConnectTimeout=20 $M5:sle/q/$QN/done/$f $D/relay/out/$f \
       && scp -q -o BatchMode=yes -o ConnectTimeout=20 $D/relay/out/$f $HUB:maxale/q/$QN/done/$f; then
      touch $D/relay/copied/$f
      case $f in *.out) log "$f copied to atom2, $(grep -c '^SOL' $D/relay/out/$f) SOL";; esac
    fi
  done
  if [ $nomore = 1 ]; then
    if s $M5 "grep -q 'queue empty, stopping' ~/sle/qrun/$QN/worker.log" 2>/dev/null; then
      n=$(s $M5 "ls ~/sle/q/$QN/done/ | wc -l" 2>/dev/null); c=$(ls $D/relay/copied | wc -l)
      if [ -n "$n" ] && [ "$n" -eq "$c" ]; then log "M5 worker stopped, all $c files copied; relay done"; exit 0; fi
    fi
  elif [ ! -s $D/relay/pending ]; then
    # keep one job waiting on the M5
    nq=$(s $M5 "grep -c . ~/sle/q/$QN/queue" 2>/dev/null)
    if [ "$nq" = 0 ]; then
      if job=$(s $HUB "~/maxale/qpop.sh $QN m5" 2>/dev/null); then
        if [ -z "$job" ]; then
          s $M5 "touch ~/sle/q/$QN/NOMORE" && { nomore=1; log "atom2's queue is empty: NOMORE"; }
        else
          echo $job > $D/relay/pending; log "$job popped for the M5"; continue
        fi
      fi
    fi
  fi
  sleep 30
done
