#!/bin/bash
# Shared job queue on atom2 (~/maxale/q/QNAME: jobs/*.job, queue, claimed, done/, failed).
# Pops the next job name for worker W and prints it; prints nothing when the queue is empty.
#   usage: qpop.sh QNAME W
Q=~/maxale/q/$1
exec 9> $Q/lock
flock 9
job=$(head -1 $Q/queue)
if [ -n "$job" ]; then
  tail -n +2 $Q/queue > $Q/queue.tmp && mv $Q/queue.tmp $Q/queue
  echo "$job $2 $(date '+%F %T')" >> $Q/claimed
  echo "$job"
fi
