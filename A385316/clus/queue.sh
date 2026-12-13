#!/bin/sh
# Cluster-search job queue (run with nohup on each machine; resumable at job granularity).
#   jobs.txt lines:  NAME Q1 Q2 AMIN AMAX      (B = 300, clusters >= 5 reported)
# A job is done when out/NAME.out has the final "# Q=" summary line.  jobs.txt is re-read after
# every job, so jobs can be appended while the queue runs.  Create the file STOP to end the queue
# after the current job (or kill it; the interrupted job reruns from scratch next time).
# Every reported cluster is re-counted exactly with rcount and appended to verified_$HOST.txt.
cd "$(dirname "$0")"
HOST=${1:?usage: queue.sh HOSTNAME THREADS}; NT=${2:?threads}
mkdir -p out
while :; do
  [ -f STOP ] && { echo "$(date) STOP file found" >> queue.log; exit 0; }
  job=""
  while read name q1 q2 amin amax; do
    case "$name" in ''|\#*) continue;; esac
    grep -q "^# Q=" "out/$name.out" 2>/dev/null && continue
    job="$name $q1 $q2 $amin $amax"; break
  done < jobs.txt
  [ -z "$job" ] && { echo "$(date) queue empty" >> queue.log; exit 0; }
  set -- $job
  echo "$(date) start $job" >> queue.log
  nice -n 5 ./clus -k 5 -t "$NT" -A "$4" -X "$5" -g "$2" "$3" 300 0 > "out/$1.out" 2> "out/$1.err"
  echo "$(date) done  $1: $(grep '^# Q=' out/$1.out)" >> queue.log
  touch "verified_$HOST.txt"
  for n in $(grep '^C ' "out/$1.out" | sed 's/.*n=\([0-9]*\).*/\1/'); do
    grep -q "^$n " "verified_$HOST.txt" || ./rcount "$n" >> "verified_$HOST.txt"
  done
done
