#!/bin/bash
# usage: pool.sh N SIBLING_OFFSET FIRSTCORE LASTCORE MEMGB QUEUE_A [K_B QUEUE_B [K_C QUEUE_C ...]]
#
# One worker that owns the cores FIRSTCORE..LASTCORE (core c = CPUs c and c + SIBLING_OFFSET) and MEMGB of
# memory.  It runs the jobs of QUEUE_A one after the other on all its cores; when that queue is empty it
# splits into K_B workers, each with 1/K_B of the cores and memory, for QUEUE_B, and so on.  Queues are
# files with one bottom-left class per line (w x h as "3x5"; "3x0" = width 3, any height) and are shared
# by all workers on the machine.  Results go to results/nN_cls.txt, the full logs to results/nN_F/.
n=$1; off=$2; c0=$3; c1=$4; mem0=$5; shift 5
cd ~/src/math/A402657 || exit 1
# With CHK=1 in the environment the jobs are run by the independent checker (verify/a402657_check
# reducedclass); results then go to results/nN_chk.txt and logs to results/nN_chkF/.
if [ -n "$CHK" ]; then mkdir -p results/n${n}_chkF; res=results/n${n}_chk.txt; else mkdir -p results/n${n}_F; res=results/n${n}_cls.txt; fi

runq() {                                # runq "cores" mem queue
  local cores="$1" mem=$2 q=$3 spec cpus="" c nc=0 s log v
  for c in $cores; do cpus="$cpus,$c,$((c + off))"; nc=$((nc + 1)); done; cpus=${cpus#,}
  while :; do
    spec=$(flock "$q.lock" sh -c "head -1 '$q'; sed -i 1d '$q'")
    [ -z "$spec" ] && break
    s=$(date +%s%N)
    if [ -n "$CHK" ]; then                      # the independent checker instead of the main program
      log=results/n${n}_chkF/$spec.log
      { echo "== $(hostname) cpus $cpus, $(date -u '+%F %T')"; taskset -c $cpus ./verify/a402657_check reducedclass $n ${spec%x*} ${spec#*x} -t $((2 * nc)); echo "EXIT $?"; } > $log 2>&1
      v=$(grep '^reducedclass' $log | sed 's/.*: \([0-9]*\)   (.*/\1/')
    else
      log=results/n${n}_F/$spec.log
      { echo "== $(hostname) cpus $cpus, $mem GB, $(date -u '+%F %T')"; taskset -c $cpus ./a402657 -t $((2 * nc)) -m $mem -v -F $spec $n; echo "EXIT $?"; } > $log 2>&1
      v=$(grep 'bottom-left rectangle' $log | sed 's/.*= //')
    fi
    echo "$spec ${v:-FAILED} $(( ($(date +%s%N) - s) / 1000000 )) $nc $mem $(date -u +%T)" >> $res
  done
}

worker() {                              # worker "cores" mem QUEUE [K QUEUE ...]
  local cores="$1" mem=$2; shift 2
  runq "$cores" $mem "$1"; shift
  [ $# -ge 2 ] || return 0
  local k=$1; shift
  local arr=($cores) i per submem grp
  [ $k -gt ${#arr[@]} ] && k=${#arr[@]}
  per=$(( ${#arr[@]} / k ))
  submem=$(awk "BEGIN { printf \"%.2f\", $mem / $k }")
  for ((i = 0; i < k; i++)); do
    if [ $i -eq $((k - 1)) ]; then grp="${arr[*]:$((i * per))}"; else grp="${arr[*]:$((i * per)):$per}"; fi
    worker "$grp" $submem "$@" &
  done
  wait
}

worker "$(seq -s ' ' $c0 $c1)" $mem0 "$@"
echo "POOL-DONE cores $c0-$c1 $(date -u +%T)" >> $res
