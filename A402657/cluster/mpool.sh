#!/bin/bash
# usage: mpool.sh N SIBLING_OFFSET BUDGET_GB JOBS FIRST-LAST [FIRST-LAST ...]
#
# Memory-aware pool for the second program (verify/a402657_check).  JOBS is a file with one job per line,
#     W H W2 H2 GB
# = the tilings of N x N whose bottom-left rectangle is W x H and whose second rectangle of the bottom row is
# W2 x H2 (W2 = 0: the whole class W x H), with an estimate of the memory the job needs.  Each FIRST-LAST is one
# worker with those cores (core c = CPUs c and c + SIBLING_OFFSET).  A free worker takes the first job of JOBS
# whose estimate fits into BUDGET_GB minus the estimates of the jobs now running; if none fits it waits (if
# nothing is running at all it takes the first job regardless).  The second program itself has no memory limit.
# Results: results/nN_split.txt ("WxH_W2xH2 value ms cores GB time"), logs in results/nN_splitF/.
#
# A class can be listed whole and, further down, in parts.  A part is then dropped without being run
#   - if the whole class has a value by the time the part's turn comes (the parts were only a fallback), or
#   - if another part of the same class has FAILED (the class cannot be completed, so the rest is wasted work);
# so list the largest parts of a class first.  Dropped jobs are noted in results/nN_split_skipped.txt.
#
# Environment:
#   CHECKER     the program (default ./verify/a402657_check)
#   VLIMIT_GB   if set, every job runs with this address-space limit (ulimit -v, in GiB).  The second program
#               takes its tables with mmap and stops with "out of memory" when the limit is reached, so a job
#               that needs more than the machine has ends as FAILED instead of being killed by the kernel
#               together with whatever else is running.  Set it about 1 GiB above the memory a job may use.
#   CHKOPTS     extra options for the program (for example -v: one line per row in the log)
n=$1; off=$2; budget=$3; jobs=$4; shift 4
cd ~/src/math/A402657 || exit 1
chk=${CHECKER:-./verify/a402657_check}
res=results/n${n}_split.txt; run=results/n${n}_splitrun; lock=$jobs.lock; skipped=results/n${n}_split_skipped.txt
mkdir -p results/n${n}_splitF $run; rm -f $run/*

take() {        # take NAME: prints the job taken, or WAIT, or nothing when JOBS is empty
  flock "$lock" awk -v budget="$budget" -v run="$run" -v jobs="$jobs" -v me="$1" -v res="$res" -v skipped="$skipped" '
    BEGIN {
      used = 0; cmd = "cat " run "/* 2>/dev/null"; while ((cmd | getline x) > 0) used += x; close(cmd)
      while ((getline line < res) > 0) {                # what the results say so far
        split(line, f, " "); k = split(f[1], g, "_")
        if (k == 1 && f[2] ~ /^[0-9]+$/) whole[g[1]] = 1
        if (k == 2 && f[2] == "FAILED") pfail[g[1]] = 1
      }
      close(res)
      n = 0; dropped = 0
      while ((getline line < jobs) > 0) {
        if (line == "") continue
        split(line, f, " "); c = f[1] "x" f[2]
        if (f[3] != 0 && (c in whole)) { print line "   # not run: the whole class has a value" >> skipped; dropped++; continue }
        if (f[3] != 0 && (c in pfail)) { print line "   # not run: another part of the class failed" >> skipped; dropped++; continue }
        L[++n] = line
      }
      close(jobs); close(skipped)
      pick = 0
      for (i = 1; i <= n; i++) { split(L[i], f, " "); if (used + f[5] <= budget) { pick = i; break } }
      if (!pick && used == 0 && n > 0) pick = 1
      if (pick || dropped) {
        printf "" > jobs; for (i = 1; i <= n; i++) if (i != pick) print L[i] >> jobs; close(jobs)
      }
      if (n == 0) exit
      if (!pick) { print "WAIT"; exit }
      split(L[pick], f, " "); print f[5] > (run "/" me); close(run "/" me)
      print L[pick]
    }'
}

worker() {      # worker NAME FIRST-LAST
  local me=$1 c0=${2%-*} c1=${2#*-} cpus="" c nc=0 job s log v tag args gb
  for ((c = c0; c <= c1; c++)); do cpus="$cpus,$c,$((c + off))"; nc=$((nc + 1)); done; cpus=${cpus#,}
  while :; do
    job=$(take $me)
    [ -z "$job" ] && break
    if [ "$job" = WAIT ]; then sleep 15; continue; fi
    set -- $job; gb=$5
    if [ "$3" = 0 ]; then tag="${1}x${2}"; args="$1 $2"; else tag="${1}x${2}_${3}x${4}"; args="$1 $2 $3 $4"; fi
    s=$(date +%s%N); log=results/n${n}_splitF/$tag.log
    {
      echo "== $(hostname) cpus $cpus, estimate $gb GB, limit ${VLIMIT_GB:-none} GiB, $(date -u '+%F %T')"
      ( [ -n "$VLIMIT_GB" ] && ulimit -v $((VLIMIT_GB * 1048576)); exec taskset -c $cpus $chk reducedclass $n $args -t $((2 * nc)) $CHKOPTS )
      echo "EXIT $?"
    } > $log 2>&1
    v=$(grep '^reducedclass' $log | sed 's/.*: \([0-9]*\)   (.*/\1/')
    echo "$tag ${v:-FAILED} $(( ($(date +%s%N) - s) / 1000000 )) $nc $gb $(date -u +%T)" >> $res
    rm -f $run/$me
  done
}

i=0
for r in "$@"; do worker w$i "$r" & i=$((i + 1)); done
wait
echo "MPOOL-DONE $(date -u +%T)" >> $res
