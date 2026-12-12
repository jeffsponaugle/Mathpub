#!/bin/sh
# runq2.sh -- job queue runner for a003034_verify; several copies can run side by side on
# one machine, each taking the next free job of the queue file.
#
# Why several copies: before the search starts, a003034_verify cuts it into work units with
# one thread, which takes up to a minute for 21 lines; with two runs side by side the other
# one keeps the cores busy meanwhile.  The version without work sharing between threads
# (used up to level 13 of 21 lines) also ended every run with a tail in which a few very
# long units kept a few threads busy and the other cores idle; for it 3 or 4 copies ran side
# by side.
#
#   queue file one job per line:  <n> <T> <tag> [options of a003034_verify ...]
#              e.g.   21 12 fast.p07of40 -fast -key 3,0,7 -split 2 -part 7/40      (# = comment)
#   output     results/n<n>_T<T>_<tag>_<vmN>.out   the program's report (class list)
#              results/n<n>_T<T>_<tag>_<vmN>.err   start time, progress lines, exit code, end time
#              results/n<n>_T<T>_<tag>_<vmN>.done  marker: finished, never run again
#              results/n<n>_T<T>_<tag>_<vmN>.lock  directory, exists while a runner has the job
#
# A job is skipped if it is finished (.done), taken (.lock), or was started by the older
# runq.sh (an .err file without .lock and .done).  If the program fails (exit status not
# 0), its output is kept as .failed.out / .failed.err, the job becomes free again and the
# runner stops, so a program that fails every time cannot use up the queue.  The queue file is read again after every
# job, so it can be changed while runners are working (replace it with mv, do not edit it
# in place); with nothing to do a runner looks again once a minute.
#
# Environment (all optional):
#   QUEUE     the queue file (default queue.txt)
#   EXE       the program (default ./a003034_verify)
#   AFTER     another queue file: no job is started while a job of that file is still
#             waiting (neither finished nor taken by a runner).  Used to line up the next
#             level behind the current one:
#                 QUEUE=queue14.txt EXE=./a003034_verify2 AFTER=queue.txt ./runq2.sh
#   THREADS   threads per job (default: all cores)
#
#   start W runners:   for w in 1 2 3 4; do (nohup ./runq2.sh > runq2.$w.log 2>&1 < /dev/null &); sleep 2; done
#   stop:              touch HALT      every runner leaves after its current job (rm HALT before restarting)
#   after a crash:     ./runq2.sh -clean      removes the locks (and partial output) of jobs whose
#                      runner is gone, so that they run again; do this before starting runners
cd "$(dirname "$0")" || exit 1
mkdir -p results

if [ "$1" = "-clean" ]; then
    for l in results/*.lock; do
        [ -d "$l" ] || continue
        f=${l%.lock}
        if [ -f "$f.done" ]; then rm -rf "$l"; continue; fi
        pid=$(cat "$l/pid" 2>/dev/null)
        if [ -n "$pid" ] && grep -q runq2 "/proc/$pid/cmdline" 2>/dev/null; then continue; fi
        echo "stale: $f (will run again)"
        rm -rf "$l"; rm -f "$f.err" "$f.out"
    done
    exit 0
fi

QUEUE=${QUEUE:-queue.txt}
EXE=${EXE:-./a003034_verify}
H=$(hostname | sed 's/^jeff-model/vm/')
TH=${THREADS:-$(nproc)}

# is every job of the queue file $AFTER finished or taken?  (no AFTER: yes)
gate_open() {
    [ -z "$AFTER" ] && return 0
    while read -r n T tag opts; do
        case "$n" in ""|\#*) continue ;; esac
        [ -f "results/n${n}_T${T}_${tag}_$H.done" ] || [ -d "results/n${n}_T${T}_${tag}_$H.lock" ] || return 1
    done < "$AFTER"
    return 0
}

echo "$(date -u) runner $$: queue $QUEUE, program $EXE, $TH threads${AFTER:+, waiting for $AFTER}"
while :; do
    [ -f HALT ] && { echo "$(date -u) HALT found, leaving"; exit 0; }
    if ! gate_open; then sleep 60; continue; fi
    ran=""
    while read -r n T tag opts; do
        case "$n" in ""|\#*) continue ;; esac
        f=results/n${n}_T${T}_${tag}_$H
        [ -f "$f.done" ] && continue
        [ -d "$f.lock" ] && continue
        [ -f "$f.err" ] && continue                 # started by the older runq.sh
        mkdir "$f.lock" 2>/dev/null || continue     # another runner was faster
        echo $$ > "$f.lock/pid"
        echo "$(date -u) start n=$n T=$T $tag $opts"
        date -u >> "$f.err"
        $EXE "$n" "$T" -t "$TH" $opts > "$f.out" 2>> "$f.err" < /dev/null
        rc=$?
        echo "exit $rc" >> "$f.err"
        date -u >> "$f.err"
        if [ "$rc" != 0 ]; then                     # keep the evidence, free the job, stop
            mv "$f.err" "$f.failed.err"; mv "$f.out" "$f.failed.out"; rm -rf "$f.lock"
            echo "$(date -u) FAILED n=$n T=$T $tag (exit $rc): output kept as $f.failed.*; this runner stops"
            exit 1
        fi
        touch "$f.done"
        rm -rf "$f.lock"
        echo "$(date -u) end   n=$n T=$T $tag: $(head -1 "$f.out")"
        ran=1
        break
    done < "$QUEUE"
    [ -z "$ran" ] && sleep 60
done
