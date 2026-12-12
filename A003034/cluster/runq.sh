#!/bin/sh
# runq.sh -- run the jobs listed in queue.txt one after another with a003034_verify
# (the independent search program of ../verify).  Lives next to the binary on each VM
# (~/src/math/A003034/verify).
#
#   queue.txt  one job per line:  <n> <T> <tag> [options of a003034_verify ...]
#              e.g.   21 11 fast -fast -key 3,0,7          (lines starting with # are ignored)
#   output     results/n<n>_T<T>_<tag>_<vmN>.out   the program's report (class list)
#              results/n<n>_T<T>_<tag>_<vmN>.err   start time, progress lines, exit code, end time
#              results/n<n>_T<T>_<tag>_<vmN>.done  marker; a job with a marker is skipped
#
# queue.txt is read again after every job, so jobs can be appended while this runs; with
# nothing left to do the script sleeps and looks again once a minute.
# Stop after the current job:  touch STOP   (remove the file before starting again).
# A job that was cut off (VM stopped) starts over the next time, unless its own options
# (-log) make it resumable.
#
# start:  (nohup ./runq.sh > runq.log 2>&1 < /dev/null &)
cd "$(dirname "$0")" || exit 1
mkdir -p results
H=$(hostname | sed 's/^jeff-model/vm/')
TH=${THREADS:-$(nproc)}
while :; do
    [ -f STOP ] && { echo "$(date -u) STOP found, leaving"; exit 0; }
    ran=""
    while read -r n T tag opts; do
        case "$n" in ""|\#*) continue ;; esac
        f=results/n${n}_T${T}_${tag}_$H
        [ -f "$f.done" ] && continue
        echo "$(date -u) start n=$n T=$T $tag $opts"
        date -u >> "$f.err"
        ./a003034_verify "$n" "$T" -t "$TH" $opts > "$f.out" 2>> "$f.err" < /dev/null
        echo "exit $?" >> "$f.err"
        date -u >> "$f.err"
        touch "$f.done"
        echo "$(date -u) end   n=$n T=$T $tag: $(head -1 "$f.out")"
        ran=1
        break
    done < queue.txt
    [ -z "$ran" ] && sleep 60
done
