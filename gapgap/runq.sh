#!/bin/bash
# runq.sh NAME      (runs on a worker, in ~/gapgap/run; replaces chain.sh from 2026-12-05 22:30)
#
# Works through queue.NAME, one block per line, in order:
#
#     FROM TO [further options for `gilbreath run`, e.g. --stride 12 --offset 1,7]
#
# Lines starting with # do not count.  The machine's own options (threads, GPU) are in opts.NAME
# and are read again before every block.  When the queue is used up the script waits for more.
#
# For the coordinator (plan_queues.py on the user's Mac writes and deploys the queues):
#   - replace queue.NAME with mv, never in place, and keep every line up to and including the
#     one being worked on (NAME.queue.pos holds the number of finished blocks);
#   - restart the current block, e.g. after changing opts.NAME or the binary:
#         touch NAME.restart; kill -INT $(cat NAME.run.pid)
#   - stop for good (the block is resumable, the queue position is kept):
#         kill -INT $(cat NAME.run.pid)
cd "${RUNQ_DIR:-$HOME/gapgap/run}" || exit 1      # RUNQ_DIR: only for testing the script
NAME=$1
[ -n "$NAME" ] || { echo "usage: runq.sh NAME"; exit 2; }
say() { echo "$(date '+%F %T') $*" >> "$NAME.queue.out"; }
old=$(cat "$NAME.run.pid" 2>/dev/null)
if [ -n "$old" ] && kill -0 "$old" 2>/dev/null; then
    say "a run of this worker is still alive (pid $old); not starting a second one"
    exit 1
fi
echo $$ > "$NAME.queue.pid"
PRE="nice -n 5"
case "$NAME" in
    mathx-a) PRE="env CUDA_VISIBLE_DEVICES=0 nice -n 5" ;;
    mathx-b) PRE="env CUDA_VISIBLE_DEVICES=1 nice -n 5" ;;
esac
N=$(cat "$NAME.queue.pos" 2>/dev/null || echo 0)
waiting=0
tries=0
while :; do
    line=$(grep -v '^#' "queue.$NAME" 2>/dev/null | sed -n "$((N + 1))p")
    if [ -z "$line" ]; then
        [ $waiting -eq 0 ] && say "queue used up after $N blocks; waiting for more"
        waiting=1
        sleep 60
        continue
    fi
    waiting=0
    set -- $line
    from=$1; to=$2; shift 2
    opts=$(grep -v '^#' "opts.$NAME" 2>/dev/null | tr '\n' ' ')
    say "block $((N + 1)): [$from, $to) $* | $opts"
    $PRE ./gilbreath-live run --unit 1e11 --log "$NAME.log" --progress 300 $opts --from "$from" --to "$to" "$@" \
        > "$NAME.out" 2>&1 < /dev/null &
    pid=$!
    echo $pid > "$NAME.run.pid"
    command -v caffeinate >/dev/null && caffeinate -i -w $pid &      # a Mac: no idle sleep while it runs
    wait $pid
    rc=$?
    cp "$NAME.out" "$NAME.q$((N + 1)).out"
    if [ $rc -eq 0 ]; then
        N=$((N + 1))
        echo $N > "$NAME.queue.pos"
        tries=0
    elif [ $rc -eq 130 ] && [ -f "$NAME.restart" ]; then
        rm -f "$NAME.restart"
        say "block $((N + 1)) restarted on request"
    elif [ $rc -eq 130 ]; then
        say "block $((N + 1)) was interrupted; stopping"
        exit 1
    else
        tries=$((tries + 1))
        say "block $((N + 1)) ended with status $rc (see $NAME.q$((N + 1)).out), attempt $tries"
        if [ $tries -ge 3 ]; then
            say "giving up after three attempts"
            exit 1
        fi
        sleep 60
    fi
done
