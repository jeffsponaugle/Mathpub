#!/bin/bash
# switch_to_runq.sh NAME      (on a worker: bash -s NAME < switch_to_runq.sh)
# Stops the worker's current run (resumable) and starts runq.sh, which continues with line
# N+1 of queue.NAME.  Needs runq.sh, queue.NAME and opts.NAME in ~/gapgap/run.
cd ~/gapgap/run || exit 1
NAME=$1
for f in runq.sh "queue.$NAME" "opts.$NAME"; do [ -f "$f" ] || { echo "missing $f"; exit 1; }; done
chmod +x runq.sh
old=$(cat "$NAME.queue.pid" 2>/dev/null)
if [ -n "$old" ] && kill -0 "$old" 2>/dev/null; then echo "runq.sh is already running for $NAME (pid $old)"; exit 1; fi
pid=$(ps -Ao pid=,args= | awk -v n="--log $NAME.log" '$2 ~ /gilbreath-live$/ && index($0, n) {print $1}')
if [ -n "$pid" ]; then
    echo "stopping run $pid"
    kill -INT $pid
    for i in $(seq 1 60); do kill -0 $pid 2>/dev/null || break; sleep 1; done
    kill -0 $pid 2>/dev/null && { echo "run $pid did not stop"; exit 1; }
    cp "$NAME.out" "$NAME.before-runq.out"
else
    echo "no run of $NAME found; starting the queue anyway"
fi
if command -v setsid >/dev/null; then nohup setsid ./runq.sh "$NAME" > /dev/null 2>&1 < /dev/null &
else nohup ./runq.sh "$NAME" > /dev/null 2>&1 < /dev/null & fi
sleep 25
cat "$NAME.queue.out"
head -4 "$NAME.out" | cut -c1-230
p=$(cat "$NAME.run.pid"); ps -o pid=,nice=,args= -p "$p" | cut -c1-200
