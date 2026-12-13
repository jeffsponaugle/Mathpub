#!/bin/sh
# wait_idle.sh "IP ALIAS NAME"... -- wait (up to 90 min) until each machine runs no search
# (no concat, no run_* shell), then print one line per machine and exit.
state() {                     # state "IP ALIAS NAME": prints "NAME: idle; last: ..." or "NAME: busy"
    set -- $1
    r=$(ssh -n -o BatchMode=yes -o ConnectTimeout=8 -o HostKeyAlias=$2 "jbs@$1" 'cd ~/src/math/A061955
        if pgrep -x concat > /dev/null || pgrep -f "^sh run_" > /dev/null; then echo busy
        else echo "idle; last: $(grep -E " end " runs/jobs.log | tail -1 | cut -c21-)"; fi' 2>/dev/null)
    echo "$3: ${r:-unreachable}"
}
for i in $(seq 1 180); do
    out=""
    for m in "$@"; do out="$out
$(state "$m")"; done
    echo "$out" | grep -qE ': (busy|unreachable)' || { echo "$(date '+%H:%M:%S') all idle$out"; exit 0; }
    sleep 30
done
echo "timed out after 90 min:$out"
