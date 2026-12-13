#!/bin/bash
# Progress of the Gilbreath runs: the remote machines (name, ssh target) and this Mac.
cd "$(dirname "$0")"
HOSTS=("atom1 jbs@10.1.30.36" "atom2 jbs@10.1.30.37" "atom3 jbs@10.1.30.38" "atom4 jbs@10.1.30.39" "m5 jbs@10.1.1.212" "studio jeffsponauglejbs@10.1.10.6" "mathx-a jbs@10.1.30.41" "mathx-b jbs@10.1.30.41")
# Since 11 Dec 2026 the fleet scripts run on the Studio, which is a worker too: its own state is read here, not over ssh.
here() { [ "${1%@*}" = "$(id -un)" ] && /sbin/ifconfig 2>/dev/null | grep -q "inet ${1#*@} "; }
for entry in "${HOSTS[@]}"; do
    set -- $entry
    echo "== $1"
    cmd="cd ~/gapgap/run 2>/dev/null && { head -1 $1.out | sed 's/^gilbreath run: /   range /'; grep -h 'taking the units' $1.out | sed 's/^/   /'; tail -1 $1.out | grep units, | sed 's/^/   /'; echo \"   units logged: \$(grep -c '^U ' $1.log)  errors: \$(grep -c '^E ' $1.log)  running: \$(if [ -f $1.run.pid ]; then kill -0 \$(cat $1.run.pid) 2>/dev/null && echo yes || echo NO; else pgrep -x gilbreath-live >/dev/null && echo yes || echo NO; fi)\"; if [ -f $1.queue.out ]; then echo \"   queue: block \$((\$(cat $1.queue.pos 2>/dev/null || echo 0) + 1)) of \$(grep -vc '^#' queue.$1); \$(tail -1 $1.queue.out)\"; else tail -1 $1.phase2.out 2>/dev/null | sed 's/^/   next: /'; fi; command -v pmset >/dev/null && pmset -g batt | head -1 | sed 's/^Now drawing from/   power:/'; true; }"
    if here "$2"; then
        bash -c "$cmd" || echo "   unreadable"
    else
        ssh -o BatchMode=yes -o ConnectTimeout=8 "$2" "$cmd" || echo "   unreachable"
    fi
done
if [ ! -x ./gilbreath-metal-live ]; then   # not on the MacBook: its run cannot be seen from here
    [ -f mac.log ] && echo "== mac (out of the run since 9 Dec 2026)
   units logged: $(grep -c '^U ' mac.log)  last: $(grep '^U ' mac.log | tail -1 | grep -o 'lo=[0-9]*')"
    exit 0
fi
echo "== mac (this machine)"
if [ -f mac.log ]; then
    echo "   units logged: $(grep -c '^U ' mac.log)  last: $(grep '^U ' mac.log | tail -1 | grep -o 'lo=[0-9]*')  running: $( { pgrep -x gilbreath-live >/dev/null || pgrep -x gilbreath-metal-live >/dev/null; } && echo yes || echo NO)"
    pmset -g batt | head -1 | sed 's/^Now drawing from/   power:/'
else
    echo "   no mac.log"
fi
