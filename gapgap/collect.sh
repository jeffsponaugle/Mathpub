#!/bin/bash
# Fetch the remote logs, merge them with the local ones and report what is verified so far.
# Extra arguments go to `gilbreath report`, e.g.  ./collect.sh --pi-every 1e14
set -e
cd "$(dirname "$0")"
mkdir -p logs
ARGS=("$@")   # the loop below reuses the positional parameters
HOSTS=("atom1 jbs@10.1.30.36" "atom2 jbs@10.1.30.37" "atom3 jbs@10.1.30.38" "atom4 jbs@10.1.30.39" "m5 jbs@10.1.1.212" "studio jeffsponauglejbs@10.1.10.6" "mathx-a jbs@10.1.30.41" "mathx-b jbs@10.1.30.41")
# Since 11 Dec 2026 the fleet scripts run on the Studio, which is a worker too: its own log is copied, not fetched.
here() { [ "${1%@*}" = "$(id -un)" ] && /sbin/ifconfig 2>/dev/null | grep -q "inet ${1#*@} "; }
for entry in "${HOSTS[@]}"; do
    set -- $entry
    if here "$2"; then
        cp "$HOME/gapgap/run/$1.log" "logs/$1.log" || echo "warning: no log from $1" >&2
    else
        scp -q -o BatchMode=yes "$2:gapgap/run/$1.log" "logs/$1.log" || echo "warning: no log from $1" >&2
    fi
done
# the frozen copies of milestone.sh (logs/verified-*.log, logs/step-*.log) are made from all.log, not sources
cat gilbreath.log $(ls mac*.log 2>/dev/null) $(ls logs/*.log | grep -v '/all\.log$' | grep -v '/verified-' | grep -v '/step-') > logs/all.log
./gilbreath-live report --log logs/all.log "${ARGS[@]}" 2>/dev/null || ./gilbreath report --log logs/all.log "${ARGS[@]}"
