#!/bin/bash
# mac_next.sh PID      (runs on the user's MacBook, in a Terminal tab; Ctrl-C stops it)
#
# Waits for the MacBook's current run (process PID) to finish its re-check block
# [1.089e16, 1.15e16) and then works on the TOP of the range toward 1e17, upward from 9.5e16,
# while the other machines come up from 1.5e16 (chain.sh).  A laptop must not hold a share of
# the range the others are working through: when it sleeps, the bound verified without a gap
# would stop.  Up here nothing waits for it.
#
# To do when the others get near 9.5e16: stop them there (their runs say --to 1e17) and give
# them only what this Mac has not finished by then.  mac.log says what that is.
cd "$(dirname "$0")" || exit 1
PID=$1
[ -n "$PID" ] || { echo "usage: mac_next.sh PID"; exit 2; }
echo "$(date '+%F %T') waiting for run $PID to finish"
while kill -0 "$PID" 2>/dev/null; do sleep 30; done
n=$(awk '/^U /{v=substr($2,4)+0; if(v>=1.089e16 && v<1.15e16) n++} END{print n+0}' mac.log)
if [ "$n" -lt 6100 ]; then
    echo "$(date '+%F %T') the previous run stopped early ($n of 6100 units of its block); nothing started"
    exit 1
fi
for block in "9.5e16 1e17" "9e16 9.5e16"; do
    set -- $block
    echo "$(date '+%F %T') starting [$1, $2)"
    caffeinate -i nice -n 5 ./gilbreath-live run --from "$1" --to "$2" --log mac.log --progress 300 || exit $?
done
