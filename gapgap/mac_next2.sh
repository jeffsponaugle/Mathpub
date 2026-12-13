#!/bin/bash
# mac_next2.sh PID      (runs on the user's MacBook, in a Terminal tab; Ctrl-C stops it)
#
# Like mac_next.sh, but with the Metal build: when the MacBook's current run (process PID) has
# finished its re-check block [1.089e16, 1.15e16), it works on the TOP of the range toward 1e17,
# upward from 9.5e16, with the split sieve (CPU threads for the small primes, this Mac's GPU for
# the large ones; see gpu/metal/gilbreath_metal.mm).  About 40% faster than the CPU alone.
# To go back to the CPU only: Ctrl-C here, then run
#     caffeinate -i nice -n 5 ./gilbreath-live run --from 9.5e16 --to 1e17 --log mac.log --progress 300
# (the same block, the same log; what is done stays done).
#
# To do when the other machines get near 9.5e16: stop them there (their queues end at 9.5e16)
# and give them only what this Mac has not finished by then.  mac.log says what that is.
#
# SUPERSEDED on 2026-12-06 07:46 by mac_top.sh, which runs the same block and nothing after it.
# This script went on to compute [9e16, 9.5e16) a second time as a cross-check; that repeat was
# dropped, and the second block is no longer in the list below.
cd "$(dirname "$0")" || exit 1
PID=$1
[ -n "$PID" ] || { echo "usage: mac_next2.sh PID"; exit 2; }
echo "$(date '+%F %T') waiting for run $PID to finish"
while kill -0 "$PID" 2>/dev/null; do sleep 30; done
n=$(awk '/^U /{v=substr($2,4)+0; if(v>=1.089e16 && v<1.15e16) n++} END{print n+0}' mac.log)
if [ "$n" -lt 6100 ]; then
    echo "$(date '+%F %T') the previous run stopped early ($n of 6100 units of its block); nothing started"
    exit 1
fi
if [ -f logs/gpu-validation/metal/macbook-trial.log ] && ! grep -q 'trial of the Metal build' mac.log; then
    # the units the Metal build computed in its trial on 2026-12-06 (validated separately) count too
    { echo "# the next lines: trial of the Metal build on 2026-12-06 00:00-00:10 PST, run with its own log and merged here"
      grep '^U ' logs/gpu-validation/metal/macbook-trial.log; } >> mac.log
fi
for block in "9.5e16 1e17"; do
    set -- $block
    echo "$(date '+%F %T') starting [$1, $2) with the Metal build"
    GILBREATH_METAL_THREADS=12 caffeinate -i nice -n 5 ./gilbreath-metal-live run --gpu --threads 2 --gpu-host 1 \
        --from "$1" --to "$2" --log mac.log --progress 300 || exit $?
done
