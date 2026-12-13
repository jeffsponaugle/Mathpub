#!/bin/bash
# mac_queue.sh    (runs on the user's MacBook, in a Terminal tab; Ctrl-C stops it cleanly,
#                  starting it again continues where it was)
#
# The MacBook's blocks of the run to 1e18, one after the other: the lines "FROM TO" of
# queues/queue.mac, which plan_queues.py writes (the other machines' queues leave these blocks
# out).  The user said on 6 Dec 2026 to keep the MacBook going after its first block
# [9.5e16, 1e17); before that, mac_top.sh ran that one block and nothing was to follow.
# On 9 Dec 2026 at 20:13 the user took the MacBook out of the run: queues/queue.mac now lists only
# the parts it finished (plan_queues.py, MAC_IN_RUN), so started again this script passes over
# them and ends.  Do not start it unless the user brings the MacBook back.
#
# Each block runs with the split sieve (CPU threads for the small primes, this Mac's GPU for the
# large ones; see gpu/metal/gilbreath_metal.mm) and appends to mac.log.  What is in mac.log stays
# done, so a finished block is passed over in a moment.  The run pauses by itself while the
# MacBook is on battery.  The queue file is read again before every block, so the blocks that
# have not been started can be planned anew while this runs (never change the lines above the
# one being worked on).  When the queue is used up the script ends.
#
# To go back to the CPU only for a block: Ctrl-C here, then
#     caffeinate -i nice -n 5 ./gilbreath-live run --from FROM --to TO --log mac.log --progress 300
cd "$(dirname "$0")" || exit 1
n=0
while :; do
    n=$((n + 1))
    line=$(grep -v '^#' queues/queue.mac 2>/dev/null | sed -n "${n}p")
    if [ -z "$line" ]; then
        echo "$(date '+%F %T') queue used up after $((n - 1)) blocks"
        exit 0
    fi
    set -- $line
    echo "$(date '+%F %T') block $n: [$1, $2) with the Metal build"
    GILBREATH_METAL_THREADS=12 caffeinate -i nice -n 5 ./gilbreath-metal-live run --gpu --threads 2 --gpu-host 1 \
        --from "$1" --to "$2" --log mac.log --progress 300
    rc=$?
    if [ $rc -ne 0 ]; then
        echo "$(date '+%F %T') block $n ended with status $rc; stopping here (./mac_queue.sh goes on from where it was)"
        exit $rc
    fi
done
