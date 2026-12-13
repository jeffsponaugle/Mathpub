#!/bin/bash
# mac_top.sh      (runs on the user's MacBook, in a Terminal tab; Ctrl-C stops it cleanly,
#                  starting it again continues where it was)
#
# The MacBook's share of the run to 1e17: the block [9.5e16, 1e17), upward from 9.5e16, with the
# split sieve (CPU threads for the small primes, this Mac's GPU for the large ones; see
# gpu/metal/gilbreath_metal.mm).  What is in mac.log stays done.  The run pauses by itself while
# the MacBook is on battery.
# To go back to the CPU only: Ctrl-C here, then run
#     caffeinate -i nice -n 5 ./gilbreath-live run --from 9.5e16 --to 1e17 --log mac.log --progress 300
# (the same block, the same log).
#
# SUPERSEDED on 2026-12-06 20:05 by mac_queue.sh, which runs this block and then the MacBook's
# further slices of the run to 1e18 (the user's decision of that evening).  Kept as a record.
#
# Nothing follows this block.  mac_next2.sh, which ran it until 2026-12-06 07:45, would have gone
# on to compute [9e16, 9.5e16) a second time as a cross-check; that repeat was dropped that day
# (the other machines do that range once).
#
# When the other machines get to 9.5e16 (their queues end there) and this block is not finished:
# give them what is left of it from the top down and stop this run where the two meet.
cd "$(dirname "$0")" || exit 1
echo "$(date '+%F %T') starting [9.5e16, 1e17) with the Metal build"
GILBREATH_METAL_THREADS=12 exec caffeinate -i nice -n 5 ./gilbreath-metal-live run --gpu --threads 2 --gpu-host 1 \
    --from 9.5e16 --to 1e17 --log mac.log --progress 300
