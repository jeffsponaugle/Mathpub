#!/bin/bash
# phase2.sh NAME OFFSET STRIDE FROM THREADS [SIEVE_KB]   (runs on a worker, in ~/gapgap/run)
# Waits for the block that is running now to finish cleanly, then joins the interleaved run
# from FROM upward: this machine takes the units with index = OFFSET (mod STRIDE), so all the
# machines advance the same frontier together.  Blocks below FROM belong to single machines.
#
# Safety net: the block 1e16..1.15e16 belongs to the user's working laptop, which pauses
# whenever it is unplugged.  Unless that laptop has reported its block finished (it then
# creates the file skip_macblock here), the unfinished part of that block is shared first.
cd ~/gapgap/run || exit 1
NAME=$1; OFFSET=$2; STRIDE=$3; FROM=$4; THREADS=$5; SIEVE=${6:-0}
say() { echo "$(date '+%F %T') $*" >> "$NAME.phase2.out"; }
echo $$ > "$NAME.phase2.pid"
: > "$NAME.phase2.out"
say "armed: after the current block, units = $OFFSET (mod $STRIDE) from $FROM"
while pgrep -x gilbreath-live >/dev/null; do sleep 30; done
if grep -q "^interrupted" "$NAME.out" || ! grep -q " 0 not certified, 0 errors" "$NAME.out"; then
    say "the block did not finish cleanly; phase 2 NOT started"
    exit 1
fi
mv "$NAME.out" "$NAME.phase1.out"
KEEPAWAKE=""
command -v caffeinate >/dev/null && KEEPAWAKE="caffeinate -i"
RUN="$KEEPAWAKE nice -n 5 ./gilbreath-live run --unit 1e11 --threads $THREADS --sieve-kb $SIEVE --stride $STRIDE --offset $OFFSET --log $NAME.log --progress 300"
if [ ! -f skip_macblock ]; then
    say "block finished; doing the laptop's block 1.013e16..1.15e16 first"
    if ! $RUN --from 1.013e16 --to 1.15e16 > "$NAME.out" 2>&1 < /dev/null; then
        say "that step failed or was interrupted; phase 2 NOT started"
        exit 1
    fi
    mv "$NAME.out" "$NAME.macblock.out"
fi
say "starting phase 2"
exec $RUN --from "$FROM" --to 1e17 > "$NAME.out" 2>&1 < /dev/null
