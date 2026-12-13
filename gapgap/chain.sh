#!/bin/bash
# chain.sh NAME      (runs on a worker, in ~/gapgap/run; NAME selects the role at the bottom)
#
# Layout of the work (unit = 1e11), as planned on 2026-12-05 15:40:
#   Spark blocks    atom3 [1e14,2.75e15)  atom1 [2.75e15,4.875e15)  atom4 [5.3e15,7.39e15)
#                   atom2 [7.7e15,9.575e15); the tops of the last three are done by mathx
#   Mac blocks      MacBook [1e16,1.089e16)   M5 [1.15e16,1.261e16)   Studio [1.32e16,1.433e16)
#   fill-ins        [1.089e16,1.15e16) [1.261e16,1.32e16) [1.433e16,1.5e16): units by index mod 10,
#                   Spark K takes K and K+5, mathx's two processes take 4 and 9
#   frontier        [1.5e16,1e17): units by index mod 12 -- Spark K takes K and K+6, the M5 4,
#                   the Studio 10, mathx's two processes 5 and 11
# A Mac block is redone by the Sparks unless its owner was seen to finish it: the user's working
# Mac then creates skip_macblock / skip_m5block / skip_studioblock here (macblock_watch.sh).
# The Sparks work on the frontier until then, and give the Macs until 21:30.
cd ~/gapgap/run || exit 1
NAME=$1
say() { echo "$(date '+%F %T') $*" >> "$NAME.phase2.out"; }
echo $$ > "$NAME.phase2.pid"
: > "$NAME.phase2.out"
N=1
step() { # label from to stride offsets   (uses $RUN)
    say "step $1: [$2, $3), units = $5 (mod $4)"
    $RUN --from "$2" --to "$3" --stride "$4" --offset "$5" > "$NAME.out" 2>&1 < /dev/null
    local rc=$?
    mv "$NAME.out" "$NAME.step$N.$1.out"; N=$((N + 1))
    if [ $rc -eq 130 ]; then say "step $1 was interrupted; stopping"; exit 1; fi
    [ $rc -ne 0 ] && say "step $1 ended with status $rc (see its .out); continuing"
}
wait_block() {
    say "armed: waiting for the current block"
    while pgrep -x gilbreath-live >/dev/null; do sleep 30; done
    if grep -q "^interrupted" "$NAME.out" || ! grep -q " 0 not certified, " "$NAME.out"; then
        say "the block did not finish cleanly; nothing further started"
        exit 1
    fi
    mv "$NAME.out" "$NAME.phase1.out"
}
spark() { # K
    local K=$1
    wait_block
    [ -f gilbreath-next ] && cp gilbreath-next gilbreath-live   # same code plus --offset lists
    RUN="nice -n 5 ./gilbreath-live run --unit 1e11 --threads 20 --gpu --log $NAME.log --progress 300"
    step fill1 1.089e16 1.15e16 10 "$K,$((K + 5))"
    step fill2 1.261e16 1.32e16 10 "$K,$((K + 5))"
    step fill3 1.433e16 1.5e16 10 "$K,$((K + 5))"
    local DEADLINE F=15
    DEADLINE=$(date -d "2026-12-05 21:30" +%s)
    while { [ ! -f skip_macblock ] || [ ! -f skip_m5block ] || [ ! -f skip_studioblock ]; } &&
          [ "$(date +%s)" -lt "$DEADLINE" ]; do
        step "front$F" "${F}e15" "$((F + 1))e15" 12 "$K,$((K + 6))"
        F=$((F + 1))
    done
    [ -f skip_macblock ] || step macblock 1e16 1.089e16 4 "$K"
    [ -f skip_m5block ] || step m5block 1.15e16 1.261e16 4 "$K"
    [ -f skip_studioblock ] || step studioblock 1.32e16 1.433e16 4 "$K"
    say "open-ended: [${F}e15, 1e17), units = $K,$((K + 6)) (mod 12)"
    exec $RUN --from "${F}e15" --to 1e17 --stride 12 --offset "$K,$((K + 6))" > "$NAME.out" 2>&1 < /dev/null
}
mac() { # OFFSET THREADS SIEVE_KB
    wait_block
    say "open-ended: [1.5e16, 1e17), units = $1 (mod 12)"
    exec caffeinate -i nice -n 5 ./gilbreath-live run --unit 1e11 --threads "$2" --sieve-kb "$3" \
        --log "$NAME.log" --progress 300 --from 1.5e16 --to 1e17 --stride 12 --offset "$1" > "$NAME.out" 2>&1 < /dev/null
}
mathx() { # CARD HALF FILL_OFFSET FRONT_OFFSET     (one process per GPU card)
    RUN="env CUDA_VISIBLE_DEVICES=$1 nice -n 5 ./gilbreath-live run --unit 1e11 --threads 29 --gpu --log $NAME.log --progress 300"
    step help2 9.575e15 1e16 2 "$2"
    step help1 4.875e15 5.3e15 2 "$2"
    step help4 7.39e15 7.7e15 2 "$2"
    step fill1 1.089e16 1.15e16 10 "$3"
    step fill2 1.261e16 1.32e16 10 "$3"
    step fill3 1.433e16 1.5e16 10 "$3"
    say "open-ended: [1.5e16, 1e17), units = $4 (mod 12)"
    exec $RUN --from 1.5e16 --to 1e17 --stride 12 --offset "$4" > "$NAME.out" 2>&1 < /dev/null
}
case "$NAME" in
    atom3) spark 0 ;;
    atom1) spark 1 ;;
    atom4) spark 2 ;;
    atom2) spark 3 ;;
    m5) mac 4 18 1024 ;;
    studio) mac 10 24 1024 ;;
    mathx-a) mathx 0 0 4 5 ;;
    mathx-b) mathx 1 1 9 11 ;;
    *) say "unknown worker $NAME"; exit 1 ;;
esac
