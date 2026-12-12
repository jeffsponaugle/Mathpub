#!/usr/bin/env bash
#
# run_search.sh - unattended a(19) hunt for A248757 on one x86 box.
#
# Phases (each resumable from its checkpoint; rerun the script after a
# reboot and it continues where it stopped):
#   r1  [ 700000, 1400000)  survivors already sieved to 1e10 (r1_1e10.txt)
#   r2  [1400000, 2000000)  sieve to 5e10, then gwnum tests
#   r3  [2000000, 3000000)  sieve to 1e11, then gwnum tests
# Sieve depths follow the break-even rule in README.md (q* ~ d*T*R).
#
# Stops as soon as gwprp prints a HIT: gwprp only prints "HIT: n" once every
# smaller candidate is resolved, so the first hit is a(19).
#
#   nohup ./run_search.sh [workers] > runs/search.log 2>&1 < /dev/null &
#
set -u
cd "$(dirname "$0")"
WORKERS=${1:-48}
mkdir -p runs

hit() { cat runs/gw_*.out 2>/dev/null | grep -m1 '^HIT:'; }
say() { echo "[$(date -u '+%F %T')] $*"; }

prp() {    # tag survivors
    if [ -n "$(hit)" ]; then return 0; fi
    say "prp $1: $(grep -vc '^#' "$2") candidates in $2, $WORKERS workers"
    ./gwprp -f "$2" -t "$WORKERS" -a -c "runs/gw_$1.ckpt" -l "runs/gw_$1.log" \
        >> "runs/gw_$1.out" 2>> "runs/gw_$1.err" &
    local pid=$!
    while kill -0 "$pid" 2>/dev/null; do
        if grep -q '^HIT:' "runs/gw_$1.out"; then
            say "HIT in $1: $(grep -m1 '^HIT:' "runs/gw_$1.out") - stopping"
            kill "$pid"
            break
        fi
        sleep 60
    done
    wait "$pid"
    say "prp $1: finished ($(tail -n1 "runs/gw_$1.err" | tr '\r' ' '))"
}

sieve() {  # tag N1 N2 bound
    if [ -n "$(hit)" ]; then return 0; fi
    say "sieve $1: [$2, $3) to $4"
    ./a248757 -S -s "$2" -e "$3" -B "$4" -t "$(nproc)" -c "runs/$1.ckpt" \
        -o "runs/$1_sv.txt" > "runs/$1_sieve.log" 2>&1
    say "sieve $1: $(grep -vc '^#' "runs/$1_sv.txt") survivors"
}

# Let a still-running r1 sieve finish first.
while pgrep -f 'a248757 -S -s 700000 ' > /dev/null; do sleep 30; done
[ -s runs/r1_1e10.txt ] || { say "runs/r1_1e10.txt missing"; exit 1; }

# One-time throughput check on real work: the first 48 candidates with 48
# pinned workers (one per core), then the next 96 with 96 (SMT siblings
# too). Keep whichever finishes more tests per second.
if [ ! -f runs/workers ] && [ ! -f runs/gw_r1.ckpt ]; then
    a=$(grep -v '^#' runs/r1_1e10.txt | sed -n 49p)
    b=$(grep -v '^#' runs/r1_1e10.txt | sed -n 145p)
    t0=$(date +%s)
    ./gwprp -f runs/r1_1e10.txt -e "$a" -t 48 -a -c runs/gw_r1.ckpt \
        -l runs/gw_r1.log >> runs/gw_r1.out 2>> runs/gw_r1.err
    t1=$(date +%s)
    ./gwprp -f runs/r1_1e10.txt -e "$b" -t 96 -a -c runs/gw_r1.ckpt \
        -l runs/gw_r1.log >> runs/gw_r1.out 2>> runs/gw_r1.err
    t2=$(date +%s)
    if [ $((96 * (t1 - t0))) -gt $((48 * (t2 - t1))) ]; then
        echo 96 > runs/workers
    else
        echo 48 > runs/workers
    fi
    say "throughput check: 48 tests/$((t1 - t0))s with 48 workers," \
        "96 tests/$((t2 - t1))s with 96 -> using $(cat runs/workers)"
fi
[ $# -eq 0 ] && [ -f runs/workers ] && WORKERS=$(cat runs/workers)

say "start, $WORKERS gwprp workers"
prp r1 runs/r1_1e10.txt
sieve r2 1400000 2000000 5e10
prp r2 runs/r2_sv.txt
sieve r3 2000000 3000000 1e11
prp r3 runs/r3_sv.txt
say "done: $(hit || echo 'no hit below 3e6')"
