#!/usr/bin/env bash
#
# run_split.sh - A248757 a(19) hunt shared by two machines.
#
#   nohup ./run_split.sh ME W1 W2 [workers] >> runs/split.log 2>&1 < /dev/null &
#
# n >= 700000 is cut into blocks that alternate between the machines:
# [700000, 700000+W1) belongs to machine 1, the next W2 values of n to
# machine 2, and so on with period W1+W2. Choose W1:W2 = the machines'
# test throughputs, so both reach any given n at about the same time.
# The first prime found is a(19) only once the OTHER machine has also
# passed it: check both runs/split.log files. If the other machine finds a
# hit at X first, write X to runs/stop_at here and this one stops starting
# work at or above X.
#
# Phases (each resumable from its checkpoints, so after a reboot just rerun
# the same command):
#   r1  [ 700000, 1400000)  my share of runs/r1_1e10.txt (sieved to 1e10)
#   r2  [1400000, 2000000)  sieve my blocks to 5e10, then test them
#   r3  [2000000, 3000000)  sieve my blocks to 1e11, then test them
# If runs/r2_all.txt or runs/r3_all.txt exists and covers exactly that range
# (the whole range sieved in one piece on the faster sieve machine, then
# copied to both machines), my share is taken from it instead.
# Stops at this machine's first HIT (gwprp prints "HIT: n" only once every
# smaller candidate in its list is resolved).
#
# Rebalancing: kill the driver on BOTH machines by PID (leave gwprp
# running), then start each again with the same ME and the new W1 W2,
# appending to runs/split.log. A new driver waits for the gwprp it finds
# running on its list instead of starting a second one. The r1 lists already
# exist and are never rebuilt, so new widths apply only to ranges that
# neither machine has started sieving yet. Change them only then.
#
set -u
cd "$(dirname "$0")"
[ $# -ge 3 ] || { echo "usage: $0 ME(1|2) W1 W2 [workers]" >&2; exit 2; }
ME=$1 W1=$2 W2=$3
WORKERS=${4:-$(cat runs/workers 2>/dev/null || echo $(($(nproc) / 2)))}
BASE=700000
P=$((W1 + W2))
mkdir -p runs

say() { echo "[$(date -u '+%F %T')] $*"; }
hit() { cat runs/gw_*.out 2>/dev/null | grep -m1 '^HIT:'; }
stop_at() { cat runs/stop_at 2>/dev/null || echo 999999999999; }

# my candidates from survivor files (headers dropped), in increasing n
mine() {
    grep -hv '^#' "$@" | sort -n | awk -v b=$BASE -v p=$P -v w1=$W1 -v me="$ME" \
        '{ off = ($1 - b) % p; if ((off < w1) == (me == 1)) print $1 }'
}

# my blocks inside [lo, hi), one "a b" per line
blocks() {
    local lo=$1 hi=$2 s a b
    for ((s = BASE; s < hi; s += P)); do
        if [ "$ME" = 1 ]; then a=$s; b=$((s + W1)); else a=$((s + W1)); b=$((s + P)); fi
        [ $b -le $lo ] && continue
        [ $a -ge $hi ] && break
        [ $a -lt $lo ] && a=$lo
        [ $b -gt $hi ] && b=$hi
        echo "$a $b"
    done
}

# poll gwprp process $2 of phase $1 until it exits; stop it at the first HIT
watch_gwprp() {
    local tag=$1 pid=$2
    while kill -0 "$pid" 2>/dev/null; do
        if grep -q '^HIT:' "runs/gw_$tag.out" 2>/dev/null; then
            say "HIT in $tag: $(grep -m1 '^HIT:' "runs/gw_$tag.out") - stopping"
            kill "$pid"
            break
        fi
        sleep 60
    done
}

prp() {    # tag list
    local tag=$1 list=$2 stop pid
    # a gwprp left running by an earlier driver (see Rebalancing): wait for
    # it rather than start a second one on the same checkpoint
    pid=$(pgrep -f "^\./gwprp -f $list " | head -n1)
    if [ -n "$pid" ]; then
        say "prp $tag: waiting for the gwprp already running on $list (pid $pid)"
        watch_gwprp "$tag" "$pid"
        while kill -0 "$pid" 2>/dev/null; do sleep 5; done
    fi
    if [ -n "$(hit)" ]; then return 0; fi
    stop=$(stop_at)
    say "prp $tag: $(grep -vc '^#' "$list") candidates, $WORKERS workers, stop_at $stop"
    ./gwprp -f "$list" -e "$stop" -t "$WORKERS" -a -c "runs/gw_$tag.ckpt" \
        -l "runs/gw_$tag.log" >> "runs/gw_$tag.out" 2>> "runs/gw_$tag.err" &
    pid=$!
    watch_gwprp "$tag" "$pid"
    wait "$pid"
    say "prp $tag: finished ($(tail -n1 "runs/gw_$tag.err" | tr '\r' ' '))"
}

# my share of [lo, hi) -> runs/<tag>_m<ME>.txt, taken from runs/<tag>_all.txt
# when that file covers exactly [lo, hi) (a248757 writes it atomically, so a
# non-empty one is complete), else sieved here block by block to <bound>
sieve_blocks() {    # tag lo hi bound
    local tag=$1 lo=$2 hi=$3 bound=$4 a b out=runs/${1}_m${ME}.txt all=runs/${1}_all.txt
    if [ -n "$(hit)" ] || [ -s "$out" ]; then return 0; fi
    if [ -s "$all" ] && head -n1 "$all" | grep -q "n in \[$lo, $hi)"; then
        say "sieve $tag: taking my share of $all ($(head -n1 "$all" | grep -o 'no prime q < [0-9]*'))"
        { echo "# machine $ME share of $all"; mine "$all"; } > "$out.tmp" && mv "$out.tmp" "$out"
    else
        blocks "$lo" "$hi" | while read -r a b; do
            [ "$a" -ge "$(stop_at)" ] && break
            if [ ! -s "runs/${tag}_$a.txt" ]; then
                say "sieve $tag block [$a, $b) to $bound"
                ./a248757 -S -s "$a" -e "$b" -B "$bound" -t "$(nproc)" \
                    -c "runs/${tag}_$a.ckpt" -o "runs/${tag}_$a.txt" \
                    > "runs/${tag}_$a.log" 2>&1
            fi
        done
        { echo "# machine $ME share of [$lo, $hi), sieved to $bound"; \
          mine runs/${tag}_[0-9]*.txt; } > "$out.tmp" && mv "$out.tmp" "$out"
    fi
    say "sieve $tag: $(grep -vc '^#' "$out") candidates"
}

say "start: machine $ME, blocks $W1/$W2, $WORKERS workers"
if [ ! -s "runs/r1_m$ME.txt" ]; then
    { echo "# machine $ME share of runs/r1_1e10.txt"; mine runs/r1_1e10.txt; } \
        > "runs/r1_m$ME.txt"
fi
prp r1 "runs/r1_m$ME.txt"
sieve_blocks r2 1400000 2000000 5e10
prp r2 "runs/r2_m$ME.txt"
sieve_blocks r3 2000000 3000000 1e11
prp r3 "runs/r3_m$ME.txt"
say "done: $(hit || echo "no hit in my blocks below $(stop_at)")"
