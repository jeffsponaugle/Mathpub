#!/bin/sh
# watch_general.sh [DIR] -- poll the machines of the general-base pool every 20 min.
# DIR (default: this script's directory, watch/ in the project) holds the state files.
# Exits (printing why) when another round of 92 pieces is complete on the union of all
# machines, when a machine stops working, when one misses 3 polls in a row, or when a
# search stays paused (stopped, with no brute2 running) for 2 polls in a row.
# Machines named in DIR/parked.txt are idle on purpose: they are not checked for running
# work, and their finished pieces (cached in DIR/done_NAME.txt) still count if they go offline.
D=${1:-$(cd "$(dirname "$0")" && pwd)}; STATE=$D/rounds_reported.txt; [ -f "$STATE" ] || echo 0 > "$STATE"
# name:ssh target:host-key alias (math2/math3: connected by the IP resolve.sh finds, since their
# .local names do not always resolve and their addresses change after a reboot)
HOSTS="math1:jbs@10.1.30.2: mathi:jbs@10.1.30.28: math2:jbs@math2.local:math2.local math3:jbs@math3.local:math3.local"
parked() { grep -qx "$1" "$D/parked.txt" 2>/dev/null; }
count() { n=$(($(cat "$D/$1" 2>/dev/null || echo 0) + 1)); echo $n > "$D/$1"; echo $n; }
for hp in $HOSTS; do rm -f "$D/miss_${hp%%:*}" "$D/pause_${hp%%:*}"; done
while :; do
    all=""; stopped=""; gone=""; paused=""
    for hp in $HOSTS; do
        name=${hp%%:*}; rest=${hp#*:}; host=${rest%%:*}; alias=${rest#*:}
        [ -n "$alias" ] && ip=$(sh "$D/resolve.sh" "$alias") && [ -n "$ip" ] && host=jbs@$ip   # .local: current IP
        out=$(ssh -o BatchMode=yes -o ConnectTimeout=15 ${alias:+-o HostKeyAlias=$alias} "$host" 'sh -s' < "$D/remote_general.sh" 2>/dev/null)
        if [ -z "$out" ]; then
            if parked "$name"; then all="$all
$(cat "$D/done_$name.txt" 2>/dev/null)"; continue; fi
            [ "$(count "miss_$name")" -ge 3 ] && gone="$gone $name"
            all="$all
$(cat "$D/done_$name.txt" 2>/dev/null)"
            continue
        fi
        rm -f "$D/miss_$name"
        echo "$out" | grep '^DONE' > "$D/done_$name.txt"
        all="$all
$(cat "$D/done_$name.txt")"
        parked "$name" && continue
        [ "$(echo "$out" | awk '/^BUSY/ {print $2}')" = 0 ] && stopped="$stopped $name"
        if echo "$out" | grep -q '^PAUSED'; then
            [ "$(count "pause_$name")" -ge 2 ] && paused="$paused $name"
        else
            rm -f "$D/pause_$name"
        fi
    done
    [ -n "$gone" ] && { echo "UNREACHABLE:$gone missed 3 polls ($(date))"; exit 0; }
    [ -n "$paused" ] && { echo "PAUSED: search stopped with no brute2 running on$paused ($(date))"; exit 0; }
    rounds=0
    for k in 1 2 3 4 5 6 7 8 9; do
        c=$(echo "$all" | awk -v lo="${k}00000000000" '$1 == "DONE" && $3 == lo' | sort -u | wc -l)
        [ "$c" -ge 92 ] && rounds=$k || break
    done
    if [ $rounds -gt "$(cat "$STATE")" ]; then echo $rounds > "$STATE"; echo "ROUND $rounds COMPLETE: all 92 sequences done to $((rounds + 1))*10^11 ($(date))"; exit 0; fi
    [ -n "$stopped" ] && { echo "STOPPED: not running on$stopped; $rounds rounds complete ($(date))"; exit 0; }
    (cd /Users/jbs/src/math/A061955 && python3 -I newterms.py > /dev/null 2>&1)   # record first-seen times
    sleep 1200
done
