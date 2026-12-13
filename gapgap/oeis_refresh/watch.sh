#!/bin/bash
# Waits until the logs hold every unit of 1e11 from index LO_IDX up to HI_IDX (default 1000000 and
# 10000000: all of [1e17, 1e18)), then exits 0.  It also ends when the run needs a look:
#   exit 2  no new unit for STALL_H hours (default 24) although a worker could be reached
#   exit 3  MAX_DAYS (default 45) are over
#   exit 5  a log has an "E" line
#   exit 6  the run has frozen its logs/verified-<NAME>*.log but units are still missing here
#           (for three polls); since 2026-12-11 that file is made on the Mac Studio (CANON) in
#           gapgap/coord/logs, and ../logs, which stopped at 2.4e17, is looked at as well
# Sources: every *.log in ~/gapgap/run on the workers (read-only, one ssh per worker and poll),
# gilbreath.log and mac*.log of the project, and any log in ../logs that is not a copy of a
# worker log.  A worker that cannot be reached keeps the units seen at its last good poll.
# Polls every 30 minutes, every 5 in the last percent.  It prints a line when the percentage
# changes; every poll is in work/watch_<NAME>/history.txt.  units.sh reports ranges of units, so a
# poll moves a few kilobytes however many units there are.
#
#   ONCE=1 ./watch.sh                                   one poll, then exit
#   NAME=test LO_IDX=100000 HI_IDX=150000 ./watch.sh    another range (never two watchers with one NAME)
S=$(cd "$(dirname "$0")" && pwd)
R=$(dirname "$S")
LO_IDX=${LO_IDX:-1000000}
HI_IDX=${HI_IDX:-10000000}
NAME=${NAME:-1e18}
STALL_H=${STALL_H:-24}
MAX_DAYS=${MAX_DAYS:-45}
ST=$S/work/watch_$NAME
WORKERS=(atom1:jbs@10.1.30.36 atom2:jbs@10.1.30.37 atom3:jbs@10.1.30.38 atom4:jbs@10.1.30.39 mathx:jbs@10.1.30.41 m5:jbs@10.1.1.212 studio:jeffsponauglejbs@10.1.10.6)
KNOWN="atom1 atom2 atom3 atom4 mathx-a mathx-b m5 studio all"   # ../logs/<these>.log are copies or merges
CANON=${CANON:-jeffsponauglejbs@10.1.10.6}
NEED=$((HI_IDX - LO_IDX))
mkdir -p "$ST"

canon_has() {   # has the run frozen its verified-<NAME>.log?
    ls "$R"/logs/verified-"$NAME"*.log > /dev/null 2>&1 ||
        ssh -o BatchMode=yes -o ConnectTimeout=15 "$CANON" "ls gapgap/coord/logs/verified-$NAME*.log" > /dev/null 2>&1
}

accept() {   # $1 = source; work/watch_<NAME>/$1.new holds what units.sh printed
    local f=$ST/$1.new last n
    last=$(tail -n 1 "$f" 2>/dev/null)
    case "$last" in
        "END "[0-9]*" "[0-9]*) ;;
        *) rm -f "$f"; return 1 ;;
    esac
    n=$(echo "$last" | awk '{print $2}')
    [ "$(($(grep -c . "$f") - 1))" = "$n" ] || { rm -f "$f"; return 1; }
    mv "$f" "$ST/$1.rng"
}

start=$(date +%s); last=-1; lastchange=$start; lastpct=-1; canon=0
while :; do
    now=$(date +%s); missing=""; reached=0
    for w in "${WORKERS[@]}"; do
        name=${w%%:*}; host=${w#*:}
        ssh -C -o BatchMode=yes -o ConnectTimeout=15 -o ServerAliveInterval=15 -o ServerAliveCountMax=4 \
            "$host" bash -s -- "$LO_IDX" "$HI_IDX" < "$S/units.sh" > "$ST/$name.new" 2>/dev/null
        if accept "$name"; then reached=$((reached + 1)); else missing="$missing $name"; fi
    done
    files=("$R/gilbreath.log")
    for f in "$R"/mac*.log "$R"/logs/*.log; do
        [ -f "$f" ] || continue
        b=$(basename "$f" .log)
        case "$f" in "$R"/logs/*)
            case " $KNOWN " in *" $b "*) continue ;; esac
            case "$b" in verified-*) continue ;; esac ;;
        esac
        files+=("$f")
    done
    bash "$S/units.sh" "$LO_IDX" "$HI_IDX" "${files[@]}" > "$ST/local.new" 2>/dev/null
    accept local || missing="$missing local"

    # the union of the ranges "a b" (indices a..b-1) of all sources, merged
    cat "$ST"/*.rng 2>/dev/null | grep -v '^END' | sort -n -k1,1 | awk '
        { if (have && $1 <= end) { if ($2 > end) end = $2; next }
          if (have) print start, end
          start = $1; end = $2; have = 1 }
        END { if (have) print start, end }' > "$ST/union.txt"
    cnt=$(awk '{ s += $2 - $1 } END { print s + 0 }' "$ST/union.txt")
    err=$(cat "$ST"/*.rng 2>/dev/null | awk '/^END /{e += $3} END{print e + 0}')
    front=$(awk -v a="$LO_IDX" 'NR == 1 { f = ($1 == a ? $2 : a) } END { print (NR ? f : a) }' "$ST/union.txt")
    pct=$((cnt * 100 / NEED))
    frozen=""; canon_has && frozen=1
    line="$(date '+%Y-%m-%d %H:%M') units $cnt/$NEED ($pct%), gap-free up to index $front, E lines $err, local logs ${#files[@]}${frozen:+, the run has frozen verified-$NAME.log}${missing:+, not reached:$missing}"
    echo "$line" >> "$ST/history.txt"
    if [ "$pct" != "$lastpct" ]; then echo "$line"; lastpct=$pct; fi

    if [ "$err" != "0" ]; then echo "RESULT ERRORS $line"; exit 5; fi
    if [ "$cnt" -ge "$NEED" ]; then echo "RESULT DONE $line"; exit 0; fi
    if [ -n "$frozen" ]; then
        canon=$((canon + 1))
        if [ $canon -ge 3 ]; then echo "RESULT CANONICAL-ONLY $line"; exit 6; fi
    fi
    if [ "$cnt" != "$last" ] || [ "$reached" = 0 ]; then last=$cnt; lastchange=$now; fi
    if [ $((now - lastchange)) -ge $((STALL_H * 3600)) ]; then echo "RESULT STALLED $line"; exit 2; fi
    if [ $((now - start)) -ge $((MAX_DAYS * 86400)) ]; then echo "RESULT TIMEOUT $line"; exit 3; fi
    if [ -n "$ONCE" ]; then echo "RESULT ONCE $line"; exit 0; fi
    if [ $((NEED - cnt)) -le $((NEED / 100)) ]; then sleep 300; else sleep 1800; fi
done
