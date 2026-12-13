#!/bin/bash
# Resumable download of the published table of all Carmichael numbers below 10^24
# (Shallue & Webster; text, one line "n p1 ... pk" per number, sorted by n) into ~/carm25/ref24,
# followed by the completeness check of the current run against it (tools/unitcheck).
#
#   tools/fetch_ref24.sh            # safe to re-run: continues where it stopped
#
# The server limits the rate per connection, so the file is fetched as 4 byte ranges in parallel.
# Result: ~/carm25/ref24/new_table.txt, fetch.done (OK / FAILED), check24.log, check24.done.
URL="https://blue.butler.edu/~jewebste/new_table.txt"
SIZE=18358310309
N=4
ROOT=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p ~/carm25/ref24 && cd ~/carm25/ref24 || exit 1
rm -f fetch.done check24.done

if [ ! -f new_table.txt ] || [ "$(stat -c %s new_table.txt)" != "$SIZE" ]; then
    # a sequential download that was started earlier becomes the beginning of the first range
    if [ -f new_table.txt ] && [ ! -f part0 ]; then mv new_table.txt part0; fi
    seg() {
        local i=$1
        local s=$(( SIZE * i / N )) e=$(( SIZE * (i + 1) / N - 1 ))
        local len=$(( e - s + 1 )) f=part$i have
        touch "$f"
        while :; do
            have=$(stat -c %s "$f")
            if [ "$have" -gt "$len" ]; then truncate -s "$len" "$f"; have=$len; fi
            [ "$have" -ge "$len" ] && break
            curl -sS -f -L -r $(( s + have ))-"$e" -A "Mozilla/5.0 (generic client)" "$URL" >> "$f" 2>> fetch.log || sleep 20
        done
    }
    for i in $(seq 0 $(( N - 1 ))); do seg "$i" & done
    wait
    cat $(for i in $(seq 0 $(( N - 1 ))); do echo "part$i"; done) > new_table.txt
    if [ "$(stat -c %s new_table.txt)" = "$SIZE" ]; then rm -f part[0-9]*; else echo FAILED > fetch.done; exit 1; fi
fi
echo OK > fetch.done

cd "$ROOT/run25" || exit 1
{
    date
    nice -n 10 "$ROOT/tools/unitcheck" -units units.bin -blocks state/blocks.json -results state/results -e 24 -t 8 -reftxt ~/carm25/ref24/new_table.txt
    echo "unitcheck exit code: $?"
    date
} > ~/carm25/ref24/check24.log 2>&1
touch ~/carm25/ref24/check24.done
