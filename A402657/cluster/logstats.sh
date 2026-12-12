#!/bin/bash
# usage: logstats.sh N   ->  "WxH states rows peakGB limitGB seconds threads batches" for every class log in results/nN_F
cd ~/src/math/A402657/results/n$1_F || exit 1
for f in *.log; do
  awk -v c=${f%.log} '
    /states expanded [0-9]+, rows tried/ { for (i = 1; i <= NF; i++) { if ($i == "expanded") st = $(i+1); if ($i == "tried") rw = $(i+1) } gsub(",", "", st); gsub(",", "", rw) }
    /tables \+ cache peaked at/ { for (i = 1; i <= NF; i++) { if ($i == "peaked") pk = $(i+2); if ($i == "(limit") lm = $(i+1) } }
    /^  time / { t = $2; sub("s,", "", t); th = $3 }
    /streamed in [0-9]+ batch/ { for (i = 1; i <= NF; i++) if ($i == "in" && $(i-1) == "streamed") { b = $(i+1) + 0; if (b > mb) mb = b } }
    END { printf "%s %s %s %s %s %s %s %d\n", c, st + 0, rw + 0, pk + 0, lm + 0, t + 0, th + 0, mb }' $f
done
