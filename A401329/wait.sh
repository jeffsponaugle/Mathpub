#!/bin/sh
cd /Users/jbs/src/math/A401329
while :; do r=$(./check.sh); n=$(echo "$r" | head -1 | cut -d' ' -f2); [ "$n" -ge 990 ] && break; sleep 120; done
./check.sh
