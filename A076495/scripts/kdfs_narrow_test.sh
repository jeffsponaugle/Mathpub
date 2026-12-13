#!/bin/bash
# For each c with solutions in a wide run (cmin=1, cmax=CMAX), rerun kdfs with cmin=cmax=c
# (zero-width window: every child with D > 0 goes through the fast loop) and compare the row.
# usage: scripts/kdfs_narrow_test.sh "KDFS ARGS" CMAX
cd "$(dirname "$0")/.."
ARGS=$1; CMAX=$2
W=$(mktemp)
./bin/a5 kdfs $ARGS --cmin 1 --cmax $CMAX --threads 4 > $W 2>/dev/null || { echo "wide run failed"; exit 1; }
head -1 $W | cut -c1-200
n=0; bad=0; sols=0
while read c cnt mn h fl; do
  [ "$cnt" = 0 ] && continue
  r=$(./bin/a5 kdfs $ARGS --cmin $c --cmax $c --threads 4 2>/dev/null | grep -v '^#')
  n=$((n+1)); sols=$((sols+cnt))
  [ "$r" = "$c $cnt $mn $h $fl" ] || { bad=$((bad+1)); echo "MISMATCH c=$c wide: $c $cnt $mn $h $fl narrow: $r"; }
done < <(grep -v '^#' $W)
echo "c values with solutions: $n ($sols solutions); mismatches: $bad"
rm -f $W
