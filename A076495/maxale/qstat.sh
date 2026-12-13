#!/bin/bash
# Status of the shared queue QNAME on atom2.   usage: qstat.sh QNAME
Q=~/maxale/q/$1
total=$(ls $Q/jobs/*.job | wc -l)
done_=$(ls $Q/done/ 2> /dev/null | wc -l)
slices=$(cat $Q/jobs/*.job | grep -c .)
jobl=$(cat $Q/done/*.out 2> /dev/null | grep -c "^JOB")
echo "$1: $total jobs ($slices slices): $(grep -c . $Q/queue) queued, $(wc -l < $Q/claimed) claimed, $done_ done ($jobl slices)," \
     "$(cat $Q/failed 2> /dev/null | wc -l) failed, $(cat $Q/done/*.out 2> /dev/null | grep -c '^SOL') solutions"
