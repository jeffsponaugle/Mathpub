#!/bin/sh
# after19.sh (jeff-model1) -- wait until the n = 19 level 11 run of a003034 (run19.sh) has
# finished, then start the job queue of the independent program on the freed machine.
cd "$(dirname "$0")" || exit 1
while [ ! -f ../results/n19_T11.done ]; do sleep 30; done
exec ./runq.sh
