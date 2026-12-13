#!/bin/bash
# One split.sage job in its own session, on NCPU cores (default 1; more uses the tool's
# map_reduce).  Sage can exit with idle map_reduce workers still alive (they keep the output
# open); they are killed with the session's process group.
#   usage: [NCPU=n] runjob.sh DIR NAME k c U Q S      (writes DIR/NAME.{job,out,err}; failures to DIR/FAILED)
set -u
D=$1; NAME=$2; shift 2
echo "$*" > $D/$NAME.job
cd ~/maxale/fixed
setsid sage ../split.sage ${NCPU:-1} $D/$NAME.job > $D/$NAME.out 2> $D/$NAME.err &
pid=$!
wait $pid
rc=$?
kill -9 -- -$pid 2> /dev/null
[ $rc -ne 0 ] && echo "$NAME rc=$rc" >> $D/FAILED
grep -q "^JOB" $D/$NAME.out || echo "$NAME no JOB line" >> $D/FAILED
exit 0
