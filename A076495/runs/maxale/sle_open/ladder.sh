#!/bin/bash
# usage: ladder.sh NAME...   run each NAME.job with ./sle-linux -X -t 20 (45-minute cap each), in order;
# stop at the first that fails or hits the cap.  Writes NAME.out/.err, ladder.log, ladder.pid, then ladder.done.
cd "$(dirname "$0")"
echo $$ > ladder.pid
rm -f ladder.done
for N in "$@"; do
  date "+start $N %F %T" >> ladder.log
  ( /usr/bin/time -p timeout 2700 ./sle-linux -X -t 20 $N.job > $N.out 2> $N.err ) 2>> $N.err
  rc=$?
  date "+end   $N %F %T rc=$rc" >> ladder.log
  [ $rc -ne 0 ] && break
done
touch ladder.done
