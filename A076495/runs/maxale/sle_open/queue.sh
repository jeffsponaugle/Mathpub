#!/bin/bash
# usage: queue.sh QFILE   each line of QFILE is "NAME JOBFILE CAP_SECONDS [sle options...]".
# Runs them in order: timeout CAP ./sle-linux -t 20 [options] JOBFILE > NAME.out 2> NAME.err (time lines go to
# NAME.err), logging start, end and rc to QFILE.log, and stops at the first nonzero rc.
# Writes QFILE.pid (this script's PID, which leads its process group under setsid) and, at the end, QFILE.done.
cd "$(dirname "$0")"
Q=$1
echo $$ > $Q.pid
rm -f $Q.done
while read -r N J CAP OPTS; do
  case "$N" in ''|\#*) continue ;; esac
  date "+start $N %F %T" >> $Q.log
  ( /usr/bin/time -p timeout $CAP ./sle-linux -t 20 $OPTS $J > $N.out 2> $N.err < /dev/null ) 2>> $N.err
  rc=$?
  date "+end   $N %F %T rc=$rc" >> $Q.log
  [ $rc -ne 0 ] && break
done < $Q
touch $Q.done
