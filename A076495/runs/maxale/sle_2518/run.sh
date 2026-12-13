#!/bin/bash
# usage: run.sh NAME   -> runs ./sle-linux -X -t 20 NAME.job, writes NAME.out, NAME.err, NAME.log,
#                         NAME.pid (this script's PID, for the watcher), then NAME.done ("exit N").
cd "$(dirname "$0")"
N=$1
rm -f $N.done
echo $$ > $N.pid
date '+start %F %T' > $N.log
( /usr/bin/time -p ./sle-linux -X -t 20 $N.job > $N.out 2> $N.err ) 2>> $N.err
echo "exit $?" > $N.done
date '+end %F %T' >> $N.log
