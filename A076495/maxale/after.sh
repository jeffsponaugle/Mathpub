#!/bin/bash
# Run a command once a pattern shows up in a log file.
#   usage: setsid -f nohup ~/maxale/after.sh LOGFILE ERE COMMAND [ARGS...] > /dev/null 2>&1 < /dev/null
f=$1; p=$2; shift 2
while ! grep -qE "$p" "$f" 2> /dev/null; do sleep 60; done
exec "$@"
