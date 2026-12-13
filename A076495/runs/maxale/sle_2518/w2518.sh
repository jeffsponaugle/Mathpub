#!/bin/bash
# Watch atom1's sle run NAME (default c2518_full) in ~/sle2518 until it ends.
# Read only: it checks NAME.done, the JOB/SOL counts in NAME.out and whether run.sh's PID (NAME.pid) is alive.
# Exit 0 when NAME.done appears, 3 if the run died without NAME.done, 2 after 12 failed ssh checks in a row.
#   usage: w2518.sh [NAME] [SECONDS_BETWEEN_CHECKS]
H=jbs@10.1.30.36; N=${1:-c2518_full}; EVERY=${2:-600}
fails=0; last=""
while :; do
  s=$(ssh -o BatchMode=yes -o ConnectTimeout=15 $H "cd ~/sle2518 || exit 9
    if [ -f $N.done ]; then echo DONE \$(cat $N.done); fi
    p=\$(cat $N.pid 2>/dev/null); if [ -n \"\$p\" ] && ps -p \$p > /dev/null; then a=alive; else a=gone; fi
    echo jobs \$(grep -c '^JOB' $N.out 2>/dev/null) sols \$(grep -c '^SOL' $N.out 2>/dev/null) run.sh \$a load \$(cut -d' ' -f1 /proc/loadavg)" 2>&1)
  rc=$?
  if [ $rc -ne 0 ]; then
    fails=$((fails + 1)); echo "$(date '+%F %T') ssh check failed ($fails): $s"
    [ $fails -ge 12 ] && { echo "giving up after 12 failed checks"; exit 2; }
    sleep "$EVERY"; continue
  fi
  fails=0
  s=$(echo $s)
  [ "$s" != "$last" ] && echo "$(date '+%F %T') $s"; last=$s
  case "$s" in *DONE*) exit 0 ;; esac
  case "$s" in *"run.sh gone"*) echo "run.sh is gone and there is no $N.done"; exit 3 ;; esac
  sleep "$EVERY"
done
