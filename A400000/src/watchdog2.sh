#!/bin/bash
# watchdog2.sh BIN [N] -- Studio: keep run2's generator and shipper alive (watchdog.sh with the target as an argument).
# A generator that exits without "FATAL" (killed, crash) is resumed from its latest checkpoint
# (at most 5 times); a FATAL exit is left for a human to look at.  Stop: touch run2/STOP_WATCHDOG.
RUN=~/a400000/run2; BIN=${1:?generator binary}; N=${2:-70000000000000}; restarts=0; said=0
log() { echo "$(date '+%F %T') $*" >> $RUN/watchdog.log; }
log "watchdog2 started ($BIN, target N=$N)"
while [ ! -e $RUN/STOP_WATCHDOG ]; do
  if ! pgrep -f "$BIN" > /dev/null; then
    out=$(ls -t $RUN/run*.out | head -1)
    if grep -q FATAL "$out" 2>/dev/null; then [ $said = 1 ] || log "generator stopped with: $(grep FATAL $out | tail -1) -- not restarting"; said=1
    elif grep -q "^done:" "$out" 2>/dev/null; then [ $said = 1 ] || log "generator finished: $(tail -1 $out)"; said=1
    elif [ $restarts -lt 5 ]; then
      restarts=$((restarts + 1)); log "generator not running (no FATAL in $out); restart #$restarts from $(cat $RUN/ckpt/latest)"
      nohup caffeinate -i $BIN -N $N -d $RUN -c 2147483648 -s -r > $RUN/run_wd$restarts.out 2>&1 < /dev/null &
    fi
  fi
  if ! pgrep -f "src/ship.sh $RUN" > /dev/null; then
    log "shipper not running; restarting"
    nohup ~/a400000/src/ship.sh $RUN jbs@10.1.30.21 /fast/a400000/run2 4 >> $RUN/ship.log 2>&1 < /dev/null &
  fi
  free=$(df -g ~ | tail -1 | awk '{print $4}')
  [ "$free" -lt 40 ] && log "WARNING: only ${free} GB free on the Studio"
  sleep 60
done
log "watchdog stopped"
