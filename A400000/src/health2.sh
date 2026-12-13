#!/bin/bash
# health2.sh -- laptop: poll Studio and mathb every 2 minutes; print a line only when something looks wrong
# or when a new record appears in events.log.
S=jeffsponauglejbs@10.1.10.6; M=jbs@10.1.30.21
lastwd=""; lastrec=""
while true; do
  st=$(ssh -o BatchMode=yes -o ConnectTimeout=10 $S '
    now=$(date +%s); last=$(stat -f %m ~/a400000/run2/progress.log)
    pid=$(pgrep -f "run2/city[0-9]*.bin -N" | head -1); rss=$( [ -n "$pid" ] && ps -o rss= -p $pid || echo 0)
    back=$(ls ~/a400000/run2/seq | grep -c "u8$")
    fatal=$(grep -l FATAL ~/a400000/run2/run*.out 2>/dev/null | head -1)
    wd=$(tail -1 ~/a400000/run2/watchdog.log); rec=$(grep "^record" ~/a400000/run2/events.log | tail -1)
    echo "$((now - last)) $rss $back ${fatal:-none}|$wd|$rec"' 2>/dev/null)
  if [ -z "$st" ]; then echo "$(date '+%H:%M') ALERT: cannot reach the Studio"; else
    age=$(echo "$st" | awk '{print $1}'); rss=$(echo "$st" | awk '{print $2}'); back=$(echo "$st" | awk '{print $3}')
    fatal=$(echo "$st" | awk '{print $4}' | cut -d'|' -f1); rest=${st#*|}; wd=${rest%%|*}; rec=${rest#*|}
    [ -n "$lastrec" ] && [ "$rec" != "$lastrec" ] && echo "$(date '+%H:%M') NEW RECORD in events.log: $rec"
    lastrec=$rec
    [ "$age" -gt 300 ] && echo "$(date '+%H:%M') ALERT: no progress line for ${age}s"
    [ "$rss" -gt 31457280 ] && echo "$(date '+%H:%M') ALERT: generator RSS $((rss / 1048576)) GB"
    [ "$back" -gt 8 ] && echo "$(date '+%H:%M') ALERT: shipping backlog $back chunks"
    [ "$fatal" != none ] && echo "$(date '+%H:%M') ALERT: FATAL in $fatal"
    [ -n "$lastwd" ] && [ "$wd" != "$lastwd" ] && echo "$(date '+%H:%M') watchdog: $wd"
    lastwd=$wd
  fi
  f=$(ssh -o BatchMode=yes -o ConnectTimeout=10 $M 'ls /fast/a400000/run2/vstate | grep -c fail' 2>/dev/null)
  [ -n "$f" ] && [ "$f" -gt 0 ] && echo "$(date '+%H:%M') ALERT: $f verification failure(s) on mathb"
  sleep 120
done
