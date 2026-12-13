#!/bin/bash
# Follow an sle queue (sleworker.sh, m5relay.sh) while it drains for a pause.  With a file STOP in
# ~/sle/qrun/QNAME on a machine, its worker stops after its current job.  Checks every 5 minutes and exits
# (with a report) when a busy or paused machine becomes free (its worker has stopped; for the M5, also every
# output is on atom2) or unreachable, on a SOL or a failed job, or at the deadline.
#   usage: qdrain.sh QNAME "YYYY-MM-DD HH:MM" [once]     (runs on the laptop; "once": one check, print, exit)
# States: busy:JOB (worker running JOB), paused:JOB (its sle stopped with SIGSTOP, state T), idle (worker
# running, no job), copying (M5 worker stopped, outputs not all on atom2 yet), free (no worker), down
# (unreachable).  A paused job does not survive a reboot: it must go back in the queue.
QN=$1; DL=$2; mode=${3:-}
A2=jbs@10.1.30.37; ST=jeffsponauglejbs@10.1.10.6; M5=jbs@10.1.1.212
s() { ssh -n -o BatchMode=yes -o ConnectTimeout=20 "$@" 2>/dev/null; }
deadline=$(date -j -f '%Y-%m-%d %H:%M' "$DL" +%s) || exit 2
state() {  # output of a host's check -> state
  [ -n "$1" ] || { echo down; return; }
  local line st job
  line=$(echo "$1" | sed -n 's/^PS //p' | head -1)
  if echo "$1" | grep -q '^WORKER'; then
    if [ -n "$line" ]; then
      st=${line%% *}; job=$(basename "${line##* }" .job)
      case $st in T*) echo "paused:$job";; *) echo "busy:$job";; esac
    else echo idle; fi
  else echo free; fi
}
prev=""
while true; do
  now=$(date '+%F %T')
  hub=$(s $A2 "cd ~/maxale/q/$QN && echo HUB \$(cat done/*.out 2>/dev/null | grep -c '^SOL') \$(grep -c . failed) \$(grep -c . queue); ls done | sed 's/^/DN /'; ps -eo args | grep -q '[s]leworker.sh hub $QN ' && echo WORKER; ps -eo stat,args | grep '[s]le-linux7 -t ' | sed 's/^/PS /'; echo OK") || hub=""
  st=$(s $ST "ps -axo args | grep -q '[s]leworker.sh hub $QN ' && echo WORKER; ps -axo stat,args | grep '[s]le-studio7 -t ' | sed 's/^/PS /'; echo OK") || st=""
  m5=$(s $M5 "ps -axo args | grep -q '[s]leworker.sh local $QN ' && echo WORKER; ps -axo stat,args | grep '[s]le-mac7 -t ' | sed 's/^/PS /'; ls ~/sle/q/$QN/done | sed 's/^/MD /'; echo OK") || m5=""
  a=$(state "$hub"); b=$(state "$st"); c=$(state "$m5")
  if [ "$c" = free ] && [ -n "$hub" ]; then
    for f in $(echo "$m5" | sed -n 's/^MD //p'); do echo "$hub" | grep -qx "DN $f" || { c=copying; break; }; done
  fi
  read -r _ nsol nfail nq <<< "$(echo "$hub" | grep '^HUB')"
  status="SOL=${nsol:-?} failed=${nfail:-?} queued=${nq:-?} atom2=$a studio=$b m5=$c"
  echo "$now $status"
  [ "$mode" = once ] && exit 0
  if [ "${nsol:-0}" -gt 0 ] || [ "${nfail:-0}" -gt 0 ]; then echo "$now SOL or failure"; break; fi
  if [ -n "$prev" ]; then
    ev=""
    for m in atom2 studio m5; do
      p=$(echo "$prev" | tr ' ' '\n' | sed -n "s/^$m=//p"); q=$(echo "$status" | tr ' ' '\n' | sed -n "s/^$m=//p")
      case "$p" in busy:*|paused:*|idle|copying) case "$q" in free) ev="$ev $m:free";; down) ev="$ev $m:unreachable";; esac;; esac
    done
    [ -n "$ev" ] && { echo "$now changed:$ev"; break; }
  fi
  prev=$status
  [ $(date +%s) -ge $deadline ] && { echo "$now deadline"; break; }
  sleep 300
done
