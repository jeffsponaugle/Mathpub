#!/bin/bash
# Watch an sle queue (sleworker.sh, m5relay.sh): exit (with a report) on a solution, a failed job, completion (NJOBS outputs on atom2),
# a stall (a claimed job not running or waiting anywhere, a stopped sle process, or a machine idle while jobs
# are queued) seen in 2 checks in a row, a machine unreachable 3 checks in a row, or the deadline.
#   usage: qwatch.sh QNAME NJOBS "YYYY-MM-DD HH:MM" [once]     (runs on the laptop; "once": one check, print, exit)
#   The relay's state is in ~/sle/relay<E> on the Studio (relay56 for a5_1e56).
#   WAKE_DONE=N in the environment: also exit once N outputs are on atom2 (e.g. 1, to time the first job).
QN=$1; NJOBS=$2; DL=$3; mode=${4:-}; RD=sle/relay${QN##*_1e}
A2=jbs@10.1.30.37; ST=jeffsponauglejbs@10.1.10.6; M5=jbs@10.1.1.212
s() { ssh -n -o BatchMode=yes -o ConnectTimeout=20 "$@" 2>/dev/null; }
deadline=$(date -j -f '%Y-%m-%d %H:%M' "$DL" +%s) || exit 2
prev=""; unr_a2=0; unr_st=0; unr_m5=0
while true; do
  now=$(date '+%F %T')
  hub=$(s $A2 "cd ~/maxale/q/$QN && echo HUB \$(cat done/*.out 2>/dev/null | grep -c '^SOL') \$(grep -c . failed) \$(ls done/*.out 2>/dev/null | wc -l) \$(grep -c . queue); sed 's/^/CL /' claimed; ls done | sed 's/^/DN /'; ps -eo stat,args | grep '[s]le-linux7 -t ' | sed 's/^/PS /'") || hub=""
  st=$(s $ST "ps -axo stat,args | grep '[s]le-studio7 -t ' | sed 's/^/PS /'; test -s ~/$RD/relay/pending && sed 's/^/PD /' ~/$RD/relay/pending; echo OK") || st=""
  m5=$(s $M5 "ps -axo stat,args | grep '[s]le-mac7 -t ' | sed 's/^/PS /'; sed 's/^/LQ /' ~/sle/q/$QN/queue; ls ~/sle/q/$QN/done | sed 's/^/DN /'; echo OK") || m5=""
  anom=""
  if [ -z "$hub" ]; then unr_a2=$((unr_a2+1)); else unr_a2=0; fi
  if [ -z "$st" ];  then unr_st=$((unr_st+1)); else unr_st=0; fi
  if [ -z "$m5" ];  then unr_m5=$((unr_m5+1)); else unr_m5=0; fi
  [ $unr_a2 -ge 3 ] && anom="$anom atom2-unreachable"
  [ $unr_st -ge 3 ] && anom="$anom studio-unreachable"
  [ $unr_m5 -ge 3 ] && anom="$anom m5-unreachable"
  if [ -n "$hub" ]; then
    set -- $(echo "$hub" | grep '^HUB'); nsol=$2; nfail=$3; ndone=$4; nq=$5
    status="SOL=$nsol failed=$nfail done=$ndone queued=$nq"
    if [ "$nsol" -gt 0 ] || [ "$nfail" -gt 0 ] || [ "$ndone" -ge "${WAKE_DONE:-$NJOBS}" ]; then echo "$now $status"; reason=final; break; fi
    if [ -n "$st" ] && [ -n "$m5" ]; then
      # every claimed job without an output on atom2 must be running, or (m5) waiting, done there, or pending in the relay
      while read -r _ job w _; do
        echo "$hub" | grep -qx "DN $job.out" && continue
        case $w in
          atom2)  echo "$hub" | grep '^PS ' | grep -q "/$job.job" || anom="$anom $job@atom2-not-running";;
          studio) echo "$st"  | grep '^PS ' | grep -q "/$job.job" || anom="$anom $job@studio-not-running";;
          m5)     { echo "$m5" | grep '^PS ' | grep -q "/$job.job" || echo "$m5" | grep -qx "LQ $job" \
                    || echo "$m5" | grep -qx "DN $job.out" || echo "$st" | grep -qx "PD $job"; } || anom="$anom $job@m5-lost";;
          *)      anom="$anom $job@unknown-worker-$w";;
        esac
      done < <(echo "$hub" | grep '^CL ')
      # stopped processes, and idle machines while jobs are queued
      for x in "atom2:$hub" "studio:$st" "m5:$m5"; do
        n=${x%%:*}; o=${x#*:}
        echo "$o" | grep '^PS ' | awk '{print $2}' | grep -q T && anom="$anom $n-stopped"
        [ "$nq" -gt 0 ] && ! echo "$o" | grep -q '^PS ' && anom="$anom $n-idle"
      done
    fi
  fi
  if [ "$mode" = once ]; then echo "$now ${status:-hub unreachable} anomalies:${anom:- none}"; echo "$hub"; echo "$st"; echo "$m5"; exit 0; fi
  if [ -n "$anom" ] && [ "$anom" = "$prev" ]; then echo "$now $status STALL:$anom"; reason=stall; break; fi
  prev=$anom
  if [ $(date +%s) -ge $deadline ]; then echo "$now $status deadline (anomalies:${anom:- none})"; reason=deadline; break; fi
  sleep 600
done
s $A2 "cd ~/maxale/q/$QN && tail -12 claimed; grep -h '^SOL' done/*.out | head; cat failed"
