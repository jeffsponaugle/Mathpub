#!/bin/zsh
# status.sh -- one-screen progress report of the A232865 search (run from this laptop; reads remote state).
# For each run (studio stage A = run/A, studio stage B = run/studio, Orin = run/orin) prints: current x,
# % of its range, ETA at the last logged rate, running/stopped, hits, number of ERROR lines in its log, and
# the last BOUNDARY CHECK line. Then the last line of the studio chain log and the checkpoint check log.
# Usage: run/status.sh        Needs passwordless ssh to the studio (jeffsponauglejbs@10.1.10.6) and the
# Orin (jbs@10.1.30.40). An unreachable machine prints "<name>: unreachable"; nothing is modified.
show() {   # name host dir start end
  local out
  out=$(ssh -o BatchMode=yes -o ConnectTimeout=10 $2 "cd ~/A232865 && \
        echo x=\$(awk '/^x/{print \$2}' $3/state.txt 2>/dev/null); \
        echo rate=\$(grep -E 'num/s' $3/log.txt 2>/dev/null | tail -1 | sed -E 's/.*\| ([0-9.e+]+) num\/s.*/\1/'); \
        echo hits=\$(cat $3/hits.txt 2>/dev/null | tr '\n' ';'); \
        echo errors=\$(cat $3/log.txt 2>/dev/null | grep -c ERROR); \
        echo check=\$(grep -E 'BOUNDARY CHECK' $3/log.txt 2>/dev/null | tail -1); \
        pgrep -f 'a232865[_a-z]* --state $3/' >/dev/null && echo proc=running || echo proc=stopped" 2>/dev/null) || { echo "$1: unreachable"; return; }
  python3 - "$1" "$4" "$5" "$out" <<'EOF'
import sys
name,start,end=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
d=dict(l.split('=',1) for l in sys.argv[4].split('\n') if '=' in l)
x=int(d.get('x') or start)
rate=float(d.get('rate') or 0)
pct=100*(x-start)/(end-start)
eta="done" if x>=end else (f"{(end-x)/rate/86400:.2f} days left at {rate:.2e}/s" if rate>0 else "not started")
print(f"{name:8s} x={x} ({pct:5.1f}%)  {eta}  [{d.get('proc','?')}]")
print(f"         hits: {d.get('hits') or 'none'}   errors: {d.get('errors') or 0}   {d.get('check','')}")
EOF
}
show studio-A jeffsponauglejbs@10.1.10.6 run/A      47679208766178859 64999999999999999
show studio-B jeffsponauglejbs@10.1.10.6 run/studio 64999999999999999 97999999999999999
show orin     jbs@10.1.30.40             run/orin   97999999999999999 99999999999999999
ssh -o BatchMode=yes -o ConnectTimeout=10 jeffsponauglejbs@10.1.10.6 'tail -1 ~/A232865/run/studio_chain.log; cat ~/A232865/run/verify_ckpt.log 2>/dev/null' 2>/dev/null | sed 's/^/         /'
