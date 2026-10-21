#!/bin/zsh
# rates.sh -- measure the current search speed of every run from state-file progress.
# Reads x from the studio's run/A and run/studio state files and the Orin's run/orin state file, waits
# W seconds (default 120), reads them again, and prints numbers/s per run and the total. State files are
# saved every ~10 s, so use W >= 60. A stopped or idle run shows 0; an unreachable machine shows n/a.
# Usage: run/rates.sh [W]
W=${1:-120}
rs() { ssh -o BatchMode=yes -o ConnectTimeout=10 jeffsponauglejbs@10.1.10.6 \
         'for d in A studio; do awk "/^x/{print \$2}" ~/A232865/run/$d/state.txt; done' 2>/dev/null | tr '\n' ' '; }
ro() { ssh -o BatchMode=yes -o ConnectTimeout=10 jbs@10.1.30.40 'awk "/^x/{print \$2}" ~/A232865/run/orin/state.txt' 2>/dev/null; }
s1=$(rs); o1=$(ro); t1=$(date +%s)
sleep $W
s2=$(rs); o2=$(ro); t2=$(date +%s)
python3 - "$s1" "$s2" "$o1" "$o2" "$t1" "$t2" <<'EOF'
import sys
s1, s2, o1, o2, t1, t2 = sys.argv[1:7]
dt = int(t2) - int(t1); tot = 0.0
def rate(name, a, b):
    global tot
    try:
        r = (int(b) - int(a)) / dt; tot += r; print(f"{name:9s} {r:.3e} numbers/s   (x={int(b)})")
    except Exception:
        print(f"{name:9s} n/a")
a1, a2 = (s1.split() + ['', ''])[:2], (s2.split() + ['', ''])[:2]
rate("studio-A", a1[0], a2[0]); rate("studio-B", a1[1], a2[1]); rate("orin", o1, o2)
print(f"total     {tot:.3e} numbers/s")
EOF
