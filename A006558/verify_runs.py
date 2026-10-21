#!/usr/bin/env python3
"""Independently re-check every maximal run reported in runs/a11 with PARI/GP.

For each run (start, len, D): numdiv(start-1) != D, numdiv(start+i) == D for i < len,
and numdiv(start+len) != D.  Prints a census and any failures.
"""
import os
import re
import subprocess
import sys
import tempfile

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs", "a11")
runs = {}
for f in ("runs.txt", "runs_gpu.txt", "runs_remote_cpu.txt", "runs_remote_gpu.txt"):
    p = os.path.join(D, f)
    if not os.path.exists(p):
        continue
    for line in open(p):
        m = re.match(r"RUN start=(\d+) len=(\d+) D=(\d+)( \(extends left\))?", line)
        if m and not m.group(4):
            s, l, d = int(m.group(1)), int(m.group(2)), int(m.group(3))
            if s in runs and runs[s] != (l, d):
                print(f"CONFLICT between workers at {s}: {runs[s]} vs {(l, d)}")
            runs[s] = (l, d)

items = sorted(runs.items())
with tempfile.NamedTemporaryFile("w", suffix=".gp", delete=False) as g:
    g.write("bad=0;\n")
    g.write("chk(s,l,D)={my(ok=numdiv(s-1)!=D && numdiv(s+l)!=D); for(i=0,l-1, if(numdiv(s+i)!=D, ok=0; break)); if(!ok, bad++; print(\"FAIL \",s,\" \",l,\" \",D));}\n")
    for s, (l, d) in items:
        g.write(f"chk({s},{l},{d});\n")
    g.write('print("checked ", %d, " runs, failures: ", bad);\n' % len(items))
    gp = g.name
out = subprocess.run(["gp", "-q", "--default", "parisizemax=1G", gp], stdin=subprocess.DEVNULL,
                     capture_output=True, text=True).stdout
os.unlink(gp)
print(out.strip())
sys.exit(0 if "failures: 0" in out else 1)
