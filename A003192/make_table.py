#!/usr/bin/env python3
"""Print the triangle of optima for m x n boards, 3 <= m <= n <= 12, in the
layout used in the OEIS EXAMPLE sections of A003192 / A157416.

Boards with m <= 9 are recomputed on the spot (seconds); for m >= 10 the
values are read from the result files written by the long runs
(results/<cols>x<rows>_<kind>.txt, either orientation).

usage: make_table.py [open|closed] [max side, default 12]
"""
import os, re, subprocess, sys

kind = sys.argv[1] if len(sys.argv) > 1 else "open"
top = int(sys.argv[2]) if len(sys.argv) > 2 else 12


def from_file(c, r):
    for a, b in ((c, r), (r, c)):
        fn = "results/%dx%d_%s.txt" % (a, b, kind)
        if os.path.exists(fn):
            m = re.search(r"max = (-?\d+)", open(fn).read())
            if m:
                return int(m.group(1))
    return None


val = {}
for m in range(3, top + 1):
    rows = list(range(m, top + 1))
    if m <= 9:
        out = subprocess.run(["./uk", str(m), ",".join(map(str, rows)), kind, "-q"], capture_output=True, text=True).stdout
        for mm in re.finditer(r"^\d+ x (\d+) \w+: max = (-?\d+)", out, re.M):
            val[(m, int(mm.group(1)))] = int(mm.group(2))
    else:
        for n in rows:
            val[(m, n)] = from_file(m, n)

lines = []
for m in range(3, top + 1):
    cells = []
    for n in range(3, top + 1):
        if n < m:
            cells.append("....")
        else:
            v = val.get((m, n))
            cells.append(("%4s" % ("?" if v is None else v)).replace(" ", "."))
    lines.append("..." + "".join(cells))      # same layout as the tables already in the OEIS entries
name = "results/table_%s.txt" % kind
with open(name, "w") as f:
    f.write("Longest uncrossed knight's %s on m X n boards, 3 <= m <= n <= %d (rows m = 3..%d, columns n = 3..%d):\n"
            % ("paths" if kind == "open" else "closed tours", top, top, top))
    f.write("\n".join(lines) + "\n")
print(open(name).read())
