#!/usr/bin/env python3
"""Collect the optimal paths in results/NxN_open.txt (N = 3..12) into one plain
text file, results/a003192_paths.txt, in a form suitable as an OEIS a-file.
Every path is re-verified with verify_path.py's checker before it is written.

usage: make_afile.py [open|closed] [first] [last]
"""
import os, sys
import verify_path

kind = sys.argv[1] if len(sys.argv) > 1 else "open"
first = int(sys.argv[2]) if len(sys.argv) > 2 else 3
last = int(sys.argv[3]) if len(sys.argv) > 3 else 12
seqid = "A003192" if kind == "open" else "A157416"
what = "path" if kind == "open" else "closed tour"

out = []
out.append("Longest uncrossed knight's %ss on n X n boards (OEIS %s)." % (what, seqid))
out.append("")
out.append("For each n: the maximal number of moves a(n) and one optimal %s." % what)
out.append("Squares are given as row,column (both counted from 0, row 0 at the top).")
out.append("In the diagrams the squares are numbered in the order they are visited;")
out.append("a dot is a square that is not visited.")
out.append("")
terms = []
for n in range(first, last + 1):
    fn = os.path.join("results", "%dx%d_%s.txt" % (n, n, kind))
    lines = open(fn).read().splitlines()
    w = [l for l in lines if l.startswith("WITNESS")]
    if not w:
        terms.append((n, 0))
        out.append("n = %d: a(n) = 0 (no %s)" % (n, what))
        out.append("")
        continue
    err = verify_path.check(w[0])
    if err:
        sys.exit("path in %s does not verify: %s" % (fn, err))
    head, body = w[0].split(":")
    f = head.split()
    assert int(f[1]) == n and int(f[2]) == n and f[3] == kind
    moves = int(f[4])
    terms.append((n, moves))
    out.append("n = %d: a(n) = %d" % (n, moves))
    out.append("  " + body.strip())
    i = lines.index(w[0])
    for g in lines[i + 1:i + 1 + n]:
        out.append("  " + g.rstrip())
    out.append("")
name = os.path.join("results", "%s_paths.txt" % seqid.lower())
open(name, "w").write("\n".join(out) + "\n")
print(name)
print(", ".join("a(%d)=%d" % t for t in terms))
