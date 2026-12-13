#!/usr/bin/env python3
"""Add up the parts of a layer made with `uk -step m -part i/n` (one run per part, possibly on
different machines).  The parts are disjoint and together are the whole layer, so its number
of patterns is the sum of theirs and its checksum the sum of theirs mod 2^64.  Prints one line
per layer in the format of layerhdr.py, so that the result can be compared directly with the
header of a layer file computed in one piece.  Lines of -step runs without -part count as a
layer in one part.

usage: addparts.py FILE [FILE ...]   (files containing the output lines of the -step runs)
"""
import re, sys

pat = re.compile(r"^w(\d+) (open|closed) (sym|nosym) F(\d+)(?: part (\d+)/(\d+))?  n=(\d+)  check=([0-9a-f]{16})")
layers = {}
for fn in sys.argv[1:]:
    for line in open(fn):
        mt = pat.match(line)
        if not mt:
            continue
        w, kind, sym, depth, i, n, cnt, chk = mt.groups()
        i, n = (int(i), int(n)) if i is not None else (0, 1)
        parts = layers.setdefault((int(w), kind, sym, int(depth), n), {})
        if i in parts:
            sys.exit("part %d/%d of w%s %s %s F%s appears twice" % (i, n, w, kind, sym, depth))
        parts[i] = (int(cnt), int(chk, 16))

bad = False
for (w, kind, sym, depth, n), parts in sorted(layers.items()):
    missing = sorted(set(range(n)) - set(parts))
    if missing:
        print("w%d %s %s F%d: part(s) %s of %d missing" % (w, kind, sym, depth, ",".join(map(str, missing)), n))
        bad = True
        continue
    total = sum(c for c, _ in parts.values())
    check = sum(h for _, h in parts.values()) % (1 << 64)
    print("w%d %s %s F%d  n=%d  check=%016x" % (w, kind, sym, depth, total, check))
sys.exit(1 if bad else 0)
