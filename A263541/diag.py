#!/usr/bin/env python3
"""diag.py: what blocks the summed prefix (reads master.log + status)."""
import time
CH1 = 2 * 10**11
ivl = {}; sums = {}; done = set(); sent = set()
for ln in open("master.log"):
    f = ln.split()
    if len(f) < 3: continue
    h, k, cid = f[0], f[1], f[2]
    if k == "ASSIGN": ivl[int(cid)] = (int(cid) * CH1, (int(cid) + 1) * CH1, h, float(f[3]))
    elif k == "ASSIGN2": ivl[int(cid)] = (int(f[3]), int(f[4]), h, float(f[5]))
    elif k == "SUM": sums.setdefault(int(f[3]), int(cid))
    elif k == "DONE": done.add(int(cid))
    elif k == "SENT": sent.add(int(cid))
pos = 0
by = {}
for cid, v in ivl.items(): by.setdefault(v[0], []).append(cid)
while pos in sums:
    cid = sums[pos]; pos = ivl[cid][1] if cid in ivl else None
    if pos is None: break
now = time.time()
print("summed prefix", pos)
p = pos
for i in range(12):
    ids = by.get(p)
    if not ids: print("  gap at", p); break
    for cid in ids:
        a, b, h, t = ivl[cid]
        print("  %-8s id %d (%.6g, %.6g] assigned %.0f s ago%s" % (h, cid, a, b, now - t, " SUM" if sums.get(a) == cid else ""))
    p = ivl[ids[0]][1]
