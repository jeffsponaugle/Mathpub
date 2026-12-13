"""Quick look at candidate sequences on the rule-d walk (A371201 walk).
1. brute force to M: every step that passes an already-passed point; first step per multiplicity
2. winding: net clockwise crossings of the ray x = 0, y > 0 (half-open: x >= 0 is the right side)
3. same-line overlaps: pairs of runs on the same row/column whose passed points intersect
Usage: walk_ideas.py N M"""
import sys, math
import numpy as np
N, M = int(float(sys.argv[1])), int(float(sys.argv[2]))
sv = np.ones(N + 2, bool); sv[:2] = False
for i in range(2, int((N + 1) ** 0.5) + 1):
    if sv[i]: sv[i * i::i] = False

# 1. brute force
D = [(0, 1), (1, 0), (0, -1), (-1, 0)]
seen, x, y, h, cross, rec = {}, 0, 0, 0, [], {}
for n in range(1, M + 1):
    if sv[n]: h = (h + 1) % 4
    dx, dy = D[h]; hit = False
    for _ in range(n):
        x += dx; y += dy
        c = seen.get((x, y), 0)
        if c:
            hit = True
            rec.setdefault(c, n)
        seen[(x, y)] = c + 1
    if hit: cross.append(n)
print(f"[1] steps <= {M} passing an already-passed point: {len(cross)}; first 40: {cross[:40]}")
print(f"    first step passing a point already passed k times: {rec}")

# runs
P = np.nonzero(sv)[0]
s = np.concatenate(([1], P[P <= N])); e = np.concatenate((s[1:] - 1, [N]))
L = (s + e) * (e - s + 1) // 2
d = np.arange(len(s)) % 4
dx = np.where(d == 1, L, np.where(d == 3, -L, 0)); dy = np.where(d == 0, L, np.where(d == 2, -L, 0))
X, Y = np.cumsum(dx), np.cumsum(dy); X0, Y0 = X - dx, Y - dy

# 2. winding around the start
T = lambda n: n * (n + 1) // 2
def first_n(sk, R):                          # least n >= sk with T(n) >= R
    n = max(sk, (math.isqrt(8 * R + 1) - 1) // 2)
    while T(n) < R: n += 1
    return n
right = (d == 1) & (X0 < 0) & (X >= 0) & (Y > 0)
left = (d == 3) & (X0 >= 0) & (X < 0) & (Y > 0)
thru = ((d % 2 == 1) & (Y == 0) & (np.minimum(X0, X) <= 0) & (np.maximum(X0, X) >= 0)) | \
       ((d % 2 == 0) & (X == 0) & (np.minimum(Y0, Y) < 0) & (np.maximum(Y0, Y) >= 0))
ev = []
for k in np.nonzero(right | left)[0]:
    sk, x0 = int(s[k]), int(X0[k])
    if right[k]: ev.append((first_n(sk, T(sk - 1) - x0), +1))
    else: ev.append((first_n(sk, T(sk - 1) + x0 + 1), -1))
w, best, wa = 0, 0, []
for n, sg in ev:
    w += sg
    if w > best: best = w; wa.append(n)
print(f"[2] runs through the origin after the start: {int(thru.sum())}; crossings of the +y ray: {len(ev)} "
      f"({sum(1 for _, g in ev if g > 0)} cw, {sum(1 for _, g in ev if g < 0)} ccw); net winding at N: {w}")
print(f"    first step completing k clockwise turns, k = 1..{len(wa)}: {wa}")

# 3. same-line overlaps
lo = np.where(d == 0, Y0 + 1, np.where(d == 2, Y, np.where(d == 1, X0 + 1, X)))
hi = np.where(d == 0, Y, np.where(d == 2, Y0 - 1, np.where(d == 1, X, X0 - 1)))
line = np.where(d % 2 == 0, X, Y)
pairs = []
for o in (0, 1):
    idx = np.nonzero(d % 2 == o)[0]
    srt = idx[np.argsort(line[idx], kind="stable")]
    v = line[srt]; same = np.nonzero(v[1:] == v[:-1])[0]
    grp = {}
    for j in same:
        grp.setdefault(int(v[j]), set()).update((int(srt[j]), int(srt[j + 1])))
    for c, ks in grp.items():
        ks = sorted(ks)
        for a in range(len(ks)):
            for b in range(a + 1, len(ks)):
                i, j = ks[a], ks[b]
                ov = min(hi[i], hi[j]) - max(lo[i], lo[j]) + 1
                if ov > 0: pairs.append((int(s[j]), int(s[i]), "x" if o == 0 else "y", c, int(ov)))
pairs.sort()
print(f"[3] overlapping same-line run pairs to N: {len(pairs)} (later run start, earlier run start, line, overlap points):")
for p in pairs[:12]: print("   ", p)
dec = {}
for p in pairs: dec[len(str(p[0]))] = dec.get(len(str(p[0])), 0) + 1
print("    per decade of the later run's start (digits: count):", dict(sorted(dec.items())))
