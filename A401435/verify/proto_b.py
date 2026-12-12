#!/usr/bin/env python3
# A401435, prototype B: the same count with different bookkeeping for the bars.
# Columns of width-1 rectangles are either "temporary" (a wide block will cover
# them later; the state keeps L and hb, as in prototype A) or "committed" (never
# covered again; their weight is paid at entry and only their number is kept).
# More states than A, same totals.
#
# usage: proto_b.py [transfer matrix up to n, default 9]
import sys, time
from collections import defaultdict
from proto_a import pc, P, INF

def canon(items, tail, R2, n):
    out = []
    smax = max(R2 - 2, 1)
    for it in items:
        if it[0] == 'O':
            _, w, s, hi = it
            if hi > R2: hi = R2
            if s > smax: s = smax
            out.append(('O', w, s, hi))
        else:
            _, g, L, hb = it
            if g == 0: continue
            if L == 0:
                if hb > max(R2, 1): hb = max(R2, 1)
            else:
                if hb == 1: L = 1
                elif hb >= L + R2 - 1: hb = INF
            if out and out[-1][0] == 'R' and out[-1][2] == L and out[-1][3] == hb:
                out[-1] = ('R', out[-1][1] + g, L, hb)
            else:
                out.append(('R', g, L, hb))
    return (tuple(out), tail)

def successors(state, R, n, res, cnt):
    items, tail = state
    M = n - tail
    R2 = R - 1
    colL = [0] * M; colH = [0] * M; blk = [None] * (M + 1)
    x = 0; last_open_end = 0; f = M
    for it in items:
        if it[0] == 'O':
            blk[x] = it
            for k in range(1, it[1]): blk[x + k] = 'in'
            x += it[1]; last_open_end = x
        else:
            if it[2] > 0 and f == M: f = x
            for k in range(it[1]):
                colL[x] = it[2]; colH[x] = it[3]; x += 1
    assert x == M

    def close_flat(out, flatlen):
        return out + [('R', flatlen, 0, 1)] if flatlen else out

    def rec(x, wl, flatlen, weight, out):
        if x >= last_open_end:                      # the ones region starts here
            wgt = weight * pc(flatlen, 2, wl)
            if wgt:
                o2 = close_flat(out, flatlen)
                if x == M:
                    res[canon(o2, tail, R2, n)] += cnt * wgt
                elif f < M:                         # old temporaries go on; nothing can be committed
                    if R2 >= 1:
                        for y in range(x, M):
                            o2 = o2 + [('R', 1, colL[y] + 1, colH[y])]
                        res[canon(o2, tail, R2, n)] += cnt * wgt
                else:                               # columns x..M-1 all enter now; [Mp, M) are committed
                    for Mp in range(x, M + 1):
                        if Mp > x and R2 == 0: break
                        o3 = o2 + [('R', 1, 1, colH[y]) for y in range(x, Mp)]
                        w3 = wgt
                        for y in range(Mp, M): w3 *= pc(R, 1, colH[y])
                        res[canon(o3, tail + (M - Mp), R2, n)] += cnt * w3
        if x == M:
            return
        b = blk[x]
        if b is not None:
            _, w, s, hi = b
            if w <= wl:
                wgt = weight * pc(flatlen, w, wl)
                if wgt:
                    o2 = close_flat(out, flatlen)
                    rec(x + w, w, 0, wgt, o2 + [('R', w, 0, s + 1)])
                    if hi >= 2 and R2 >= 1:
                        rec(x + w, w, 0, wgt, o2 + [('O', w, s + 1, hi - 1)])
            return
        p1 = P(colL[x], colH[x], 1)
        rec(x + 1, wl, flatlen + 1, weight * p1, out)
        if R >= 2:
            for w in range(2, min(wl, M - x) + 1):
                if blk[x + w - 1] is not None: break
                wf = pc(flatlen, w, wl)
                if not wf: continue
                o2 = close_flat(out, flatlen)
                T = [0] * (R + 2)
                for c in range(2, R + 1):
                    t = 1
                    for y in range(x, x + w):
                        t *= P(colL[y], colH[y], c)
                        if not t: break
                    T[c] = t
                for c in range(2, R + 1):
                    wt = T[c] - T[c + 1]
                    if wt:
                        rec(x + w, w, 0, weight * wf * wt, o2 + [('O', w, 1, c - 1)])
    rec(0, INF, 0, 1, [])

def tm(n, keep=False):
    layer = {canon([('R', n, 0, INF)], 0, n, n): 1}
    sizes = []; layers = []
    for R in range(n, 0, -1):
        nxt = defaultdict(int)
        for st, cnt in layer.items():
            successors(st, R, n, nxt, cnt)
        layer = nxt
        sizes.append(len(layer))
        if keep: layers.append(layer)
    return sum(layer.values()), sizes, layers

if __name__ == '__main__':
    known = [1, 8, 101, 4495, 301564, 60167097, 18762622110, 14256856133161, 18622601145153885, 50757998060446538011]
    nt = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    for n in range(1, nt + 1):
        t = time.time(); v, sizes, _ = tm(n)
        tag = ('ok' if v == known[n - 1] else 'MISMATCH') if n <= len(known) else 'new'
        print('tmB', n, v, tag, 'layers', sizes, 'sum', sum(sizes), '%.1fs' % (time.time() - t), flush=True)
