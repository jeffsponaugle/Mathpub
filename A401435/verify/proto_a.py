#!/usr/bin/env python3
# A401435, prototype A: brute force from the definition, and the transfer matrix
# that a401435.c uses (wide blocks with lazy heights; width-1 columns counted by
# partition numbers).  Written before the C program: same state, separate code.
#
# usage: proto_a.py [brute force up to n, default 5] [transfer matrix up to n, default 9]
import sys, time
from functools import lru_cache
from collections import defaultdict

INF = 99

@lru_cache(maxsize=None)
def pc(L, lo, hi):
    """partitions of L into parts in [lo, hi]"""
    if L == 0:
        return 1
    if lo < 1:
        lo = 1
    if hi > L:
        hi = L
    if lo > hi:
        return 0
    return sum(pc(L - j, lo, j) for j in range(lo, hi + 1))

@lru_cache(maxsize=None)
def P(L, hb, c):
    """fillings of a run of L width-1 cells above a rectangle of height hb so that a
    rectangle of height c may sit on top (L == 0: just the cap test)"""
    if L == 0:
        return 1 if c <= hb else 0
    return pc(L, c, hb)

# ---------------------------------------------------------------- brute force
def brute(n):
    W = [[0] * n for _ in range(n)]
    H = [[0] * n for _ in range(n)]
    def fits(x, y, w, h):
        for j in range(y, y + h):
            if x and W[j][x - 1] and W[j][x - 1] < w: return False
            if x + w < n and W[j][x + w] and W[j][x + w] > w: return False
        if y:
            for i in range(x, x + w):
                if H[y - 1][i] < h: return False
        return True
    def count(x, y):
        while y < n and W[y][x]:
            x += 1
            if x == n: x, y = 0, y + 1
        if y == n: return 1
        c, w = 0, 1
        while x + w <= n and not W[y][x + w - 1]:
            for h in range(1, n - y + 1):
                if fits(x, y, w, h):
                    for j in range(y, y + h):
                        for i in range(x, x + w): W[j][i], H[j][i] = w, h
                    c += count(x, y)
                    for j in range(y, y + h):
                        for i in range(x, x + w): W[j][i] = H[j][i] = 0
            w += 1
        return c
    return count(0, 0)

# ---------------------------------------------------------------- skeleton TM
# state: tuple of items, left to right
#   ('O', w, s, hi)   open wide block: s rows so far, 1..hi more rows
#   ('R', g, L, hb)   g columns, each with a run of L width-1 cells on top of a
#                     rectangle of height hb (L == 0: closed wide column, cap hb)

def canon(items, R2):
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
                if hb == 1: L = 0
                elif hb >= L + R2: hb = INF
            if out and out[-1][0] == 'R' and out[-1][2] == L and out[-1][3] == hb:
                out[-1] = ('R', out[-1][1] + g, L, hb)
            else:
                out.append(('R', g, L, hb))
    return tuple(out)

def successors(state, R, n, res, cnt):
    """R rows left before the new row; adds cnt * weight to res[new state]"""
    R2 = R - 1
    colL = [0] * n; colH = [0] * n; blk = [None] * n
    x = 0; last_open_end = 0
    for it in state:
        if it[0] == 'O':
            blk[x] = it
            for k in range(1, it[1]): blk[x + k] = 'in'
            x += it[1]; last_open_end = x
        else:
            for k in range(it[1]):
                colL[x] = it[2]; colH[x] = it[3]; x += 1
    assert x == n

    def close_flat(out, flatlen):
        return out + [('R', flatlen, 0, 1)] if flatlen else out

    def rec(x, wl, flatlen, weight, out):
        # ones region starts here
        if x >= last_open_end:
            wgt = weight * pc(flatlen, 2, wl)
            if wgt:
                o2 = close_flat(out, flatlen)
                for y in range(x, n):
                    o2 = o2 + [('R', 1, colL[y] + 1, colH[y])]
                res[canon(o2, R2)] += cnt * wgt
        if x == n:
            return
        b = blk[x]
        if b is not None:
            assert b != 'in'
            _, w, s, hi = b
            if w <= wl:
                wgt = weight * pc(flatlen, w, wl)
                if wgt:
                    o2 = close_flat(out, flatlen)
                    rec(x + w, w, 0, wgt, o2 + [('R', w, 0, s + 1)])
                    if hi >= 2 and R2 >= 1:
                        rec(x + w, w, 0, wgt, o2 + [('O', w, s + 1, hi - 1)])
            return
        # flat block(s) over this column
        p1 = P(colL[x], colH[x], 1)
        rec(x + 1, wl, flatlen + 1, weight * p1, out)
        # new open block
        if R >= 2:
            for w in range(2, min(wl, n - x) + 1):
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

def tm(n, verbose=False):
    layer = {canon([('R', n, 0, INF)], n): 1}
    sizes = []
    for R in range(n, 0, -1):
        nxt = defaultdict(int)
        for st, cnt in layer.items():
            successors(st, R, n, nxt, cnt)
        layer = nxt
        sizes.append(len(layer))
    total = 0
    for st, cnt in layer.items():
        w = 1
        for it in st:
            assert it[0] == 'R'
            w *= P(it[2], it[3], 1) ** it[1]
        total += cnt * w
    return total, sizes

if __name__ == '__main__':
    known = [1, 8, 101, 4495, 301564, 60167097, 18762622110]
    nb = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    nt = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    for n in range(1, nb + 1):
        t = time.time(); b = brute(n)
        print('brute', n, b, 'ok' if b == known[n - 1] else 'MISMATCH', '%.1fs' % (time.time() - t), flush=True)
    for n in range(1, nt + 1):
        t = time.time(); v, sizes = tm(n)
        tag = ('ok' if v == known[n - 1] else 'MISMATCH') if n <= len(known) else 'new'
        print('tm', n, v, tag, 'layers', sizes, 'sum', sum(sizes), '%.1fs' % (time.time() - t), flush=True)
