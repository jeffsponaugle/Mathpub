#!/usr/bin/env python3
"""Rigorous upper bound for A086832(n) (used to choose how many CRT moduli are needed).

Cut the n x n square into horizontal strips of heights h_1 + ... + h_m = n.  Restricted to
a strip, a valid matrix has complete rows (all row runs even) and its column runs are even
except the ones touching the top or bottom edge of the strip, which may have any length.
Hence a(n) <= prod_i S(h_i, n), where S(h, n) counts such h x n strips.  S(h, n) is
computed by a transfer matrix along the n columns with 2^h states (open odd row runs).
"""
import sys
from functools import lru_cache

def strip(h, n, top=False, bottom=False):
    """h x n strips; top/bottom = True: that edge is the black border, else it is free"""
    # state: int of h bits = rows whose current horizontal run is open with odd length
    cur = {0: 1}
    for _ in range(n):
        nxt = {}
        for st, c in cur.items():
            # process the column top to bottom; the vertical carry starts at 0, or free (0 or 1)
            part = {(st, 0): c} if top else {(st, 0): c, (st, 1): c}
            for i in range(h):
                bit = 1 << i
                q = {}
                for (s, N), cc in part.items():
                    Wb = 1 if s & bit else 0
                    base = s & ~bit
                    if N == 0 and Wb == 0:
                        outs = ((base, 0), (base | bit, 1))      # empty, or corner E+S
                    elif N == 1 and Wb == 0:
                        outs = ((base | bit, 0),)                # N+E
                    elif N == 0 and Wb == 1:
                        outs = ((base, 1),)                      # W+S
                    else:
                        outs = ((base, 0),)                      # N+W
                    for o in outs:
                        q[o] = q.get(o, 0) + cc
                part = q
            for (s, N), cc in part.items():                      # bottom edge
                if N == 0 or not bottom:
                    nxt[s] = nxt.get(s, 0) + cc
        cur = nxt
    return cur.get(0, 0)

def best_bound(n, hmax=12, rows=None):
    """upper bound for the number of valid rows x n matrices (rows defaults to n):
    the top and bottom strips keep the real border, inner strips have both edges free"""
    rows = n if rows is None else rows
    if rows <= hmax:
        return strip(rows, n, True, True)
    hs = range(1, min(hmax, rows) + 1)
    M = {h: strip(h, n) for h in hs}
    T = {h: strip(h, n, top=True) for h in hs}          # = bottom-fixed strip, by symmetry
    @lru_cache(None)
    def inner(m):
        if m == 0:
            return 1
        return min(M[h] * inner(m - h) for h in hs if h <= m)
    return min(T[a] * T[b] * inner(rows - a - b) for a in hs for b in hs if a + b <= rows)

if __name__ == '__main__':
    n = int(sys.argv[1]); hmax = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    b = best_bound(n, hmax)
    print(n, b.bit_length())
