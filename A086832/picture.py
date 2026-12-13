#!/usr/bin/env python3
"""Draw a uniformly random valid tiling for A086832 as an SVG.

  picture.py N [SEED] [OUT.svg]

Sampling: forward counts f_k[s] (number of ways to fill the first k rows ending in state s, the
set of columns with an open odd vertical run) by the cell-by-cell transfer matrix in floating
point; then rows are drawn from the bottom up with probability proportional to f_{k-1}[s], which
gives (up to rounding) the uniform distribution on all a(N) tilings.

Drawing: each tile is a square cut into four triangles coloured by its edges (black/white); a
two-coloured tile has white on the side of its horizontal and of its vertical partner.
"""
import random, sys

def forward_counts(n):
    par = lambda x: bin(x).count('1') & 1
    v, f = {0: 1.0}, [{0: 1.0}]
    for _ in range(n):
        for j in range(n):
            w = {}
            for s, c in v.items():
                t = s & ~(1 << j)  # the carry along the row is the parity of the state
                outs = [t] if s >> j & 1 else ([t | 1 << j] if par(t) else [t, t | 1 << j])
                for u in outs:
                    if j < n - 1 or not par(u):
                        w[u] = w.get(u, 0.0) + c
            v = w
        f.append(v)
    return f

def sample(n, seed):
    rng = random.Random(seed)
    rows = [x | x << 1 for x in range(1 << n - 1) if not x & x << 1]
    f = forward_counts(n)
    t, out = 0, []
    for k in range(n, 0, -1):          # choose row k given the state t below it
        cand = [(r, f[k - 1].get(r ^ t, 0.0)) for r in rows if r & t == t]
        cand = [(r, wt) for r, wt in cand if wt > 0]
        x = rng.random() * sum(wt for _, wt in cand)
        for r, wt in cand:
            x -= wt
            if x <= 0: break
        out.append(r)
        t = r ^ t
    assert t == 0
    return out[::-1], f[n][0]

def tiles(n, rows):
    one = [[rows[i] >> j & 1 for j in range(n)] for i in range(n)]
    # horizontal partner: runs in a row pair up from their left end; vertical: from the top
    E = [[0] * n for _ in range(n)]; W = [[0] * n for _ in range(n)]
    N = [[0] * n for _ in range(n)]; S = [[0] * n for _ in range(n)]
    for i in range(n):
        j = 0
        while j < n:
            if one[i][j]:
                E[i][j] = W[i][j + 1] = 1; j += 2
            else:
                j += 1
    for j in range(n):
        i = 0
        while i < n:
            if one[i][j]:
                S[i][j] = N[i + 1][j] = 1; i += 2
            else:
                i += 1
    return one, N, E, S, W

def loops(n, rows):
    """lengths of the white loops (each two-coloured tile joins its horizontal and vertical partner)"""
    one, N, E, S, W = tiles(n, rows)
    seen, out = set(), []
    for i in range(n):
        for j in range(n):
            if one[i][j] and (i, j) not in seen:
                k, cur, prev = 0, (i, j), None
                while True:
                    seen.add(cur); k += 1
                    a, b = cur
                    nb = [(a, b + 1) if E[a][b] else (a, b - 1), (a + 1, b) if S[a][b] else (a - 1, b)]
                    nxt = nb[0] if nb[0] != prev else nb[1]
                    prev, cur = cur, nxt
                    if cur == (i, j): break
                out.append(k)
    return out

def svg(n, rows, total, path):
    one, N, E, S, W = tiles(n, rows)
    c, m = 24, 24                       # cell size, margin (the black border is drawn in the margin)
    size = n * c + 2 * m
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" viewBox="0 0 {size} {size}">',
           f'<title>A uniformly random tiling for A086832, n = {n}</title>',
           f'<rect width="{size}" height="{size}" fill="#ffffff"/>',
           f'<rect x="{m / 2}" y="{m / 2}" width="{n * c + m}" height="{n * c + m}" fill="#000000"/>',
           f'<rect x="{m}" y="{m}" width="{n * c}" height="{n * c}" fill="#1a1a1a"/>']
    ctr = lambda i, j: (m + j * c + c / 2, m + i * c + c / 2)
    for i in range(n):                  # each white edge = the two white triangles meeting on it
        for j in range(n):
            if E[i][j]:
                x, (ax, ay), (bx, by) = m + (j + 1) * c, ctr(i, j), ctr(i, j + 1)
                out.append(f'<polygon points="{x},{m + i * c} {bx},{by} {x},{m + (i + 1) * c} {ax},{ay}" fill="#ffffff"/>')
            if S[i][j]:
                y, (ax, ay), (bx, by) = m + (i + 1) * c, ctr(i, j), ctr(i + 1, j)
                out.append(f'<polygon points="{m + j * c},{y} {bx},{by} {m + (j + 1) * c},{y} {ax},{ay}" fill="#ffffff"/>')
    for k in range(n + 1):              # tile outlines
        z = m + k * c
        out.append(f'<line x1="{m}" y1="{z}" x2="{m + n * c}" y2="{z}" stroke="#808080" stroke-width="0.6"/>')
        out.append(f'<line x1="{z}" y1="{m}" x2="{z}" y2="{m + n * c}" stroke="#808080" stroke-width="0.6"/>')
    out.append('</svg>')
    open(path, 'w').write('\n'.join(out) + '\n')
    print(f'n={n}: wrote {path}; {sum(map(sum, one))} two-coloured tiles of {n * n}; loops {sorted(loops(n, rows), reverse=True)}')

if __name__ == '__main__':
    n = int(sys.argv[1]); seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    path = sys.argv[3] if len(sys.argv) > 3 else f'a086832_n{n}.svg'
    rows, total = sample(n, seed)
    # sanity: every run of 1's in every row and column has even length
    for line in [format(r, f'0{n}b') for r in rows] + [''.join(str(r >> j & 1) for r in rows) for j in range(n)]:
        assert all(len(x) % 2 == 0 for x in line.split('0')), line
    svg(n, rows, total, path)
