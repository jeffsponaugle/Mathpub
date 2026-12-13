# Integer lattice of zero-sum pandiagonal arrays of order n: Z-basis of ker(M), its reduction mod n, index of the knight-difference sublattice.
import sys, os
from fractions import Fraction
n = int(sys.argv[1]) if len(sys.argv) > 1 else 7
N = n * n
cells = [(i, j) for i in range(n) for j in range(n)]
idx = {c: k for k, c in enumerate(cells)}
lines = []
for (a, b) in [(1, 0), (0, 1), (1, 1), (1, -1)]:
    for t in range(n):
        lines.append([idx[c] for c in cells if (a * c[0] + b * c[1]) % n == t])
M = [[1 if c in set(l) else 0 for c in range(N)] for l in lines]
# column-style integer elimination: T unimodular (N x N), work on columns of M
T = [[int(i == j) for j in range(N)] for i in range(N)]
A = [row[:] for row in M]
piv_cols = []
free_cols = list(range(N))
for r in range(len(A)):
    cols = [c for c in free_cols if A[r][c] != 0]
    while len(cols) > 1:
        cols.sort(key=lambda c: abs(A[r][c]))
        c0 = cols[0]
        for c in cols[1:]:
            q = A[r][c] // A[r][c0]
            if q:
                for rr in range(len(A)): A[rr][c] -= q * A[rr][c0]
                for rr in range(N): T[rr][c] -= q * T[rr][c0]
        cols = [c for c in free_cols if A[r][c] != 0]
    if cols:
        piv_cols.append(cols[0]); free_cols.remove(cols[0])
ker = [[T[r][c] for r in range(N)] for c in free_cols]
for v in ker:
    for l in lines: assert sum(v[c] for c in l) == 0
print("order", n, "rank of line system:", len(piv_cols), " kernel rank:", len(ker))
def rank_mod(vs, p):
    vs = [[x % p for x in v] for v in vs]; r = 0
    for col in range(len(vs[0])):
        pr = next((i for i in range(r, len(vs)) if vs[i][col]), None)
        if pr is None: continue
        vs[r], vs[pr] = vs[pr], vs[r]
        inv = pow(vs[r][col], p - 2, p); vs[r] = [x * inv % p for x in vs[r]]
        for i in range(len(vs)):
            if i != r and vs[i][col]:
                f = vs[i][col]; vs[i] = [(x - f * y) % p for x, y in zip(vs[i], vs[r])]
        r += 1
    return r, vs[:r]
r7, red = rank_mod(ker, n)
print("rank of kernel lattice mod", n, "=", r7)
print("rank of the line system mod", n, "=", rank_mod(M, n)[0], " mod 2 =", rank_mod(M, 2)[0], " mod 3 =", rank_mod(M, 3)[0])
# knight-difference sublattice rank mod n (index is n^(24 - that rank) if elementary divisors are 1 or n)
sys.argv = [sys.argv[0], str(n), "0"]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import explore as E
print("rank mod", n, "of knight-line-difference vectors:", rank_mod(E.basis, n)[0], "(so that sublattice has index >= %d^%d)" % (n, r7 - rank_mod(E.basis, n)[0]))
with open(f"nprime{n}.h", "w") as fh:
    fh.write(f"#define NB {r7}\nstatic const unsigned char nprime[NB][{N}]={{" + ",".join("{" + ",".join(map(str, v)) + "}" for v in red) + "};\n")
print("wrote reduced basis of N' (echelon form) to nprime%d.h" % n)
