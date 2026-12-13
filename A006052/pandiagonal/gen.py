# Generate a search plan (free-cell order + forced-cell formulas) for pandiagonal squares of prime order n.
# usage: gen.py n mode out.h     mode: greedy | lines
import sys, random, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from math import lcm
sys.argv_backup = sys.argv[:]
n = int(sys.argv[1]); mode = sys.argv[2]; out = sys.argv[3]; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
sys.argv = [sys.argv[0], str(n), "0"]
import explore as E
sys.argv = sys.argv_backup
N = n * n; D = E.D; rows = E.rows; idx = E.idx; cells = E.cells
rnd = random.Random(seed)

def greedy_extend(seq):
    sp = E.Span(); free = []
    for c in seq:
        if sp.add(rows[c]): free.append(c)
    cl = set(E.closure(sp))
    while len(cl) < N:
        best = -1; cands = []
        for c in range(N):
            if c in cl: continue
            s2 = sp.copy(); s2.add(rows[c]); v = len(E.closure(s2))
            if v > best: best, cands = v, [c]
            elif v == best: cands.append(c)
        c = rnd.choice(cands); sp.add(rows[c]); free.append(c); cl = set(E.closure(sp))
    return free

if mode == "greedy":
    free = greedy_extend([idx[(0, 0)]])
elif mode == "lines":
    seq = [idx[(0, j)] for j in range(n)] + [idx[(i, 0)] for i in range(1, n)] + [idx[(i, i)] for i in range(1, n)] + [idx[(i, (-i) % n)] for i in range(1, n)]
    free = greedy_extend(seq)
elif mode == "cross":
    seq = [idx[(0, j)] for j in range(n)] + [idx[(i, 0)] for i in range(1, n)]
    free = greedy_extend(seq)
else:
    raise SystemExit("mode?")
assert len(free) == D

# exact formulas: value(c) - mean = sum_f lam[c][f] * (x_f - mean)
B = [[Fraction(E.basis[k][c]) for k in range(D)] for c in free]      # D x D
# invert B (rows = free cells)
A = [B[i][:] + [Fraction(int(i == j)) for j in range(D)] for i in range(D)]
for col in range(D):
    piv = next(r for r in range(col, D) if A[r][col] != 0)
    A[col], A[piv] = A[piv], A[col]
    pv = A[col][col]; A[col] = [x / pv for x in A[col]]
    for r in range(D):
        if r != col and A[r][col] != 0:
            f = A[r][col]; A[r] = [x - f * y for x, y in zip(A[r], A[col])]
Binv = [row[D:] for row in A]
mean = Fraction(N + 1, 2)
plan = [[] for _ in range(D)]
maxden = 1
for c in range(N):
    if c in free: continue
    r = [Fraction(E.basis[k][c]) for k in range(D)]
    lam = [sum(r[k] * Binv[k][f] for k in range(D)) for f in range(D)]
    lvl = max(f for f in range(D) if lam[f] != 0)
    const = mean * (1 - sum(lam))
    den = lcm(const.denominator, *[l.denominator for l in lam])
    maxden = max(maxden, den)
    plan[lvl].append((c, den, int(const * den), [int(l * den) for l in lam]))
maxf = max(len(p) for p in plan)
prof = []; tot = 0
for k in range(D):
    tot += 1 + len(plan[k]); prof.append(tot)
with open(out, "w") as fh:
    fh.write(f"#define N {n}\n#define NN {N}\n#define NFREE {D}\n#define MAXF {maxf}\n")
    fh.write("static const int freecell[NFREE]={" + ",".join(map(str, free)) + "};\n")
    fh.write("static const int nforced[NFREE]={" + ",".join(str(len(p)) for p in plan) + "};\n")
    def tab(name, fn):
        fh.write(f"static const int {name}[NFREE][MAXF]={{" + ",".join("{" + ",".join(str(fn(e)) for e in p + [(0, 1, 0, [0] * D)] * (maxf - len(p))) + "}" for p in plan) + "};\n")
    tab("fcell", lambda e: e[0]); tab("fden", lambda e: e[1]); tab("fconst", lambda e: e[2])
    fh.write("static const int fcoef[NFREE][MAXF][NFREE]={" + ",".join("{" + ",".join("{" + ",".join(map(str, e[3])) + "}" for e in p + [(0, 1, 0, [0] * D)] * (maxf - len(p))) + "}" for p in plan) + "};\n")
print("order", n, "mode", mode, "free cells:", [cells[c] for c in free])
print("cells determined after each free level:", prof, " max denominator:", maxden)
print("forced per level:", [len(p) for p in plan])
