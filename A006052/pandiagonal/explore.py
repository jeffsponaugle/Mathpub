# Structure of pandiagonal squares of prime order n: solution-space rank function, symmetry group, short relations.
import sys, itertools, random
n = int(sys.argv[1]) if len(sys.argv) > 1 else 7
P = 2147483629  # a prime, != n
cells = [(i, j) for i in range(n) for j in range(n)]
idx = {c: k for k, c in enumerate(cells)}
N = n * n
special = [(1, 0), (0, 1), (1, 1), (1, -1)]          # normals: rows i, cols j, i+j, i-j
allnorm = [(1, t) for t in range(n)] + [(0, 1)]
def proj(v):
    a, b = v[0] % n, v[1] % n
    for s in range(1, n):
        w = (a * s % n, b * s % n)
        if w[0] == 1 or (w[0] == 0 and w[1] == 1):
            return w
spec = {proj(v) for v in special}
other = [v for v in allnorm if proj(v) not in spec]   # normals of the non-special ("free") line classes
print("order", n, "free classes (normals):", other)

# basis of V0 = zero-sum pandiagonal space: differences of parallel free-class lines
basis = []
for (a, b) in other:
    for t in range(1, n):
        vec = [0] * N
        for (i, j) in cells:
            v = (a * i + b * j) % n
            if v == t: vec[idx[(i, j)]] = 1
            elif v == 0: vec[idx[(i, j)]] = -1
        basis.append(vec)
D = len(basis)
rows = [[basis[k][c] % P for k in range(D)] for c in range(N)]   # functional of each cell
# check: orthogonal to all special lines
for (a, b) in special:
    for t in range(n):
        line = [idx[c] for c in cells if (a * c[0] + b * c[1]) % n == t]
        for k in range(D):
            assert sum(basis[k][c] for c in line) == 0

class Span:
    def __init__(self):
        self.ech = []      # list of (pivot, row)
    def reduce(self, r):
        r = r[:]
        for piv, e in self.ech:
            if r[piv]:
                f = r[piv]
                r = [(x - f * y) % P for x, y in zip(r, e)]
        return r
    def add(self, r):
        r = self.reduce(r)
        for p, x in enumerate(r):
            if x:
                inv = pow(x, P - 2, P)
                r = [y * inv % P for y in r]
                self.ech.append((p, r))
                return True
        return False
    def contains(self, r):
        return not any(self.reduce(r))
    def copy(self):
        s = Span(); s.ech = list(self.ech); return s

def rank(S):
    sp = Span(); r = 0
    for c in S: r += sp.add(rows[c])
    return r
print("dim V0 =", rank(range(N)), "(expected", (n - 1) * (n - 3), ")")

# symmetry group: affine maps whose linear part permutes the special normals
G0 = []
for a, b, c, d in itertools.product(range(n), repeat=4):
    if (a * d - b * c) % n == 0: continue
    # acts on points x -> M x ; normals transform by inverse transpose; test via lines: image of each special line class is special
    ok = True
    for (u, v) in special:
        # direction vector of the line class with normal (u,v): (-v,u)
        dx, dy = (-v) % n, u % n
        ex, ey = (a * dx + b * dy) % n, (c * dx + d * dy) % n
        nrm = proj(((-ey) % n, ex))  # normal of image direction... (ex,ey) direction -> normal (-ey,ex)
        if nrm not in spec: ok = False; break
    if ok: G0.append((a, b, c, d))
print("linear stabiliser order:", len(G0), " full affine group:", len(G0) * N, " per D4-orbit:", len(G0) * N // 8)
# orbits of nonzero cells under G0
seen = set(); orbs = []
for c in cells:
    if c == (0, 0) or c in seen: continue
    o = {((a * c[0] + b * c[1]) % n, (cc * c[0] + d * c[1]) % n) for (a, b, cc, d) in G0}
    seen |= o; orbs.append(sorted(o))
print("orbits of nonzero cells under linear stabiliser:", [len(o) for o in orbs], "reps", [o[0] for o in orbs])

def closure(sp):
    return [c for c in range(N) if sp.contains(rows[c])]

# greedy order: repeatedly add the free cell that maximises closure size (lookahead 1), random tie-break
def greedy(seed, start=None):
    rnd = random.Random(seed)
    sp = Span(); order = []; free = []
    cl = set()
    prof = []
    if start:
        for c in start:
            if sp.add(rows[c]): free.append(c)
        cl = set(closure(sp)); prof.append((len(free), len(cl)))
    while len(cl) < N:
        best = None; bestv = -1; cands = []
        for c in range(N):
            if c in cl: continue
            s2 = sp.copy(); s2.add(rows[c])
            v = len(closure(s2))
            if v > bestv: bestv = v; cands = [c]
            elif v == bestv: cands.append(c)
        c = rnd.choice(cands)
        sp.add(rows[c]); free.append(c)
        cl = set(closure(sp)); prof.append((len(free), len(cl)))
    return free, prof

if __name__ == "__main__":
    best = None
    for seed in range(int(sys.argv[2]) if len(sys.argv) > 2 else 6):
        free, prof = greedy(seed, start=[idx[(0, 0)]])
        key = [p[1] for p in prof]
        print("seed", seed, "profile (free,closure):", " ".join(f"{a}:{b}" for a, b in prof))
        if best is None or sum(key) > best[0]:
            best = (sum(key), free, prof)
    print("best free-cell order:", [cells[c] for c in best[1]])
