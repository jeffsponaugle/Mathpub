#!/usr/bin/env python3
"""symsearch.py -- exact computation of a(n) with NO bound on the labels.

a(n) = minimum number of edges of a sum-free edge saturated graph on n vertices.

Method (see NOTES.md for the proofs)
------------------------------------
Sort the label multiset: distinct values v_1 < ... < v_k, multiplicities m_1..m_k.
The minimum number of edges for that multiset is  sum_j C(m_j,2) + m_j*f_j, where f_j is
the least size of a multiset D_j of smaller labels with
   (i)  v_j not a subset sum of D_j,
   (ii) v_j - y in P(D_j) for every smaller label y having a copy outside D_j.
Classes are added in increasing order.  Because labels are arbitrary positive reals
(equivalently integers, by homogeneity and density of rationals), the values are kept
SYMBOLIC: each v_j is a linear form in d free parameters.

   * A class adjacent to every smaller vertex ("free" class) introduces a new parameter.
   * Any other class has  v_j = v_i + (sum of a sub-multiset of D_j)  for its largest
     uncovered class i, hence is a known linear form.  The remaining uncovered classes
     must have witnesses too; if a witness is not an identity on the current parameter
     space we branch over all witnesses, each imposing a linear equation (dimension drops).
   * A node is kept iff the open cone {0 < v_1 < v_2 < ... } is nonempty (exact
     Fourier-Motzkin) and no condition (i) is violated identically.  At a leaf, a generic
     point of that open cone is a genuine labeling, so every leaf is realizable.

When d == 1 all values are concrete integers and a fast bitmask routine is used.

Pruning uses the counting bound  f_j >= t(j) := min{t : 2^t + t >= j}.

Usage:  symsearch.py nmin nmax [--all] [--quiet]
   --all    : enumerate all optimal structures at the optimal budget (default: stop at first)
"""
import sys
from math import gcd, comb

sys.setrecursionlimit(10000)

MAXC = 80


def tmin(j):
    if j <= 1:
        return 0
    t = 1
    while (1 << t) + t < j:
        t += 1
    return t


INF = 1 << 30
LBrest = [[0] * (MAXC + 2) for _ in range(MAXC + 3)]
for _j in range(MAXC + 1, 0, -1):
    for _r in range(0, MAXC + 1):
        if _r == 0:
            LBrest[_j][_r] = 0
        elif _j == MAXC + 1:
            LBrest[_j][_r] = INF
        else:
            LBrest[_j][_r] = min(
                comb(_m, 2) + _m * tmin(_j) + LBrest[_j + 1][_r - _m] for _m in range(1, _r + 1)
            )


# ----------------------------------------------------------------------------------------
# exact linear helpers (integer vectors = linear forms on the parameter space R^d)
# ----------------------------------------------------------------------------------------
def vadd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def vsub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def vnorm(a):
    g = 0
    for x in a:
        g = gcd(g, x)
    if g > 1:
        return tuple(x // g for x in a)
    return a


def cone_feasible(forms, d):
    """Is there w in R^d with g.w > 0 for all g in forms?  Exact Fourier-Motzkin."""
    cur = set()
    for g in forms:
        g = vnorm(g)
        if not any(g):
            return False
        cur.add(g)
    for var in range(d - 1, -1, -1):
        pos = [g for g in cur if g[var] > 0]
        neg = [g for g in cur if g[var] < 0]
        if not pos or not neg:
            cur = {g for g in cur if g[var] == 0}
            continue
        new = {g for g in cur if g[var] == 0}
        for p in pos:
            for q in neg:
                a, b = -q[var], p[var]
                h = vnorm(tuple(a * x + b * y for x, y in zip(p, q)))
                if not any(h):
                    return False
                new.add(h)
        cur = new
    return True


def chain_forms(vals):
    forms = [vals[0]]
    for i in range(1, len(vals)):
        forms.append(vsub(vals[i], vals[i - 1]))
    return forms


def specialize(vecs, e):
    """Restrict linear forms to the hyperplane e.w = 0.  Returns forms in d-1 coordinates."""
    d = len(e)
    p = max(i for i in range(d) if e[i] != 0)
    ep = e[p]
    out = []
    for u in vecs:
        up = u[p]
        out.append(tuple(ep * u[q] - e[q] * up for q in range(d) if q != p))
    g = 0
    for u in out:
        for x in u:
            g = gcd(g, x)
    if g > 1:
        out = [tuple(x // g for x in u) for u in out]
    return out


def subset_sums_vec(vals, counts, d):
    """All sub-multiset sums (including the empty sum) of the multiset given by counts."""
    sums = {tuple([0] * d)}
    for v, c in zip(vals, counts):
        for _ in range(c):
            sums = sums | {vadd(s, v) for s in sums}
    return sums


# ----------------------------------------------------------------------------------------
# search
# ----------------------------------------------------------------------------------------
class Search:
    def __init__(self, N, budget, find_all=False):
        self.N = N
        self.budget = budget
        self.find_all = find_all
        self.nodes_int = 0
        self.nodes_sym = 0
        self.solutions = []  # (cost, description)
        self.stop = False
        self.maxdim = 1

    # ---- budget helper -------------------------------------------------------------
    def fmax(self, k, r, cost):
        best = -1
        for m in range(1, r + 1):
            slack = self.budget - cost - comb(m, 2) - LBrest[k + 2][r - m]
            if slack < 0:
                continue
            f = slack // m
            if f > best:
                best = f
        return best

    def record(self, d, vals, mults, cost, fs):
        self.solutions.append((cost, d, list(vals), list(mults), list(fs)))
        if not self.find_all:
            self.stop = True

    # ---- integer mode (d == 1) -----------------------------------------------------
    def dfs_int(self, vals, mults, fs, cnt, cost):
        if self.stop:
            return
        self.nodes_int += 1
        N = self.N
        r = N - cnt
        if r == 0:
            self.record(1, [(v,) for v in vals], mults, cost, fs)
            return
        k = len(vals)
        Fmax = self.fmax(k, r, cost)
        if Fmax < 0:
            return
        vmax = vals[-1]
        Mt = [0] * (Fmax + 1)
        counts = [0] * k
        lowmask = (1 << (vmax + 1)) - 1

        def enum(i, size, P):
            if i == k:
                X = -1
                unc = False
                for a in range(k):
                    if counts[a] < mults[a]:
                        unc = True
                        X &= P << vals[a]
                        if not X:
                            return
                if not unc:
                    return  # free class: handled symbolically below
                X &= ~P
                X &= ~lowmask
                Mt[size] |= X
                return
            Q = P
            mi = mults[i]
            vi = vals[i]
            for c in range(0, mi + 1):
                if size + c > Fmax:
                    break
                counts[i] = c
                enum(i + 1, size + c, Q)
                Q |= Q << vi
            counts[i] = 0

        enum(0, 0, 1)
        done = 0
        for f in range(0, Fmax + 1):
            cand = Mt[f] & ~done
            done |= cand
            while cand:
                low = cand & -cand
                x = low.bit_length() - 1
                cand ^= low
                for m in range(1, r + 1):
                    c2 = cost + comb(m, 2) + m * f
                    if c2 > self.budget:
                        break
                    if c2 + LBrest[k + 2][r - m] > self.budget:
                        continue
                    self.dfs_int(vals + [x], mults + [m], fs + [f], cnt + m, c2)
                    if self.stop:
                        return
        # free class: adjacent to all cnt smaller vertices; new parameter
        if cnt <= Fmax:
            f = cnt
            svals = [(v, 0) for v in vals] + [(0, 1)]
            Ds = [None] * k + [tuple(mults)]
            for m in range(1, r + 1):
                c2 = cost + comb(m, 2) + m * f
                if c2 > self.budget:
                    break
                if c2 + LBrest[k + 2][r - m] > self.budget:
                    continue
                self.dfs_sym(2, svals, mults + [m], Ds, fs + [f], cnt + m, c2)
                if self.stop:
                    return

    # ---- symbolic mode (d >= 2) ----------------------------------------------------
    def to_int_state(self, vals):
        """vals: 1-dim forms with a nonempty cone.  Return positive integers or None."""
        forms = chain_forms(vals)
        sgn = 0
        for g in forms:
            if g[0] == 0:
                return None
            s = 1 if g[0] > 0 else -1
            if sgn == 0:
                sgn = s
            elif s != sgn:
                return None
        ints = [sgn * v[0] for v in vals]
        g = 0
        for x in ints:
            g = gcd(g, x)
        return [x // g for x in ints]

    def check_Ds(self, d, vals, Ds):
        """condition (i) for all classes with an explicit D: v_j not in P(D_j) identically."""
        for j, D in enumerate(Ds):
            if D is None:
                continue
            sums = subset_sums_vec(vals[:j], D, d)
            if vals[j] in sums:
                return False
        return True

    def children_sym(self, d, vals, mults, Ds, Fmax, cnt):
        """Yield (d', vals' (incl. new class), Ds' (incl. new class), f) for non-free classes."""
        k = len(vals)
        zero = tuple([0] * d)
        counts = [0] * k
        out = []
        seen = set()

        def resolve(dd, vv, x, D, DDs, U, f):
            """vv: current class forms (dimension dd), x: new class form.  Witness for
            U[-1] holds identically.  Find/branch witnesses for the remaining classes."""
            sums = subset_sums_vec(vv, D, dd)
            if x in sums:
                return  # (i) violated identically
            zero_dd = tuple([0] * dd)
            allv = vv + [x]
            # the open cone 0 < v_1 < ... < v_k < x must be nonempty (it only shrinks later)
            if dd == 1:
                ints = self.to_int_state(allv)
                if ints is None:
                    return
            else:
                if not cone_feasible(chain_forms(allv), dd):
                    return
            bad = None
            for i in U[:-1]:
                g = vsub(x, vv[i])
                if g not in sums:
                    bad = i
                    break
            if bad is None:
                if dd == 1:
                    key = (1, tuple(ints), D)
                    if key in seen:
                        return
                    seen.add(key)
                    out.append((1, [(t,) for t in ints], [None] * (k + 1), f))
                else:
                    key = (dd, tuple(allv), D)
                    if key in seen:
                        return
                    seen.add(key)
                    out.append((dd, allv, DDs + [D], f))
                return
            if dd < 2:
                return
            target = vsub(x, vv[bad])
            for s in sums:
                if s == zero_dd:
                    continue
                e = vsub(target, s)  # nonzero: no identical witness exists
                sp = specialize(vv + [x], e)
                nv, nx = sp[:-1], sp[-1]
                nd = dd - 1
                allv = nv + [nx]
                # cheap necessary test, then exact feasibility
                if nd == 1:
                    if self.to_int_state(allv) is None:
                        continue
                else:
                    if not cone_feasible(chain_forms(allv), nd):
                        continue
                if not self.check_Ds(nd, nv, DDs):
                    continue
                resolve(nd, nv, nx, D, DDs, U, f)

        def enum(i, size, sums):
            if i == k:
                U = [a for a in range(k) if counts[a] < mults[a]]
                if not U:
                    return  # free class handled by caller
                D = tuple(counts)
                istar = U[-1]
                base = vals[istar]
                for s in sums:
                    if s == zero:
                        continue
                    x = vadd(base, s)
                    if x in sums:
                        continue
                    resolve(d, vals, x, D, Ds, U, size)
                return
            S = sums
            vi = vals[i]
            for c in range(0, mults[i] + 1):
                if size + c > Fmax:
                    break
                counts[i] = c
                enum(i + 1, size + c, S)
                S = S | {vadd(s, vi) for s in S}
            counts[i] = 0

        enum(0, 0, {zero})
        return out

    def dfs_sym(self, d, vals, mults, Ds, fs, cnt, cost):
        if self.stop:
            return
        self.nodes_sym += 1
        if d > self.maxdim:
            self.maxdim = d
        N = self.N
        r = N - cnt
        if r == 0:
            self.record(d, vals, mults, cost, fs)
            return
        k = len(vals)
        Fmax = self.fmax(k, r, cost)
        if Fmax < 0:
            return
        for (nd, nvals, nDs, f) in self.children_sym(d, vals, mults, Ds, Fmax, cnt):
            for m in range(1, r + 1):
                c2 = cost + comb(m, 2) + m * f
                if c2 > self.budget:
                    break
                if c2 + LBrest[k + 2][r - m] > self.budget:
                    continue
                if nd == 1:
                    self.dfs_int([v[0] for v in nvals], mults + [m], fs + [f], cnt + m, c2)
                else:
                    self.dfs_sym(nd, nvals, mults + [m], nDs, fs + [f], cnt + m, c2)
                if self.stop:
                    return
        if cnt <= Fmax:
            f = cnt
            svals = [v + (0,) for v in vals] + [tuple([0] * d + [1])]
            nDs = Ds + [tuple(mults)]
            for m in range(1, r + 1):
                c2 = cost + comb(m, 2) + m * f
                if c2 > self.budget:
                    break
                if c2 + LBrest[k + 2][r - m] > self.budget:
                    continue
                self.dfs_sym(d + 1, svals, mults + [m], nDs, fs + [f], cnt + m, c2)
                if self.stop:
                    return

    def run(self):
        N = self.N
        for m1 in range(1, N + 1):
            c = comb(m1, 2)
            if c + LBrest[2][N - m1] > self.budget:
                continue
            self.dfs_int([1], [m1], [0], m1, c)
            if self.stop:
                break
        return self.solutions


def fmt_solution(sol):
    cost, d, vals, mults, fs = sol
    if d == 1:
        parts = []
        for v, m in zip(vals, mults):
            parts.append(f"{v[0]}" if m == 1 else f"{v[0]}^{m}")
        return "labels " + " ".join(parts) + "   [f: " + " ".join(map(str, fs)) + "]"
    parts = []
    for v, m in zip(vals, mults):
        parts.append(f"{v}" if m == 1 else f"{v}^{m}")
    return f"{d}-parameter family " + " ".join(parts) + "   [f: " + " ".join(map(str, fs)) + "]"


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    find_all = "--all" in sys.argv
    quiet = "--quiet" in sys.argv
    nmin, nmax = int(args[0]), int(args[1])
    for N in range(nmin, nmax + 1):
        budget = LBrest[1][N]
        tot_int = tot_sym = 0
        maxdim = 1
        while True:
            S = Search(N, budget, find_all=find_all)
            sols = S.run()
            tot_int += S.nodes_int
            tot_sym += S.nodes_sym
            maxdim = max(maxdim, S.maxdim)
            if sols:
                break
            if not quiet:
                print(
                    f"   n={N}: no structure with <= {budget} edges "
                    f"(nodes int {S.nodes_int}, sym {S.nodes_sym}, max dim {S.maxdim})",
                    flush=True,
                )
            budget += 1
        print(
            f"a({N}) = {budget}   countLB={LBrest[1][N]}  nodes: int {tot_int}, sym {tot_sym}, "
            f"maxdim {maxdim}" + (f"  #optimal structures found: {len(sols)}" if find_all else ""),
            flush=True,
        )
        if not quiet:
            nrigid = sum(1 for s in sols if s[1] == 1)
            if find_all:
                print(f"     rigid (1-parameter) optima: {nrigid}, higher-dim families: {len(sols) - nrigid}")
            for s in sols[: (6 if find_all else 1)]:
                print("     " + fmt_solution(s), flush=True)


if __name__ == "__main__":
    main()
