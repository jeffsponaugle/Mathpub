# Independent check of the depth-first order via the pairwise "meeting point" rule:
# for n, m in the same column, let w be the first common term of their trajectories,
# p_n, p_m the terms just before w.  The branch containing the smaller number
# (= continuation of w's row) is higher; otherwise the larger predecessor (tie='pred')
# or the branch with the smaller minimum (tie='leaf') is higher.
import sys
from functools import cmp_to_key
from a140595 import Tree, second_nondivisor
N = int(sys.argv[1]); tie = sys.argv[2]
X = N + 3000
f = [0]*(X+1)
for n in range(1, X+1): f[n] = n + second_nondivisor(n)
# minimum of the subtree of v (all x whose trajectory contains v), computed via preimages
minsub = list(range(X+1))
for v in range(1, X+1):
    w = f[v]
    if w <= X and minsub[v] < minsub[w]: minsub[w] = minsub[v]
def traj(n, k=80):
    t = [n]
    for _ in range(k): t.append(f[t[-1]])
    return t
def cmp(n, m):
    tn, tm = traj(n), traj(m)
    sm = set(tm)
    i = next(i for i, x in enumerate(tn) if x in sm)
    w = tn[i]; j = tm.index(w)
    pn, pm = tn[i-1], tm[j-1]
    if minsub[pn] == minsub[w]: return -1
    if minsub[pm] == minsub[w]: return 1
    if tie == 'pred': return -1 if pn > pm else 1
    return -1 if minsub[pn] < minsub[pm] else 1
seq = []
k = 0
while len(seq) < N:
    col = [n for n in range(4*k, 4*k+4) if n >= 1]
    seq += sorted(col, key=cmp_to_key(cmp)); k += 1
seq = seq[:N]
T = Tree(N + 8, tie)
print(tie, "agree on first", N, "terms:", seq == T.terms(N))
