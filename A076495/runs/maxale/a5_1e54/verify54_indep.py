#!/usr/bin/env python3
"""Independent check of the a(5) > 10^54 run (written without reading check54.py).

Slice semantics, from run_slice in sle.c: a line "k c U Q S" searches
x = Q*y with y <= floor(U/Q), gcd(y, S) = 1, x > c, sigma(x) = k*x + c,
using sigma(Q*y) = sigma(Q)*sigma(y), which needs rad(Q) | S.
So the slice is the set {x <= U : v_p(x) = v_p(Q) for every prime p | S}.

Checks:
 1. every job file's slices appear exactly once as JOB lines in its .out,
    each followed by a STAT line with sols 0; no SOL/BADSOL/other lines;
 2. the only stderr output is "slow node" diagnostics;
 3. for every k the slices cover each x <= U exactly once (k <= 8 is all
    that can occur, by Robin's bound sigma(x)/x < 8.73 for x <= 10^54).
"""
import sys, os, glob, math
from collections import Counter, defaultdict

QDIR = sys.argv[1]

def big(s):
    if '^' in s:
        b, e = s.split('^')
        return int(b) ** int(e)
    return int(s)

def factor_small(n, limit=10**6):
    f = {}
    p = 2
    while n > 1:
        if p > limit:
            raise ValueError("not smooth")
        while n % p == 0:
            n //= p
            f[p] = f.get(p, 0) + 1
        p += 1 if p == 2 else 2
    return f

problems = []
all_slices = []
nodes_by = Counter()
jobs = sorted(glob.glob(os.path.join(QDIR, 'jobs', '*.job')))
for jf in jobs:
    base = os.path.basename(jf)[:-4]
    want = []
    for line in open(jf):
        t = line.split()
        if not t or t[0].startswith('#'):
            continue
        if len(t) != 5:
            problems.append(f"{base}: odd job line {line!r}")
            continue
        sl = (int(t[0]), big(t[1]), big(t[2]), big(t[3]), big(t[4]))
        want.append(sl)
        all_slices.append(sl)
    outp = os.path.join(QDIR, 'done', base + '.out')
    if not os.path.exists(outp):
        problems.append(f"{base}: no output")
        continue
    got = []
    lines = open(outp).read().splitlines()
    i = 0
    while i < len(lines):
        t = lines[i].split()
        if t and t[0] == 'JOB' and len(t) == 7:
            sl = (int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5]))
            got.append(sl)
            if i + 1 >= len(lines) or not lines[i + 1].startswith('STAT '):
                problems.append(f"{base}: JOB without STAT: {lines[i]}")
                i += 1
                continue
            s = lines[i + 1].split()
            kv = dict(zip(s[1::2], s[2::2]))
            if kv.get('sols') != '0':
                problems.append(f"{base}: sols {kv.get('sols')} in {lines[i]}")
            part = 'odd3' if (sl[0] == 3 and sl[4] % 2 == 0 and sl[4] != 2) else 'other'
            nodes_by[part] += int(kv['nodes'])
            i += 2
        else:
            problems.append(f"{base}: unexpected line {lines[i]!r}")
            i += 1
    if Counter(want) != Counter(got):
        problems.append(f"{base}: slices differ: want {len(want)} got {len(got)}; "
                        f"missing {list((Counter(want) - Counter(got)).keys())[:3]}")
    errp = os.path.join(QDIR, 'done', base + '.err')
    if os.path.exists(errp):
        for line in open(errp):
            if not line.startswith('slow node '):
                problems.append(f"{base}.err: {line.rstrip()}")
    else:
        problems.append(f"{base}: no .err file")

print(f"job files {len(jobs)}, slices {len(all_slices)}, distinct {len(set(all_slices))}")
print(f"nodes: odd x for k = 3: {nodes_by['odd3']:,}; all others: {nodes_by['other']:,}")

# ---- coverage ----
U_all = {sl[2] for sl in all_slices}
c_all = {sl[1] for sl in all_slices}
print(f"U values {sorted(U_all)}, c values {sorted(c_all)}")
assert U_all == {10**54} and c_all == {5}
U = 10**54

# Robin (1984), unconditional: sigma(n)/n < e^g loglog n + 0.6483/loglog n for n >= 3
g = 0.5772156649015329
ll = math.log(math.log(U))
kmax_robin = math.exp(g) * ll + 0.6483 / ll
print(f"Robin bound at 10^54: sigma(x)/x < {kmax_robin:.4f}, so k <= {int(kmax_robin)}")

by_k = defaultdict(list)
for (k, c, u, Q, S) in all_slices:
    fq, fs = factor_small(Q), factor_small(S)
    if not set(fq) <= set(fs):
        problems.append(f"k={k} Q={Q} S={S}: rad(Q) does not divide S")
    by_k[k].append({p: fq.get(p, 0) for p in fs})   # the slice's valuation constraints

for k in range(1, 17):
    if k not in by_k:
        problems.append(f"k={k}: no slices")
missing_k = [k for k in range(1, int(kmax_robin) + 1) if k not in by_k]

stats = Counter()
def check_k(k, cons):
    primes = sorted({p for c in cons for p in c})
    def rec(i, pref, Qp, cand):
        stats['nodes'] += 1
        done = [c for c in cand if set(c) <= set(primes[:i])]
        if done:
            if len(cand) > 1:
                problems.append(f"k={k}: overlap at prefix {pref} ({len(cand)} slices)")
            stats['covered'] += 1
            return
        if Qp > U:
            stats['empty'] += 1
            return
        if i == len(primes):
            problems.append(f"k={k}: gap at prefix {pref} (x = {Qp} * y, y coprime to {primes})")
            return
        p = primes[i]
        e = 0
        while Qp * p ** e <= U:
            sub = [c for c in cand if c.get(p, e) == e]
            rec(i + 1, pref + ((p, e),), Qp * p ** e, sub)
            e += 1
        # e here is the first exponent with Qp*p^e > U: that cylinder is empty;
        # any slice constraining p to a higher exponent is empty too (harmless)
    rec(0, (), 1, cons)

for k in sorted(by_k):
    before = len(problems)
    check_k(k, by_k[k])
    print(f"k={k:2d}: {len(by_k[k]):5d} slices, primes in S: "
          f"{sorted({p for c in by_k[k] for p in c})}, "
          f"{'covers every x <= 10^54 exactly once' if len(problems) == before else 'PROBLEM'}")
print(f"coverage recursion: {stats['nodes']} cylinders, {stats['covered']} covered, {stats['empty']} empty (> U)")
if missing_k:
    problems.append(f"k values with no slice: {missing_k}")

# slice cylinders that are empty (Q > U) would be wasted but harmless
print(f"slices with Q > U: {sum(1 for s in all_slices if s[3] > U)}")
print()
if problems:
    print(f"{len(problems)} PROBLEMS:")
    for p in problems[:40]:
        print("  ", p)
    sys.exit(1)
print("ALL CHECKS PASS")
