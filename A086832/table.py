#!/usr/bin/env python3
"""Extend A220614: T(R,k) = number of R x k matrices with only even runs of 1s in rows and columns.

  table.py run D --kmin A --kmax B [--w 16|32] [--extra K] [--workers ...] [--part I,J,../K]
  table.py bfile D [residue files ...]

'run': for each width k in [A, B], one table-mode sweep per modulus gives T(R, k) for
R = k .. D+1-k (antidiagonals up to D; smaller R follow from T(R,k) = T(k,R)).  Moduli: product
> 2 * (rigorous bound for the largest entry T(D+1-k, k)) plus K extra.
'bfile': rebuilds each entry by CRT (moduli taken from the largest down until the product
exceeds 2 * its bound, all remaining moduli must agree), checks symmetry, writes b220614.txt
for antidiagonals 1..D.
"""
import argparse, os, subprocess, sys, threading, time
from math import prod
from functools import lru_cache
import bound as sb
from run import primes_below, fib, crt

HERE = os.path.dirname(os.path.abspath(__file__))

def hmax_for(k):
    return 10 if k <= 30 else 13

_strips = {}
def entry_bound(R, k):
    """rigorous upper bound for T(R,k), R >= k: strips of h rows across width k"""
    h = hmax_for(k)
    if (k, h) not in _strips:
        hs = range(1, h + 1)
        _strips[(k, h)] = ({j: sb.strip(j, k) for j in hs}, {j: sb.strip(j, k, top=True) for j in hs},
                           {j: sb.strip(j, k, True, True) for j in hs})
    M, T, F = _strips[(k, h)]
    if R <= h:
        b = F[R]
    else:
        @lru_cache(None)
        def inner(m):
            return 1 if m == 0 else min(M[j] * inner(m - j) for j in M if j <= m)
        b = min(T[x] * T[y] * inner(R - x - y) for x in M for y in M if x + y <= R)
    return min(b, fib(k + 1) ** R, fib(R + 1) ** k)

def moduli(k, Rmax, w, extra):
    B = entry_bound(Rmax, k)
    pr, gen = [], primes_below(2**31 if w == 32 else 2**15)
    while prod(pr) <= 2 * B:
        pr.append(next(gen))
    return pr + [next(gen) for _ in range(extra)]

def load(files):
    res = {}
    for fn in files:
        if not os.path.exists(fn): continue
        for line in open(fn):
            f = line.split()
            if len(f) < 4: continue
            k, R, p, r = map(int, f[:4])
            if res.setdefault((R, k), {}).setdefault(p, r) != r:
                sys.exit(f'conflicting residues T({R},{k}) mod {p}')
    return res

def cmd_run(a):
    cache = a.cache
    have = load([cache])
    ps, pk = a.part.split('/')
    parts, pk = {int(x) for x in ps.split(',')}, int(pk)
    jobs = []
    for k in range(a.kmin, a.kmax + 1):
        Rmax = a.D + 1 - k
        if Rmax < k: continue
        pr = moduli(k, Rmax, a.w, a.extra)
        todo = [p for i, p in enumerate(pr) if i % pk in parts and p not in have.get((Rmax, k), {})]
        print(f'k={k}: R={k}..{Rmax}, {len(pr)} moduli, {len(todo)} to run', flush=True)
        jobs += [(k, Rmax, p) for p in todo]
    lock = threading.Lock()
    def worker(h):
        while True:
            with lock:
                if not jobs: return
                k, Rmax, p = jobs.pop(0)
            pre = os.path.join(HERE, f'a086832_{a.w}') if h == 'local' else h
            t0 = time.time()
            rmin = max(1, k - 2)            # R = k-2, k-1: symmetry cross-checks
            out = subprocess.run(f'A086832_RMIN={rmin} {pre} {k} {-Rmax} {p}', shell=True,
                                 capture_output=True, text=True)
            lines = [l for l in out.stdout.split('\n') if l.strip()]
            if out.returncode or len(lines) != Rmax - rmin + 1:
                print(f'[{h}] k={k} p={p} FAILED: {out.stderr.strip()}', flush=True)
                with lock: jobs.append((k, Rmax, p))
                return
            with lock:
                with open(cache, 'a') as fh: fh.write('\n'.join(lines) + '\n')
            print(f'[{h}] k={k} p={p} {time.time() - t0:.1f}s', flush=True)
    ths = [threading.Thread(target=worker, args=(h,)) for h in a.workers.split('|')]
    for t in ths: t.start()
    for t in ths: t.join()

def cmd_bfile(a):
    res = load(a.files or [os.path.join(HERE, 'table_residues.txt')])
    T = {}
    for k in range(1, a.D + 1):
        for R in range(k, a.D + 2 - k):
            if k == 1:
                T[(R, 1)] = 1; continue
            ms = sorted(res.get((R, k), {}), reverse=True)
            B = entry_bound(R, k)
            j = 0
            while j < len(ms) and prod(ms[:j]) <= 2 * B: j += 1
            if prod(ms[:j]) <= 2 * B or j == len(ms):
                sys.exit(f'T({R},{k}): not enough moduli ({len(ms)})')
            x, _ = crt([(p, res[(R, k)][p]) for p in ms[:j]])
            bad = [p for p in ms[j:] if x % p != res[(R, k)][p]]
            if bad: sys.exit(f'T({R},{k}): CONSISTENCY FAILURE {bad}')
            T[(R, k)] = x
    get = lambda r, c: T[(max(r, c), min(r, c))]
    # symmetry: T(R,k) with R < k from width-k sweeps must match T(k,R) from width-R sweeps
    nsym = 0
    for (R, k), d in res.items():
        if R < k and (k, R) in T:
            for p, r in d.items():
                nsym += 1
                if T[(k, R)] % p != r: sys.exit(f'symmetry failure T({R},{k}) mod {p}')
    print(f'symmetry cross-checks passed: {nsym}')
    out = os.path.join(HERE, 'b220614.txt')
    i = 0
    with open(out, 'w') as f:
        for d in range(1, a.D + 1):
            for r in range(1, d + 1):
                i += 1
                f.write(f'{i} {get(r, d + 1 - r)}\n')
    print(f'wrote {out}: antidiagonals 1..{a.D}, {i} terms, largest {max(len(str(x)) for x in T.values())} digits')

def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest='cmd', required=True)
    r = sp.add_parser('run'); r.add_argument('D', type=int)
    r.add_argument('--kmin', type=int, default=2); r.add_argument('--kmax', type=int, default=99)
    r.add_argument('--w', type=int, default=32); r.add_argument('--extra', type=int, default=2)
    r.add_argument('--workers', default='local'); r.add_argument('--part', default='0/1')
    r.add_argument('--cache', default=os.path.join(HERE, 'table_residues.txt'))
    b = sp.add_parser('bfile'); b.add_argument('D', type=int); b.add_argument('files', nargs='*')
    a = ap.parse_args()
    cmd_run(a) if a.cmd == 'run' else cmd_bfile(a)

if __name__ == '__main__':
    main()
