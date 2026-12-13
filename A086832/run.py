#!/usr/bin/env python3
"""Driver for a086832.c: pick moduli, run them (optionally spread over several hosts), CRT.

  run.py N [--w 16|32] [--extra K] [--hmax H] [--workers 'CMD1|CMD2|...'] [--part I/K]

Each worker is a shell command prefix to which "n R p" is appended ('local' = the binary
next to this script), e.g. 'numactl --cpunodebind=0 --membind=0 ./a086832_16'.  With
--part I/K only the moduli with index = I mod K are run (to split work between machines;
merge the residue files afterwards and run make_bfile.py).

Number of moduli: their product must exceed 2*B, where B is a rigorous upper bound for a(N):
F(N+1)^N (every row is one of the F(N+1) words whose runs of 1s all have even length) or,
with --hmax H, the strip bound of bound.py.  K extra moduli (default 1) are run as a
consistency check of the reconstruction.
Residues are cached in residues.txt so interrupted runs can resume.
"""
import argparse, os, subprocess, sys, threading, time
import bound as strip_bound
from math import prod

HERE = os.path.dirname(os.path.abspath(__file__))

def is_prime(m):
    if m < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if m % q == 0: return m == q
    d, s = m - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, m)
        if x in (1, m - 1): continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1: break
        else:
            return False
    return True

def primes_below(limit):
    m = limit - 1
    while m > 2:
        if is_prime(m): yield m
        m -= 1

def fib(k):
    a, b = 0, 1
    for _ in range(k): a, b = b, a + b
    return a

def crt(res):
    x, M = 0, 1
    for p, r in res:
        t = ((r - x) * pow(M, -1, p)) % p
        x += M * t; M *= p
    return x, M

def load_cache(path):
    cache = {}
    if os.path.exists(path):
        for line in open(path):
            f = line.split()
            if len(f) >= 4: cache[(int(f[0]), int(f[1]), int(f[2]))] = int(f[3])
    return cache

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('n', type=int)
    ap.add_argument('--rows', type=int, default=0, help='R>0: R x n rectangle instead of the square')
    ap.add_argument('--w', type=int, default=32)
    ap.add_argument('--workers', default='local')
    ap.add_argument('--part', default='0/1')
    ap.add_argument('--skip', type=int, default=0, help='skip the K largest moduli (independent re-check)')
    ap.add_argument('--moduli', default='', help='explicit comma-separated moduli (e.g. small ones for --w 8)')
    ap.add_argument('--credit-bits', type=int, default=0,
                    help='bits supplied by moduli run elsewhere (combine with make_bfile.py)')
    ap.add_argument('--extra', type=int, default=1)
    ap.add_argument('--hmax', type=int, default=0, help='use the strip bound with strips up to this height')
    ap.add_argument('--cache', default=os.path.join(HERE, 'residues.txt'))
    args = ap.parse_args()
    n, R = args.n, args.rows
    pmax = {32: 2**31, 16: 2**15, 8: 129}[args.w]
    bound = fib(n + 1) ** (R if R else n)          # F(n+1)^rows, with F(1)=F(2)=1
    if args.hmax:                                   # tighter: product of free-edge strips
        bound = min(bound, strip_bound.best_bound(n, args.hmax, R if R else n))
    if args.moduli:
        pr = [int(x) for x in args.moduli.split(',')]
        need = len(pr)
    else:
        pr, gen = [], primes_below(pmax)
        for _ in range(args.skip): next(gen)
        while prod(pr) * 2**args.credit_bits <= 2 * bound:
            pr.append(next(gen))
        need = len(pr)
        pr += [next(gen) for _ in range(args.extra)]
    cache = load_cache(args.cache)
    pi, pk = map(int, args.part.split('/'))
    todo = [p for i, p in enumerate(pr) if i % pk == pi and (n, R, p) not in cache]
    print(f'n={n} R={R}: {need}+{args.extra} moduli < 2^{pmax.bit_length()-1}, {len(todo)} to run', flush=True)

    hosts = args.workers.split('|')
    lock = threading.Lock()
    queue = list(todo)
    def worker(h):
        while True:
            with lock:
                if not queue: return
                p = queue.pop(0)
            pre = os.path.join(HERE, f'a086832_{args.w}') if h == 'local' else h
            t0 = time.time()
            out = subprocess.run(f'{pre} {n} {R} {p}', shell=True, capture_output=True, text=True)
            line = out.stdout.strip()
            if out.returncode or not line:
                print(f'[{h}] p={p} FAILED: {out.stderr.strip()}', flush=True)
                with lock: queue.append(p)
                return
            f = line.split()
            with lock:
                cache[(n, R, p)] = int(f[3])
                with open(args.cache, 'a') as fh: fh.write(line + '\n')
            print(f'[{h}] p={p} r={f[3]} {time.time()-t0:.1f}s', flush=True)
    ths = [threading.Thread(target=worker, args=(h,)) for h in hosts]
    for t in ths: t.start()
    for t in ths: t.join()

    if args.moduli or args.credit_bits:
        print('residues done; combine with the other machines\' residues using make_bfile.py')
        return
    res = [(p, cache[(n, R, p)]) for p in pr if (n, R, p) in cache]
    if len(res) < len(pr):
        sys.exit(f'{len(pr) - len(res)} residues missing (other parts?)')
    x, M = crt(res[:need])
    assert M > 2 * bound
    for p, r in res[need:]:
        if x % p != r:
            sys.exit(f'CONSISTENCY FAILURE at p={p}')
    print(f'a({n}) = {x}' if not R else f'T({R},{n}) = {x}')
    print(f'digits={len(str(x))}  log2={x.bit_length()}  bound_log2={bound.bit_length()}')

if __name__ == '__main__':
    main()
