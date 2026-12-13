#!/usr/bin/env python3
"""Compare two per-n stats files ("n count min_x hash [flag]").

usage: compare_stats.py A B [--nmin 1] [--nmax 1000] [--min-only]
Exit status 0 iff every n in range agrees (count, min_x, hash; or min_x only).
"""
import sys

def load(path):
    d = {}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        d[int(f[0])] = (int(f[1]), int(f[2]), f[3], f[4] if len(f) > 4 else '-')
    return d

def main():
    args = sys.argv[1:]
    nmin, nmax, min_only = 1, None, False
    pos = []
    i = 0
    while i < len(args):
        if args[i] == '--nmin': nmin = int(args[i + 1]); i += 2
        elif args[i] == '--nmax': nmax = int(args[i + 1]); i += 2
        elif args[i] == '--min-only': min_only = True; i += 1
        else: pos.append(args[i]); i += 1
    a, b = load(pos[0]), load(pos[1])
    if nmax is None:
        nmax = min(max(a), max(b))
    bad = 0
    tot = 0
    for n in range(nmin, nmax + 1):
        if n not in a or n not in b:
            print(f"n={n}: missing in {'A' if n not in a else 'B'}"); bad += 1; continue
        tot += 1
        ca, ma, ha, _ = a[n]
        cb, mb, hb, _ = b[n]
        if min_only:
            ok = ma == mb
        else:
            ok = (ca, ma, ha) == (cb, mb, hb)
        if not ok:
            bad += 1
            if bad <= 20:
                print(f"n={n}: A=(count {ca}, min {ma}, hash {ha})  B=(count {cb}, min {mb}, hash {hb})")
    sols = sum(a[n][0] for n in range(nmin, nmax + 1) if n in a)
    print(f"compared n={nmin}..{nmax}: {tot - bad}/{tot} agree ({'min only' if min_only else 'count+min+hash'}); "
          f"{sols} solutions in A")
    sys.exit(1 if bad else 0)

if __name__ == '__main__':
    main()
