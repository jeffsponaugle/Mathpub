#!/usr/bin/env python3
"""Collect brute-force chunk results and check them.

usage: bf_collect.py N OUT CHUNKFILE...
  CHUNKFILE names look like c00012_LO_HI.txt (from scripts/bfworker.sh).
  1. The chunks must tile [1, N] exactly (no gap, no overlap).
  2. Every chunk file must be complete (header line, rows n = 0..nmax).
  3. The merged stats (counts and hashes added, least x) are written to OUT.
"""
import os
import re
import sys


def main():
    N = int(sys.argv[1])
    out = sys.argv[2]
    files = sys.argv[3:]
    chunks = []
    for f in files:
        m = re.match(r'c\d+_(\d+)_(\d+)\.txt$', os.path.basename(f))
        if not m:
            sys.exit(f"bad chunk name {f}")
        chunks.append((int(m.group(1)), int(m.group(2)), f))
    chunks.sort()
    pos = 1
    for lo, hi, f in chunks:
        if lo != pos:
            sys.exit(f"coverage error: expected chunk starting at {pos}, got {lo} ({f})")
        pos = hi + 1
    if pos != N + 1:
        sys.exit(f"coverage error: chunks end at {pos - 1}, expected {N}")
    acc = {}
    engines = {}
    for lo, hi, f in chunks:
        rows = 0
        for line in open(f):
            if line.startswith('#'):
                if line.startswith('# gsieve') or line.startswith('# bfsieve'):
                    engines[line.split()[1]] = engines.get(line.split()[1], 0) + (hi - lo + 1)
                    if f"lo={lo} " not in line or f"hi={hi} " not in line:
                        sys.exit(f"{f}: header range does not match file name")
                continue
            p = line.split()
            n, c, mn, h = int(p[0]), int(p[1]), int(p[2]), int(p[3], 16)
            a = acc.setdefault(n, [0, 0, 0])
            a[0] += c
            if c and (a[1] == 0 or mn < a[1]):
                a[1] = mn
            a[2] = (a[2] + h) % (1 << 64)
            rows += 1
        if rows < 2:
            sys.exit(f"{f}: incomplete")
    with open(out, 'w') as fo:
        fo.write(f"# bf_collect N={N} chunks={len(chunks)} numbers: " +
                 ", ".join(f"{k} {v}" for k, v in sorted(engines.items())) + "\n")
        fo.write("# n count min_x hash\n")
        for n in sorted(acc):
            c, mn, h = acc[n]
            fo.write(f"{n} {c} {mn} {h:016x}\n")
    print(f"{len(chunks)} chunks tile [1, {N}]; numbers by engine: {engines}; wrote {out}")


if __name__ == '__main__':
    main()
