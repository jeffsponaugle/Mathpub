#!/usr/bin/env python3
"""Merge per-n stats files from disjoint ranges ("n count min_x hash [flag]").

usage: merge_stats.py OUT IN1 IN2 ...   (counts and hashes add mod 2^64, min of min_x)
"""
import sys
out, ins = sys.argv[1], sys.argv[2:]
acc = {}
hdr = []
for path in ins:
    for line in open(path):
        if line.startswith('#'):
            hdr.append(f"# from {path}: {line[1:].strip()}")
            continue
        f = line.split()
        if not f:
            continue
        n, c, m, h = int(f[0]), int(f[1]), int(f[2]), int(f[3], 16)
        if n not in acc:
            acc[n] = [0, 0, 0]
        a = acc[n]
        a[0] += c
        if c and (a[1] == 0 or m < a[1]):
            a[1] = m
        a[2] = (a[2] + h) % (1 << 64)
with open(out, 'w') as fo:
    for l in hdr:
        if not l.endswith('n count min_x hash') and 'n count min_x hash' not in l:
            fo.write(l + '\n')
    fo.write('# n count min_x hash\n')
    for n in sorted(acc):
        c, m, h = acc[n]
        fo.write(f"{n} {c} {m} {h:016x}\n")
