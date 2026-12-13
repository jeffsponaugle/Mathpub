#!/usr/bin/env python3
"""Brute-force prime walk positions (same output format as verify_pos), for testing it.
Usage: brute_pos.py [-s START] N1 [N2 ...]"""
import sys
a = sys.argv[1:]
start = 1
if a[0] == "-s": start, a = int(a[1]), a[2:]
req = sorted(int(v) for v in a); N = req[-1]; want = set(req)
isp = bytearray([1]) * (N + 1); isp[0] = isp[1] = 0
for i in range(2, int(N ** 0.5) + 1):
    if isp[i]: isp[i * i::i] = bytearray(len(range(i * i, N + 1, i)))
D = [(0, 1), (1, 0), (0, -1), (-1, 0)]
x = y = h = np = 0
for n in range(start, N + 1):
    if isp[n]: h = (h + 1) % 4; np += 1
    x += n * D[h][0]; y += n * D[h][1]
    if n in want: print(f"after step {n}: ({x}, {y}) heading {h}, primes {np}")
