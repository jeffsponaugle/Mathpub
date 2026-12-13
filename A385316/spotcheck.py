#!/usr/bin/env python3
"""Recompute random GPU production windows with the CPU engine and compare exactly.
usage: spotcheck.py NSAMPLE PARALLEL run1.win [run2.win ...]"""
import random, subprocess, sys, os
from concurrent.futures import ThreadPoolExecutor

def load(fn):
    out = {}
    for l in open(fn):
        if l.startswith("W "):
            left, right = l.split("|"); a = left.split()
            out[(int(a[2]), int(a[3]))] = (int(a[4]), list(map(int, a[5:])), list(map(int, right.split())))
    return out

def recs(fn, lo, hi):
    return sorted(l.strip() for l in open(fn) if l.strip() and lo <= int(l.split()[0]) < hi)

nsample, par = int(sys.argv[1]), int(sys.argv[2])
random.seed(20261105)
jobs = []
for fn in sys.argv[3:]:
    w = load(fn)
    size = max(k[1] - k[0] for k in w)          # the run's window width (2^41 or 2^42)
    full = [k for k in w if k[1] - k[0] == size and k[0] >= int(os.environ.get("SPOT_MINLO", "0"))]
    for k in random.sample(sorted(full), nsample):
        jobs.append((fn, k, w[k]))

def run(job):
    fn, (lo, hi), gpu = job
    wb = (hi - lo).bit_length() - 1
    pre = f"runs/spot/s_{lo}"
    for ext in (".win", ".rec"):
        if os.path.exists(pre + ext): os.remove(pre + ext)
    subprocess.run(["./p3s3", str(lo), str(hi), "-w", str(wb), "-b", str(wb - 32), "-t", "1", "-r", "4", "-o", pre],
                   check=True, capture_output=True)
    cpu = load(pre + ".win")[(lo, hi)]
    same = cpu == gpu and recs(pre + ".rec", lo, hi) == recs(fn[:-4] + ".rec", lo, hi)
    return f"{'MATCH   ' if same else 'MISMATCH'} {fn.split('/')[-1][:-4]} [{lo:.6e}, +2^{wb})  triples {gpu[0]}  c2..: {gpu[1]}"

with ThreadPoolExecutor(par) as ex:
    for r in ex.map(run, jobs):
        print(r, flush=True)
