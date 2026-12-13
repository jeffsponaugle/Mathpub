#!/usr/bin/env python3
"""Confirm the prime count of every unit of a gilbreath log with primecount.

    gpu/confirm_counts.py LOG [LOG ...] [--only-gpu] [--threads N]

For a unit [lo,hi) the log says how many primes it found; primecount computes
pi(hi-1) - pi(lo-1) by a combinatorial method that shares nothing with a sieve (neither
primesieve nor CUDASieve).  One primecount call per unit boundary (about 0.2 s at 3e15 and
0.4 s at 1e16 on eight cores).  --only-gpu takes only the units computed through the GPU path
(marked via=gpu).  Exit status 0 only if every count is confirmed.
"""
import subprocess
import sys


def main():
    args = sys.argv[1:]
    only_gpu = "--only-gpu" in args
    threads = None
    if "--threads" in args:
        threads = args[args.index("--threads") + 1]
        del args[args.index("--threads"):args.index("--threads") + 2]
    paths = [a for a in args if not a.startswith("--")]
    if not paths:
        sys.exit(__doc__)
    cache = {}

    def pi(x):
        if x < 2:
            return 0
        if x not in cache:
            cmd = ["primecount", str(x)] + (["-t", threads] if threads else [])
            cache[x] = int(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.split()[0])
        return cache[x]

    ok = bad = 0
    total = 0
    for path in paths:
        for line in open(path):
            if not line.startswith("U "):
                continue
            kv = dict(tok.split("=", 1) for tok in line.split()[1:] if "=" in tok)
            if only_gpu and kv.get("via") != "gpu":
                continue
            lo, hi, primes = int(kv["lo"]), int(kv["hi"]), int(kv["primes"])
            want = pi(hi - 1) - pi(lo - 1)
            if want == primes:
                ok += 1
                total += primes
            else:
                bad += 1
                print(f"WRONG COUNT in {path}: unit [{lo},{hi}) has primes={primes}, primecount says {want}")
    print(f"{ok} units confirmed by primecount ({total} primes, {len(cache)} values of pi), {bad} wrong")
    sys.exit(0 if bad == 0 and ok > 0 else 1)


if __name__ == "__main__":
    main()
