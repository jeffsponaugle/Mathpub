#!/usr/bin/env python3
"""Validation suite for uk (profile-DP solver) against every independent
source available:

  * OEIS A003192 example table  (open paths,  m x n, 3 <= m <= n <= 9;  Knuth, ZDDs)
  * OEIS A157416 example table  (closed tours, m x n, 3 <= m <= n <= 10; Knuth, ZDDs)
  * Derek Kisman's M x N results (open for M <= 9, closed for M <= 10), as
    published on Tanya Khovanova's blog, 18 July 2023.  Kisman counts squares
    visited for open tours, i.e. moves + 1.
  * brute.cpp: plain DFS with a geometric intersection test (small boards)
  * internal consistency: exhaustive DP (-full) vs pruned search, the two
    independent bound computations (default meet-in-the-middle vs -slow
    forward/backward DP; their tables are compared entry by entry with -cmp),
    mirror symmetry on/off, board transposition (the DP treats rows and columns
    very differently), and -T yes/no decisions on both sides of the optimum;
    also the two row steps (split / -nosplit; their layers are compared file by
    file), the one-pass mode (-low) and the low-memory mode (-lowmem).

Every optimal path the solver prints is re-checked by verify_path.py.

usage: validate.py [quick|std|long]      (UK=./uk14 validate.py ... tests another build)
"""
import os, shutil, subprocess, sys, re, tempfile, time

UK = os.environ.get("UK", "./uk")

LEVEL = sys.argv[1] if len(sys.argv) > 1 else "std"
fails = []
nchecks = 0


def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True).stdout


def uk(cols, rows, kind, *opts):
    """returns (value, raw stdout)"""
    out = run([UK, str(cols), str(rows), kind, "-q"] + list(opts))
    m = re.search(r"max = (-?\d+)", out)
    return (int(m.group(1)) if m else None), out


def check(desc, got, want):
    global nchecks
    nchecks += 1
    if got != want:
        fails.append((desc, got, want))
        print("  MISMATCH %s: got %s, expected %s" % (desc, got, want), flush=True)


def check_witness(desc, out):
    global nchecks
    nchecks += 1
    w = [l for l in out.splitlines() if l.startswith("WITNESS")]
    if not w:
        fails.append((desc, "no witness", "witness"))
        print("  MISSING WITNESS %s" % desc, flush=True)
        return
    r = subprocess.run([sys.executable, "verify_path.py"], input=w[0] + "\n", capture_output=True, text=True)
    if r.returncode != 0:
        fails.append((desc, r.stdout.strip(), "valid witness"))
        print("  BAD WITNESS %s: %s" % (desc, r.stdout.strip()), flush=True)


# ---------------------------------------------------------------- reference data
OPEN_OEIS = {  # A003192 example table: m -> values for n = m..9
    3: [2, 4, 5, 6, 8, 9, 10], 4: [5, 7, 9, 11, 13, 15], 5: [10, 14, 16, 19, 22],
    6: [17, 21, 25, 29], 7: [24, 30, 35], 8: [35, 42], 9: [47]}
CLOSED_OEIS = {  # A157416 example table: m -> values for n = m..10
    3: [0, 0, 4, 6, 6, 6, 6, 10], 4: [4, 6, 8, 10, 12, 14, 16], 5: [8, 12, 14, 18, 20, 22],
    6: [12, 18, 22, 24, 28], 7: [24, 26, 32, 36], 8: [32, 36, 42], 9: [42, 50], 10: [54]}
# Kisman, open tours, SQUARES visited, N = 1, 2, 3, ...   (-1 = impossible)
K_OPEN = {
    2: [-1, -1, 2, 2, 3, 3, 4, 4, 5, 5],
    3: [-1, 2, 3, 5, 6, 7, 9, 10, 11, 12, 13],
    4: [-1, 2, 5, 6, 8, 10, 12, 14, 16, 18],
    5: [-1, 3, 6, 8, 11, 15, 17, 20, 23, 26, 29, 32, 35, 38, 41, 44, 46, 50, 53, 56, 59, 62, 64],
    6: [-1, 3, 7, 10, 15, 18, 22, 26, 30, 33, 36, 40, 44, 48],
    7: [-1, 4, 9, 12, 17, 22, 25, 31, 36, 40, 45, 50, 55],
    8: [-1, 4, 10, 14, 20, 26, 31, 36, 43, 48, 54, 60, 64, 70, 76],
    9: [-1, 5, 11, 16, 23, 30, 36, 43, 48, 56, 62, 68, 75, 82, 88, 94, 103, 109, 115]}
# Kisman, closed tours, MOVES, N = 1, 2, 3, ...
K_CLOSED = {
    3: [-1, -1, -1, -1, 4, 6, 6, 6, 6, 10, 10, 10, 10, 14, 14, 14, 14],
    4: [-1, -1, -1, 4, 6, 8, 10, 12, 14, 16],
    5: [-1, -1, 4, 6, 8, 12, 14, 18, 20, 22, 24, 28, 30, 34, 34, 38, 40, 44, 46, 48, 50, 54, 56, 60],
    6: [-1, -1, 6, 8, 12, 12, 18, 22, 24, 28, 32, 36, 38, 42, 46],
    7: [-1, -1, 6, 10, 14, 18, 24, 26, 32, 36, 42, 44, 48, 54, 58, 62, 66, 72],
    8: [-1, -1, 6, 12, 18, 22, 26, 32, 36, 42, 46, 52, 58, 64, 70, 76, 80, 88, 92],
    9: [-1, -1, 6, 14, 20, 24, 32, 36, 42, 50, 56, 60, 68, 74, 80, 86, 94, 98, 106],
    10: [-1, -1, 10, 16, 22, 28, 36, 42, 50, 54, 64, 70, 78, 84, 92, 100, 106, 114]}

t00 = time.time()

# ---------------------------------------------------------------- 1. brute force
print("[1] brute force (geometric DFS) vs DP, small boards", flush=True)
bmax = {"quick": 5, "std": 6, "long": 6}[LEVEL]
for m in range(1, bmax + 1):
    for n in range(1, bmax + 1):
        if m * n > 36 or (LEVEL != "long" and m * n > 30 and m != n):
            continue
        out = run(["./brute", str(m), str(n)])
        mm = re.search(r"open = (\d+) closed = (\d+)", out)
        bo, bc = int(mm.group(1)), int(mm.group(2))
        check("brute open %dx%d" % (m, n), uk(m, n, "open")[0], bo)
        check("brute closed %dx%d" % (m, n), uk(m, n, "closed")[0], bc)
        check("brute open %dx%d (-full)" % (m, n), uk(m, n, "open", "-full")[0], bo)
        check("brute closed %dx%d (-full)" % (m, n), uk(m, n, "closed", "-full")[0], bc)
print("    done, %d checks so far, %.0fs" % (nchecks, time.time() - t00), flush=True)

# ---------------------------------------------------------------- 2. OEIS tables
print("[2] OEIS example tables (Knuth), both orientations, with witnesses", flush=True)
lim = {"quick": 7, "std": 9, "long": 9}[LEVEL]
for m, vals in OPEN_OEIS.items():
    for i, v in enumerate(vals):
        n = m + i
        if n > lim:
            continue
        for (c, r) in {(m, n), (n, m)}:
            got, out = uk(c, r, "open", "-w")
            check("OEIS open %dx%d (cols=%d)" % (m, n, c), got, v)
            check_witness("OEIS open %dx%d (cols=%d)" % (m, n, c), out)
for m, vals in CLOSED_OEIS.items():
    for i, v in enumerate(vals):
        n = m + i
        if n > lim:
            continue
        for (c, r) in {(m, n), (n, m)}:
            got, out = uk(c, r, "closed", "-w")
            check("OEIS closed %dx%d (cols=%d)" % (m, n, c), got, v)
            if v > 0:
                check_witness("OEIS closed %dx%d (cols=%d)" % (m, n, c), out)
print("    done, %d checks so far, %.0fs" % (nchecks, time.time() - t00), flush=True)

# ---------------------------------------------------------------- 3. internal consistency
print("[3] exhaustive (-full) vs pruned (fast and -slow bounds), symmetry on/off, -T decisions, bound tables", flush=True)
fl = {"quick": 6, "std": 8, "long": 9}[LEVEL]
for m in range(1, fl + 1):
    for n in range(1, fl + 1):
        for kind in ("open", "closed"):
            a = uk(m, n, kind)[0]
            if m <= 8 and n <= 8:
                check("full %s %dx%d" % (kind, m, n), uk(m, n, kind, "-full")[0], a)
            check("slow %s %dx%d" % (kind, m, n), uk(m, n, kind, "-slow")[0], a)
            if m <= 7 and n <= 7:
                check("nosym %s %dx%d" % (kind, m, n), uk(m, n, kind, "-nosym")[0], a)
                check("nosym slow %s %dx%d" % (kind, m, n), uk(m, n, kind, "-nosym", "-slow")[0], a)
                check("nosym full %s %dx%d" % (kind, m, n), uk(m, n, kind, "-full", "-nosym")[0], a)
            check("transpose %s %dx%d" % (kind, m, n), uk(n, m, kind)[0], a)
            if a > 0:
                for extra in ([], ["-slow"]):
                    o1 = run([UK, str(m), str(n), kind, "-q", "-T", str(a)] + extra)
                    o2 = run([UK, str(m), str(n), kind, "-q", "-T", str(a + 1)] + extra)
                    check("-T opt %s %dx%d %s" % (kind, m, n, extra), ("found %d " % a) in o1, True)
                    check("-T opt+1 %s %dx%d %s" % (kind, m, n, extra), "NO solution" in o2, True)
                # the two independent ways of computing the pruning bounds must give identical tables
                for t in sorted({a + 2, a + 1, a, a - 1, a - 3, max(1, a - 6)}):
                    if t >= 1:
                        o = run([UK, str(m), str(n), kind, "-q", "-T", str(t), "-cmp"])
                        check("-cmp T=%d %s %dx%d" % (t, kind, m, n), "identical" in o, True)
                if m <= 6 and n <= 6:
                    o = run([UK, str(m), str(n), kind, "-q", "-T", str(a), "-cmp", "-nosym"])
                    check("-cmp nosym %s %dx%d" % (kind, m, n), "identical" in o, True)
            # the older row step, and the one-pass mode for a given lower bound
            check("nosplit %s %dx%d" % (kind, m, n), uk(m, n, kind, "-nosplit")[0], a)
            if a > 0:
                for low in sorted({a, max(1, a - 2)}):
                    check("-low %d %s %dx%d" % (low, kind, m, n), uk(m, n, kind, "-low", str(low))[0], a)
                o = run([UK, str(m), str(n), kind, "-q", "-low", str(a + 1)])
                check("-low opt+1 %s %dx%d" % (kind, m, n), "NO solution" in o, True)
# layers on disk: split step vs plain step (file by file), low-memory mode, reuse of the cache
for (m, n) in [(5, 9), (6, 11), (7, 10), (8, 9), (8, 12), (9, 9)] + ([(9, 12), (10, 10)] if LEVEL != "quick" else []):
    for kind in ("open", "closed"):
        a = uk(m, n, kind)[0]
        da, db, dc = (tempfile.mkdtemp(prefix="ukval") for _ in range(3))
        try:
            check("cache plain %s %dx%d" % (kind, m, n), uk(m, n, kind, "-nosplit", "-cache", da)[0], a)
            check("cache split %s %dx%d" % (kind, m, n), uk(m, n, kind, "-cache", db)[0], a)
            check("cache reuse %s %dx%d" % (kind, m, n), uk(m, n, kind, "-cache", db)[0], a)
            check("lowmem %s %dx%d" % (kind, m, n), uk(m, n, kind, "-lowmem", "-cache", dc)[0], a)
            check("lowmem reuse %s %dx%d" % (kind, m, n), uk(m, n, kind, "-lowmem", "-cache", dc, "-low", str(max(1, a - 1)))[0], a)
            for other in (db, dc):
                r = subprocess.run([sys.executable, "cmpcache.py", da, other], capture_output=True, text=True)
                check("layers identical %s %dx%d" % (kind, m, n), r.returncode == 0 and "identical" in r.stdout, True)
        finally:
            for d in (da, db, dc):
                shutil.rmtree(d, ignore_errors=True)
print("    done, %d checks so far, %.0fs" % (nchecks, time.time() - t00), flush=True)

# ---------------------------------------------------------------- 4. Kisman's long boards
print("[4] Kisman's M x N values (cols = M)", flush=True)
kw = {"quick": 7, "std": 9, "long": 9}[LEVEL]
kn = {"quick": 10, "std": 14, "long": 99}[LEVEL]
for M, seq in K_OPEN.items():
    if M > kw:
        continue
    for i, sq in enumerate(seq):
        n = i + 1
        if n > kn:
            continue
        want = max(sq - 1, 0)
        got, out = uk(M, n, "open", "-w")
        check("Kisman open %dx%d" % (M, n), got, want)
        if want > 0:
            check_witness("Kisman open %dx%d" % (M, n), out)
for M, seq in K_CLOSED.items():
    if M > kw:
        continue
    for i, mv in enumerate(seq):
        n = i + 1
        if n > kn:
            continue
        want = max(mv, 0)
        got, out = uk(M, n, "closed", "-w")
        check("Kisman closed %dx%d" % (M, n), got, want)
        if want > 0:
            check_witness("Kisman closed %dx%d" % (M, n), out)
print("    done, %d checks so far, %.0fs" % (nchecks, time.time() - t00), flush=True)

# ---------------------------------------------------------------- 5. long boards the other way round
print("[5] Kisman's values with the long side as DP width (cols = N <= 9, rows = M)", flush=True)
for M, seq in K_OPEN.items():
    for i, sq in enumerate(seq):
        n = i + 1
        if n > kw or n <= M:      # n <= M already covered in [4] by symmetry of the table
            continue
        check("Kisman open %dx%d transposed" % (M, n), uk(n, M, "open")[0], max(sq - 1, 0))
for M, seq in K_CLOSED.items():
    for i, mv in enumerate(seq):
        n = i + 1
        if n > kw or n <= M or M > 9:
            continue
        check("Kisman closed %dx%d transposed" % (M, n), uk(n, M, "closed")[0], max(mv, 0))
print("    done, %d checks so far, %.0fs" % (nchecks, time.time() - t00), flush=True)

print()
if fails:
    print("FAILED: %d of %d checks" % (len(fails), nchecks))
    for f in fails:
        print("   ", f)
    sys.exit(1)
print("ALL %d CHECKS PASSED  (%s level, %.0fs)" % (nchecks, LEVEL, time.time() - t00))
