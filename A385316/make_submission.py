#!/usr/bin/env python3
"""Build submission/ (b-files, tables) and submission.md from the run logs.

Re-run whenever the searches advance:  python3 make_submission.py [--fetch] [--new2 A.. --new3 A.. --new4 A..]
--fetch first copies the studio's and the M5's logs into runs/studio/ and runs/m5/.
Each run also reads the live OEIS entries (cached in oeis/live/) and marks every proposed change
as approved / update / outstanding / pending review.
"""
import glob
import os
import re
import subprocess
import sys
from datetime import date

ROOT = os.path.dirname(os.path.abspath(__file__))
os.chdir(ROOT)
STUDIO = "jeffsponauglejbs@10.1.10.6"
AUTHOR = "_Jeff Sponaugle_"
TODAY = date.today().strftime("%b %d %Y")

# window logs that tile [0, X) (non-overlapping), and their record files (all r >= 4)
MAIN_RUNS = ["runs/main", "runs/studio/s1", "runs/studio/s2", "runs/studio/s3", "runs/l2",
             "runs/g1", "runs/studio/g2", "runs/studio/g3", "runs/g3", "runs/g4", "runs/studio/g4",
             "runs/studio/gap",   # gap = the tail of l2 finished on the studio GPU (same 2^41 grid)
             "runs/m5/g3", "runs/studio/g3top",   # g3 continued on the M5 Pro; top part on the studio
             "runs/studio/g5", "runs/m5/g6",      # [1e19, 1.8e19): studio [1e19, X2), M5 [X2, 1.8e19)
             "runs/mathx/c1", "runs/mathx/c2",    # CUDA (gpu/p3cu.cu) from 1.8e19: mathx A5500 GPUs 0/1,
             "runs/atom1/c3", "runs/atom2/c4",    # DGX Sparks atom1/atom2 (see NOTES.md for the ranges)
             "runs/studio/w1", "runs/m5/w2",      # block 2 [3e19, 5e19): 128-bit Metal (gpu/p3gw) ...
             "runs/mathx/c5", "runs/mathx/c6", "runs/atom1/c7", "runs/atom2/c8",   # ... and CUDA
             "runs/mathx/c9", "runs/mathx/c10",   # block 3 [5e19, 1e20): mathx GPUs [5e19, 7e19) ...
             "runs/studio/w3", "runs/m5/w4", "runs/atom1/c11", "runs/atom2/c12"]   # ... the rest [7e19, 1e20)
CUDA_HOSTS = {"mathx": "jbs@10.1.30.41", "atom1": "jbs@10.1.30.36", "atom2": "jbs@10.1.30.37"}
PARTIAL = "runs/partial"


M5 = "jbs@10.1.1.212"


def fetch():
    os.makedirs("runs/studio", exist_ok=True)
    os.makedirs("runs/m5", exist_ok=True)
    subprocess.run(f"scp -q '{M5}:~/p3s/runs/[gw][0-9]*.win' '{M5}:~/p3s/runs/[gw][0-9]*.rec' runs/m5/", shell=True, check=False)
    subprocess.run(f"scp -q '{STUDIO}:~/p3s/runs/w[0-9]*.win' '{STUDIO}:~/p3s/runs/w[0-9]*.rec' runs/studio/", shell=True, check=False)
    subprocess.run(f"scp -q '{STUDIO}:~/p3s/runs/[sg][0-9]*.win' '{STUDIO}:~/p3s/runs/[sg][0-9]*.rec' "
                   f"'{STUDIO}:~/p3s/runs/gap.win' '{STUDIO}:~/p3s/runs/gap.rec' runs/studio/", shell=True, check=False)
    # CUDA runs (c*.win/.rec) and the pp searches on the mathx CPU (pp/runs/*.sum, *.list)
    for name, host in CUDA_HOSTS.items():
        os.makedirs(f"runs/{name}", exist_ok=True)
        subprocess.run(f"scp -q '{host}:~/p3s/runs/c[0-9]*.win' '{host}:~/p3s/runs/c[0-9]*.rec' runs/{name}/",
                       shell=True, check=False)
    os.makedirs("pp/runs", exist_ok=True)
    subprocess.run(f"scp -q '{CUDA_HOSTS['mathx']}:~/pp/runs/*.sum' '{CUDA_HOSTS['mathx']}:~/pp/runs/*.list' pp/runs/",
                   shell=True, check=False)
    # A374270(11) pieces done by ppcu on the atoms (pp/s11work.sh with S11_LOCAL=1: results in ~/pp/runs there)
    for name in ("atom1", "atom2"):
        subprocess.run(f"scp -q '{CUDA_HOSTS[name]}:~/pp/runs/s11_*.sum' '{CUDA_HOSTS[name]}:~/pp/runs/s11_*.list' pp/runs/",
                       shell=True, check=False, stderr=subprocess.DEVNULL)
    # cluster search (clus/queue.sh): every reported number re-counted exactly with clus/rcount
    os.makedirs("clus/runs", exist_ok=True)
    subprocess.run(f"scp -q '{STUDIO}:~/p3s/clus/verified_studio.txt' clus/runs/", shell=True, check=False)
    subprocess.run(f"scp -q '{M5}:~/p3s/clus/verified_m5.txt' clus/runs/", shell=True, check=False)


def load_windows(prefix):
    out = {}
    fn = prefix + ".win"
    if not os.path.exists(fn):
        return out
    for line in open(fn):
        if not line.startswith("W "):
            continue
        left, right = line.split("|")
        a = left.split()
        lo, hi, nt = int(a[2]), int(a[3]), int(a[4])
        cnt = list(map(int, a[5:]))
        mins = list(map(int, right.split()))
        out[(lo, hi)] = (nt, cnt, mins)
    return out


def coverage(wins):
    x = 0
    for lo, hi in sorted(wins):
        if lo > x:
            break
        x = max(x, hi)
    return x


def load_recs(prefix):
    out = {}
    fn = prefix + ".rec"
    if os.path.exists(fn):
        for line in open(fn):
            s, m = line.split()
            out[int(s)] = int(m)
    return out


def cum_counts(wins, N, partials):
    """Exact (#triples, {m: #values with exactly m reps}) below N."""
    nt_tot, hist = 0, {}
    straddle = None
    for (lo, hi), (nt, cnt, _) in wins.items():
        if hi <= N:
            nt_tot += nt
            for i, c in enumerate(cnt):
                hist[i + 2] = hist.get(i + 2, 0) + c
        elif lo < N:
            straddle = (lo, hi)
    if straddle:
        p = partials.get((straddle[0], N))
        if p is None:
            return None
        nt, cnt, _ = p
        nt_tot += nt
        for i, c in enumerate(cnt):
            hist[i + 2] = hist.get(i + 2, 0) + c
    hist[1] = nt_tot - sum(m * c for m, c in hist.items() if m >= 2)
    return nt_tot, hist


def data_field(terms, limit=260):
    s = ""
    for t in terms:
        nxt = (s + "," if s else "") + str(t)
        if len(nxt) > limit:
            break
        s = nxt
    return s, s.count(",") + 1 if s else 0


def oeis_lines(tag, anum, text, width=None):
    return "\n".join(f"%{tag} {anum} {l}" for l in text.split("\n"))


def bfile(path, terms, header):
    with open(path, "w") as f:
        for h in header:
            f.write(f"# {h}\n")
        for i, t in enumerate(terms, 1):
            f.write(f"{i} {t}\n")


def reps_of(values, par=8):
    """Representations via the independent verifier; cached in data/reps_cache.txt, run in parallel."""
    from concurrent.futures import ThreadPoolExecutor
    cache_fn = "data/reps_cache.txt"
    cache = {}
    if os.path.exists(cache_fn):
        for line in open(cache_fn):
            s_, c_, rest = (line.split(None, 2) + [""])[:3]
            cache[int(s_)] = (int(c_), sorted(re.findall(r"\{(\d+),(\d+),(\d+)\}", rest), key=lambda t: tuple(map(int, t))), line)
    todo = sorted(set(v for v in values if v not in cache))
    def one(v):
        # verify.c (two-pointer scan, u64) below 1e19; above it clus/rcount (cube roots mod t = q+r, 128-bit,
        # ~0.3 s instead of ~20-40 s per value), also independent of the search engines
        prog = "./verify" if v < 10 ** 19 else "./clus/rcount"
        r = subprocess.run([prog, str(v)], capture_output=True, text=True, check=True)
        assert int(r.stdout.split()[0]) == v, (prog, v, r.stdout[:80])
        return r.stdout
    if todo:
        with ThreadPoolExecutor(par) as ex:
            lines = list(ex.map(one, todo))
        with open(cache_fn, "a") as f:
            for line in lines:
                f.write(line)
                s_, c_, rest = (line.split(None, 2) + [""])[:3]
                cache[int(s_)] = (int(c_), sorted(re.findall(r"\{(\d+),(\d+),(\d+)\}", rest), key=lambda t: tuple(map(int, t))), line)
    return {v: cache[v][:2] for v in values}


def fmt_rep(ts):
    return " = ".join(f"{a}^3 + {b}^3 + {c}^3" for a, b, c in ts)


def sci(x):
    m, e = f"{x:.4e}".split("e")
    m = m.rstrip("0").rstrip(".")
    return f"10^{int(e)}" if m == "1" else f"{m}*10^{int(e)}"


def load_clusters():
    """Numbers found by the targeted cluster search (clus/clus.c), each re-counted exactly with clus/rcount:
    {n: (r, reps)} from clus/runs/verified*.txt (rcount output lines "n r {p,q,r} ...")."""
    out = {}
    for fn in sorted(glob.glob("clus/runs/verified*.txt")):
        for line in open(fn):
            a = line.split()
            if len(a) < 2 or not a[0].isdigit():
                continue
            reps = [tuple(map(int, t)) for t in re.findall(r"\{(\d+),(\d+),(\d+)\}", line)]
            if len(reps) != int(a[1]):
                raise SystemExit(f"{fn}: truncated line for {a[0]}")
            out[int(a[0])] = (int(a[1]), reps)
    return out


def fac_str(x):
    """Factorization by trial division (for the smooth numbers quoted in comments)."""
    out, p = [], 2
    while p * p <= x and p < 10 ** 6:
        e = 0
        while x % p == 0:
            x //= p
            e += 1
        if e:
            out.append(f"{p}^{e}" if e > 1 else str(p))
        p += 1 if p == 2 else 2
    if x > 1:
        out.append(str(x))
    return "*".join(out)




# ---------------------------------------------------------------------------
# Live OEIS state: published entries (fmt=text) and revision histories, so each
# proposed change can be marked approved / needs update / outstanding / pending.
OK, UPD, OUT, PEND, INFO = "✅ approved", "🔄 update", "⏳ outstanding", "🕓 pending review", "ℹ️"


def _get(url):
    r = subprocess.run(["curl", "-s", "--max-time", "30", url], capture_output=True, text=True)
    return r.stdout if r.returncode == 0 else ""


def oeis_entry(anum):
    """Published entry as {tag: [lines]}, plus 'terms', 'rev', 'date'; cached in oeis/live/."""
    os.makedirs("oeis/live", exist_ok=True)
    fn = f"oeis/live/{anum}.txt"
    txt = _get(f"https://oeis.org/search?q=id:{anum}&fmt=text")
    if f"%I {anum}" in txt:
        open(fn, "w").write(txt)
    elif os.path.exists(fn):
        txt = open(fn).read()
    else:
        return None
    e = {}
    for line in txt.splitlines():
        m = re.match(rf"%(\w) {anum} ?(.*)", line)
        if m:
            e.setdefault(m.group(1), []).append(m.group(2))
    e["terms"] = [int(x) for x in "".join(e.get("S", []) + e.get("T", []) + e.get("U", [])).split(",") if x.strip()]
    m = re.match(r"#(\d+) (\w+ \d+ \d+)", (e.get("I") or [""])[0])
    e["rev"], e["date"] = (int(m.group(1)), m.group(2)) if m else (0, "?")
    e["xrefs"] = set(re.findall(r"A\d{6}", " ".join(e.get("Y", []))))
    return e


def oeis_pending(anum, rev):
    """Newest revision in the history if it is newer than the published one: (number, status text)."""
    t = _get(f"https://oeis.org/history?seq={anum}")
    t = re.sub(r"<[^>]+>", " ", t)
    m = re.search(r"#(\d+) by ([^\n]+?) at ([^\n]+?\d{4})", t)
    if m and int(m.group(1)) > rev:
        st = re.search(r"STATUS\s+(\w+)\s+(\w+)", t[m.end():])
        return int(m.group(1)), f"#{m.group(1)} by {m.group(2).strip()}" + (f", status {st.group(2)}" if st else "")
    return None


def oeis_find(terms):
    """A-number of a published sequence starting with these terms, if any."""
    import json
    t = _get("https://oeis.org/search?q=" + ",".join(map(str, terms)) + "&fmt=json")
    try:
        for e in json.loads(t) or []:
            if e["data"].startswith(",".join(map(str, terms))):
                return "A%06d" % e["number"]
    except Exception:
        pass
    return None


def parse_bound(txt):
    """'3*10^18' / '2.18*10^17' -> int."""
    m = re.match(r"([\d.]+)\*10\^(\d+)", txt)
    if not m:
        return None
    mant, ex = m.group(1), int(m.group(2))
    digits = mant.replace(".", "")
    return int(digits) * 10 ** (ex - (len(mant.split(".")[1]) if "." in mant else 0))


def prog_text(k):
    return f"""(Python)
from sympy import primerange
from collections import Counter
def aupto(lim):
    ps = list(primerange(2, int(round(lim**(1/3))) + 2))
    c = Counter()
    for i, p in enumerate(ps):
        for j in range(i, len(ps)):
            s2 = p**3 + ps[j]**3
            if s2 + ps[j]**3 > lim: break
            for m in range(j, len(ps)):
                s = s2 + ps[m]**3
                if s > lim: break
                c[s] += 1
    return sorted(n for n, v in c.items() if v >= {k})
print(aupto({ {2: "10**7", 3: "10**9", 4: "10**11"}[k] }))"""


# ---------------------------------------------------------------------------
# Sums of s distinct e-th powers of primes (pp/pp.c; results in pp/runs/*.sum)

# (A-number, index n, s, e, exactly m ways)
PP_TARGETS = [("A374270", 8, 8, 8, 2), ("A374270", 9, 9, 9, 2), ("A374270", 10, 10, 10, 2), ("A374270", 11, 11, 11, 2),
              ("A374271", 6, 6, 6, 3),
              ("A374271", 7, 7, 7, 3), ("A374272", 5, 5, 5, 4), ("A349764", 5, 5, 5, 5),
              ("A374229", 4, 3, 4, 4)]


def pp_runs():
    """[(s, e, lo, hi, {m: (count, smallest)})] from pp/runs/*.sum."""
    out = []
    for fn in sorted(glob.glob("pp/runs/*.sum")):
        head = open(fn).readline()
        m = re.match(r"# pp S=(\d+) E=(\d+) range \[(\d+), (\d+)\)", head)
        if not m:
            continue
        stats = {}
        for line in open(fn):
            if not line.startswith("#") and len(line.split()) == 3:
                k, c, v = map(int, line.split())
                stats[k] = (c, v)
        out.append((int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4)), stats))
    return out


def pp_result(runs, s, e, m):
    """(smallest n with exactly m representations or None, searched bound X): runs tiling [0, X)."""
    X, best = 0, None
    for rs, re_, lo, hi, st in sorted((r for r in runs if r[0] == s and r[1] == e), key=lambda r: r[2]):
        if lo > X:
            break
        if m in st and (best is None or st[m][1] < best):
            best = st[m][1]
        X = max(X, hi)
    return (best if best is not None and best < X else None), X


# pp terms whose independent confirmation (ppcheck / ppcheck128 over [0, a(n)]) has not finished yet,
# e.g. {("A374270", 10): "ppcheck128 over [0, a(10)] is running on mathx (ETA ...)"}
PP_UNCONFIRMED = {}
PP_REPS_CACHE = "pp/runs/reps.txt"    # lines `s e n count rep rep ...` (rep = comma-separated primes), as pp/reps.py writes


def pp_reps(s, e, n):
    """All sets of s distinct primes whose e-th powers sum to n (meet in the middle), cached in PP_REPS_CACHE
    (large cases, e.g. s = 10, are computed on mathx with pp/reps.py; cached entries are re-verified here)."""
    isprime = lambda p: p > 1 and all(p % d for d in range(2, int(p ** .5) + 1))
    if os.path.exists(PP_REPS_CACHE):
        for line in open(PP_REPS_CACHE):
            f = line.split()
            if line.startswith("#") or len(f) < 4 or tuple(map(int, f[:3])) != (s, e, n):
                continue
            reps = sorted(tuple(map(int, r.split(","))) for r in f[4:])
            assert len(reps) == int(f[3]) and all(
                len(set(R)) == s and all(map(isprime, R)) and sum(p ** e for p in R) == n for R in reps), line
            return reps
    reps = _pp_reps(s, e, n)
    with open(PP_REPS_CACHE, "a") as fh:
        fh.write(f"{s} {e} {n} {len(reps)} " + " ".join(",".join(map(str, R)) for R in reps) + "\n")
    return reps


def _pp_reps(s, e, n):
    from itertools import combinations
    lim = int(round(n ** (1 / e))) + 2
    ps = [p for p in range(2, lim + 1) if all(p % d for d in range(2, int(p ** .5) + 1)) and p ** e < n]
    a = s // 2
    half = {}
    for A in combinations(ps, a):
        half.setdefault(sum(p ** e for p in A), []).append(A)
    reps = set()
    for B in combinations(ps, s - a):
        for A in half.get(n - sum(p ** e for p in B), []):
            if not A or max(A) < min(B):
                reps.add(A + B)
    return sorted(reps)


def main():
    if "--fetch" in sys.argv:
        fetch()
    # A-numbers of the three new sequences, once assigned: --new2 A4xxxxx --new3 ... --new4 ...
    NEW = {k: f"A_NEW{k}" for k in (2, 3, 4)}
    for k in (2, 3, 4):
        if f"--new{k}" in sys.argv:
            NEW[k] = sys.argv[sys.argv.index(f"--new{k}") + 1]
    have_new = all(not v.startswith("A_NEW") for v in NEW.values())
    RELATED = ("A374270", "A374271", "A374272", "A349764", "A374229")
    E = {a: oeis_entry(a) for a in ("A385316", "A401035", "A258865") + RELATED}
    PENDING = {a: oeis_pending(a, E[a]["rev"]) for a in ("A385316", "A401035", "A258865") if E[a]}
    wins = {}
    for p in MAIN_RUNS:
        wins.update(load_windows(p))
    X = coverage(wins)
    recs = {}
    for p in MAIN_RUNS:
        recs.update(load_recs(p))
    partials = {}
    for fn in glob.glob(f"{PARTIAL}/*.win"):
        partials.update(load_windows(fn[:-4]))
    # windows wholly inside [0, X)
    wins = {k: v for k, v in wins.items() if k[1] <= X}
    Xexact = X
    # statements use a round bound Xr <= X (3 significant digits), lists are cut at Xr
    e = len(str(X)) - 3
    Xr = (X // 10 ** e) * 10 ** e
    if Xr > 6 * 10 ** 18 and not any(hi == Xr for lo, hi in wins):
        # p3s3 (partial windows) stops at 6e18: use the largest window edge <= X with 3 significant digits
        # (e.g. 3e19 while block 2 [3e19, 5e19) is still running)
        Xr = max(hi for lo, hi in wins if hi % 10 ** (len(str(hi)) - 3) == 0)
    X = Xr
    nt_X, hist_X = (None, None)

    ge5 = sorted(s for s, m in recs.items() if m >= 5 and s < X)
    ge4 = sorted(s for s, m in recs.items() if m >= 4 and s < X)
    ge6 = sorted(s for s, m in recs.items() if m >= 6 and s < X)
    exact6 = sorted(s for s, m in recs.items() if m == 6 and s < X)
    ge3 = [int(l) for l in open("data/ge3_all_1e13.txt")]
    ge2 = [int(l) for l in open("data/ge2_all_1e10.txt")]

    os.makedirs("submission", exist_ok=True)
    Xs = sci(X)
    # exact counts below the round bound need a partial window; fall back to the window-aligned bound
    r = cum_counts(wins, X, partials)
    if r is None:
        straddle = [k for k in wins if k[0] < X < k[1]][0]
        print(f"computing partial window [{straddle[0]}, {X}) for the exact counts below {Xs}")
        subprocess.run(["./p3s3", str(straddle[0]), str(X), "-w", "44", "-b", "12", "-t", "8", "-r", "9",
                        "-o", f"{PARTIAL}/p_{X}"], check=True, capture_output=True)
        partials.update(load_windows(f"{PARTIAL}/p_{X}"))
        r = cum_counts(wins, X, partials)
    nt_X, hist_X = r
    # --- b-files and tables
    bfile("submission/b401035.txt", ge5,
          [f"A401035: all terms below {X} ({Xs}).",
           f"Exhaustive search, {AUTHOR.strip('_')}, {TODAY}."])
    rep5 = reps_of(ge5)
    with open("submission/a401035_reps.txt", "w") as f:
        f.write(f"# A401035: n, a(n), and its representations p^3+q^3+r^3 (p<=q<=r prime), all terms below {X}\n")
        for i, s in enumerate(ge5, 1):
            c, ts = rep5[s]
            if c != recs[s]:
                raise SystemExit(f"verify disagrees for {s}: {c} vs {recs[s]}")
            f.write(f"{i} {s} " + " ".join(f"[{a},{b},{c_}]" for a, b, c_ in ts) + "\n")
    n2, n3, n4 = min(10000, len(ge2)), min(10000, len(ge3)), min(10000, len(ge4))
    bfile("submission/b_ge2.txt", ge2[:n2], ["Numbers that are the sum of 3 cubes of primes in at least 2 ways.",
                                             f"n = 1..{n2}; exhaustive search below 10^10."])
    bfile("submission/b_ge3.txt", ge3[:n3], ["Numbers that are the sum of 3 cubes of primes in at least 3 ways.",
                                             f"n = 1..{n3}; exhaustive search below 10^13."])
    bfile("submission/b_ge4.txt", ge4[:n4], ["Numbers that are the sum of 3 cubes of primes in at least 4 ways.",
                                             f"n = 1..{n4}; exhaustive search below {X}."])
    # cumulative count table
    points = sorted({10 ** k for k in range(10, 20) if 10 ** k <= X} | {3166 * 10 ** 11, 3 * 10 ** 15, 3 * 10 ** 16,
                                                                          3 * 10 ** 17, 6 * 10 ** 17, 10 ** 18, 2 * 10 ** 18,
                                                                          3 * 10 ** 18, 6 * 10 ** 18, X, Xexact})
    points = [N for N in points if N <= Xexact]
    rows = []
    for N in points:
        r = cum_counts(wins, N, partials)
        if r:
            rows.append((N, r[0], r[1]))
    maxm = max(m for _, _, h in rows for m, c in h.items() if c)
    with open("submission/a385316_counts.txt", "w") as f:
        f.write("# Sums n = p^3 + q^3 + r^3 (p <= q <= r prime) below N:\n")
        f.write("# N, number of triples, and number of n < N with exactly m representations, m = 1.."
                f"{maxm}\n")
        f.write(f"# {'N':>20} {'triples':>16} " + " ".join(f"{'m=' + str(m):>14}" for m in range(1, maxm + 1)) + "\n")
        for N, nt, h in rows:
            f.write(f"  {N:>20} {nt:>16} " + " ".join(f"{h.get(m, 0):>14}" for m in range(1, maxm + 1)) + "\n")

    # --- DATA fields
    d401, k401 = data_field(ge5)
    d2, k2 = data_field(ge2)
    d3, k3 = data_field(ge3)
    d4, k4 = data_field(ge4)
    rep_small = reps_of([185527, 389033, 8627527, 999979163, 10588881419] + exact6[:1])
    all_distinct = all(int(a) < int(b) < int(c) for s in ge5 for a, b, c in rep5[s][1])
    WORD = {5: "five", 6: "six", 7: "seven", 8: "eight"}
    mult = {}
    for t in ge5:
        mult.setdefault(recs[t], []).append(t)
    if len(mult) == 1:
        m0 = next(iter(mult))
        mult_txt = f"every one has exactly {m0} representations"
        mult_cmt = f"Each has exactly {WORD.get(m0, m0)} representations"
    else:
        hi_terms = [(ge5.index(t) + 1, t, m) for m in sorted(mult) if m > 5 for t in mult[m]]
        mult_txt = ("all have exactly 5 representations except "
                    + ", ".join(f"a({i}) = {t} ({m})" for i, t, m in hi_terms))
        groups = []
        for m in sorted(mult):
            if m == 5:
                continue
            ts = [f"a({ge5.index(t) + 1}) = {t}" for t in mult[m]]
            groups.append((", ".join(ts[:-1]) + " and " + ts[-1] if len(ts) > 1 else ts[0])
                          + (", which have " if len(ts) > 1 else ", which has ") + WORD.get(m, str(m)))
        mult_cmt = "All have exactly five representations except " + "; ".join(groups)
    distinct_txt = ("all representations use three distinct primes" if all_distinct
                    else "some representations repeat a prime")
    distinct_cmt = ("; in every representation the three primes are distinct" if all_distinct else "")

    def ex(s):
        c, ts = rep_small[s]
        return f"{s} = " + fmt_rep(ts)

    counts_line = ", ".join(f"{hist_X.get(m, 0)}" for m in range(2, 6))
    a385316 = [24, 185527, 8627527, 999979163, 10588881419] + ([exact6[0]] if exact6 else [])
    nexta = len(a385316) + 1
    a385316_data = ",".join(map(str, a385316))
    ge5_new = [s for s in ge5 if s >= 3166 * 10 ** 11]

    # --- larger values from the targeted cluster search (clus/), above the exhaustive bound X
    CL = {n: v for n, v in load_clusters().items() if n >= X}
    cl_hi = sorted((n, r, reps) for n, (r, reps) in CL.items() if r >= 6)
    cl5 = sorted(n for n, (r, _) in CL.items() if r == 5)
    one_s = lambda reps: len({sum(map(int, t)) for t in reps}) == 1
    small_one_s = all(one_s(rep_small[a][1]) for a in a385316[1:])
    rep6 = reps_of(exact6)
    other6 = [t for t in exact6[1:] if one_s(rep6[t][1])]
    s6 = sum(map(int, rep_small[exact6[0]][1][0])) if exact6 else None
    sevens = [n for n, r, _ in cl_hi if r == nexta]

    def cl_item(n, r, reps, sym):
        ss = {sum(t) for t in reps}
        return f"{n} ({WORD.get(r, r)} representations" + (f", all with {sym} = {min(ss)})" if len(ss) == 1 else ")")

    def cl_items(sym):
        it = [cl_item(n, r, reps, sym) for n, r, reps in cl_hi]
        return " and ".join(it) if len(it) <= 2 else "; ".join(it[:-1]) + "; and " + it[-1]
    same_sum_cmt = larger_cmt = ""
    if cl_hi and exact6 and small_one_s:
        same_sum_cmt = (f"For 2 <= n <= {nexta - 1} all representations of a(n) have the same sum s = p+q+r"
                        + (", and so do those of " + ", ".join(map(str, other6)) if other6 else "") + ". "
                        "Since p^3+q^3+r^3 = s^3 - 3(p+q)(q+r)(r+p), representations of a number m with a common s "
                        "correspond to factorizations of (s^3-m)/3 into three factors with sum 2s, which are plentiful "
                        f"when (s^3-m)/3 is very smooth; e.g., for a(6), s = {s6} and (s^3-a(6))/3 = "
                        f"{fac_str((s6 ** 3 - exact6[0]) // 3)}. A search over such factorizations (not exhaustive "
                        f"above {Xs}) found " + cl_items("s") + "."
                        + (f" Hence a({nexta}) <= {min(sevens)}." if sevens else "") + f" - {AUTHOR}, {TODAY}")
    cl_status = ""
    if CL:
        cl_status = (f"* Targeted cluster search above {Xs} (`clus/`, not exhaustive): {len(cl5)} numbers with exactly 5 "
                     f"representations and {len(cl_hi)} with 6 or more"
                     + (" (" + ", ".join(f"{n}: {r}" for n, r, _ in cl_hi) + ")" if cl_hi else "")
                     + f" found so far, between {sci(min(CL))} and {sci(max(CL))}; each re-counted exactly with "
                     "`clus/rcount` (t = q+r and cube roots of n mod t).\n")
    if cl_hi:
        larger_cmt = ("Larger terms found by a search over representations with a common p+q+r (see A385316), "
                      f"which is not exhaustive above {Xs}, include "
                      + cl_items("p+q+r") + f". - {AUTHOR}, {TODAY}")

    LADDER = {1: "A258865", 2: NEW[2], 3: NEW[3], 4: NEW[4], 5: "A401035"}

    def ladder(this=None):
        parts = [("this sequence" if m == this else LADDER[m]) + f" (at least {m} way{'s' if m > 1 else ''})"
                 for m in range(1, 6)]
        return ("Numbers with at least m representations (each a subsequence of the one before): "
                + ", ".join(parts) + ".")

    def box(name, text, note=""):
        """One field of an OEIS form: bold field name (and a note), then the exact text in its own box."""
        return f"**{name}**" + (f" — {note}" if note else "") + f"\n```\n{text}\n```\n"

    def newseq(k, data, nb, bound, ex1, ex2, xr):
        exs = ex1 + ("\n" + ex2 if ex2 else "")
        links = (f"{AUTHOR.strip('_')}, Table of n, a(n) for n = 1..{nb}\n"
                 'Thomas Bloom, <a href="https://www.erdosproblems.com/979">Problem 979</a>, Erdős Problems.')
        return "\n".join([
            f"### Numbers that are the sum of 3 cubes of primes in at least {k} ways\n",
            box("NAME", f"Numbers that are the sum of 3 cubes of primes in at least {k} ways."),
            box("DATA", data),
            box("OFFSET", "1,1"),
            box("COMMENTS", "The primes need not be distinct; representations are counted as unordered triples p <= q <= r."),
            box("LINKS", links, f"the first line is the b-file: upload `submission/b_ge{k}.txt` (from an exhaustive "
                                f"search below {bound}) once the A-number is assigned"),
            box("EXAMPLE", exs),
            box("PROG", prog_text(k), "tested: reproduces the b-file terms below 10^9"),
            box("CROSSREFS", f"Cf. {xr}.\n{ladder(k)}"),
            box("KEYWORD", "nonn"),
            box("AUTHOR", f"{AUTHOR}, {TODAY}"),
        ])

    # ------------------------------------------------------------------ OEIS status of each item
    found_new = {k: oeis_find(t) for k, t in ((2, ge2[:4]), (3, ge3[:4]), (4, ge4[:4]))}
    for k in (2, 3, 4):
        if found_new[k] and NEW[k].startswith("A_NEW"):
            NEW[k] = found_new[k]
            LADDER[k] = found_new[k]
    have_new = all(not v.startswith("A_NEW") for v in NEW.values())
    ST = []          # (entry, item, status, note)

    def has(e, tag, pat):
        return any(re.search(pat, l) for l in e.get(tag, []))

    def revnote(a):
        return f"rev #{E[a]['rev']}, {E[a]['date']}"

    e3 = E["A385316"]
    if exact6:
        ST.append(("A385316", f"DATA: a(6) = {exact6[0]}", OK if exact6[0] in e3["terms"] else OUT, revnote("A385316")))
    bnds = [(int(m.group(1)), m.group(2), l) for l in e3.get("C", [])
            for m in [re.search(r"a\((\d+)\) > ([\d.]+\*10\^\d+|\d+)", l)] if m]
    cur = max(bnds) if bnds else None
    pub_bound_txt = f"a({cur[0]}) > {cur[1]}" if cur else "none"
    if cur and cur[0] == nexta and cur[1] == Xs:
        ST.append(("A385316", f"COMMENT: counts and bound a({nexta}) > {Xs}", OK, revnote("A385316")))
    elif cur and cur[0] == nexta:
        ST.append(("A385316", f"COMMENT: counts and bound a({nexta}) > ...", UPD,
                   f"published {pub_bound_txt}; the search now supports a({nexta}) > {Xs}"))
    else:
        ST.append(("A385316", f"COMMENT: counts and bound a({nexta}) > {Xs}", OUT, ""))
    superseded = [l for (k_, b_, l) in bnds if k_ < nexta]
    ST.append(("A385316", "COMMENT: delete superseded a(6) bounds", OUT if superseded else OK,
               f"{len(superseded)} line(s) still published" if superseded else ""))
    if same_sum_cmt:
        ST.append(("A385316", "COMMENT: same-sum structure; larger six-way numbers",
                   OK if all(has(e3, "C", str(n)) for n, _, _ in cl_hi) else OUT,
                   ", ".join(str(n) for n, _, _ in cl_hi) + " (cluster search, re-counted with clus/rcount)"))
    if exact6:
        ST.append(("A385316", "EXAMPLE: a(6) with its six representations",
                   OK if has(e3, "e", rf"a\(6\) = {exact6[0]}") else OUT, revnote("A385316") if has(e3, "e", r"a\(6\) =") else ""))
    ST.append(("A385316", "EXAMPLE: a(2), a(3), a(4) (optional)", OK if has(e3, "e", r"a\(2\) = 185527") else OUT, ""))
    ST.append(("A385316", "LINKS: table of counts (a385316.txt, optional)", OK if has(e3, "H", r"a385316\.txt") else OUT, ""))
    want3 = {"A025418", "A025419", "A030078", "A088919", "A124980", "A255018", "A349764", "A374270",
             "A374271", "A374272", "A401035", "A258865"} | {v for v in NEW.values() if not v.startswith("A_NEW")}
    miss3 = sorted(want3 - e3["xrefs"])
    ST.append(("A385316", "CROSSREFS", OK if not miss3 and have_new else OUT,
               ("add " + ", ".join(miss3) if miss3 else "") + ("" if have_new else "; then the three new sequences")))

    e5 = E["A401035"]
    ST.append(("A401035", f"DATA: first {k401} terms", OK if e5["terms"] == ge5[:k401] else UPD, revnote("A401035")))
    ST.append(("A401035", "COMMENT: primes need not be distinct", OK if has(e5, "C", "need not be distinct") else OUT,
               revnote("A401035")))
    m = re.search(r"a\(1\)-a\((\d+)\) are all the terms below ([\d.]+\*10\^\d+)", " ".join(e5.get("C", [])))
    pub_cmt = f"a(1)-a({m.group(1)}) below {m.group(2)}" if m else "none"
    ST.append(("A401035", "COMMENT: completeness statement",
               OK if m and (int(m.group(1)), m.group(2)) == (len(ge5), Xs) else (UPD if m else OUT),
               f"published {pub_cmt}; now a(1)-a({len(ge5)}) below {Xs}" if m else ""))
    if larger_cmt:
        ST.append(("A401035", "COMMENT: larger terms from the cluster search",
                   OK if all(has(e5, "C", str(n)) for n, _, _ in cl_hi) else OUT, ""))
    m = re.search(r"b401035\.txt\">Table of n, a\(n\) for n = 1\.\.(\d+)", " ".join(e5.get("H", [])))
    pub_b = int(m.group(1)) if m else 0
    ST.append(("A401035", "LINKS: b-file", OK if pub_b == len(ge5) else (UPD if pub_b else OUT),
               f"published n = 1..{pub_b}; now 1..{len(ge5)}" if pub_b != len(ge5) else revnote("A401035")))
    m = re.search(r"a401035\.txt\">The terms below ([\d.]+\*10\^\d+)", " ".join(e5.get("H", [])))
    pub_a = m.group(1) if m else None
    ST.append(("A401035", "LINKS: representations file (a401035.txt)", OK if pub_a == Xs else (UPD if pub_a else OUT),
               f"published: terms below {pub_a}; now below {Xs}" if pub_a and pub_a != Xs else ""))
    ST.append(("A401035", "EXAMPLE: a(1)", OK if has(e5, "e", r"a\(1\) = 10588881419") else OUT, revnote("A401035")))
    dup = len(e5.get("Y", [])) > 1
    ST.append(("A401035", "CROSSREFS: merge duplicate lines", OUT if dup else OK,
               "published: " + " / ".join(f"`{y}`" for y in e5.get("Y", [])) if dup else ""))
    miss5 = sorted(({"A030078", "A258865", "A385316"} | {v for v in NEW.values() if not v.startswith("A_NEW")}) - e5["xrefs"])
    ST.append(("A401035", "CROSSREFS: family line (new sequences)", OK if not miss5 and have_new else OUT,
               ("add " + ", ".join(miss5) + "; " if miss5 else "") + ("" if have_new else "needs the new A-numbers")))
    for k in (2, 3, 4):
        ST.append((f"new: at least {k} ways", "new sequence", OK if found_new[k] else OUT,
                   f"published as {found_new[k]}" if found_new[k] else "not found in OEIS (drafts are not searchable)"))
    e1 = E["A258865"]
    ST.append(("A258865", "CROSSREFS: family line", OK if have_new and all(v in e1["xrefs"] for v in NEW.values()) else OUT,
               "" if have_new else "needs the new A-numbers"))
    rel_miss = [a for a in RELATED if E[a] and "A385316" not in E[a]["xrefs"]]
    ST.append((", ".join(RELATED), "CROSSREFS: add A385316", OUT if rel_miss else OK,
               f"missing in {len(rel_miss)} of {len(RELATED)}" if rel_miss else ""))
    # new terms / bounds for the sums of n distinct n-th powers of primes
    PPR = pp_runs()
    pp_items = []    # (anum, n, s, e, m, value or None, bound)
    for anum, n, s, e, m in PP_TARGETS:
        v, Xb = pp_result(PPR, s, e, m)
        if Xb:
            pp_items.append((anum, n, s, e, m, v, Xb))
    for anum, n, s, e, m, v, Xb in pp_items:
        pub = E.get(anum)
        if v is not None:
            ST.append((anum, f"DATA: a({n})", OK if pub and v in pub["terms"] else OUT, f"a({n}) = {v}" +
                       (" (⚠ independent check still running)" if (anum, n) in PP_UNCONFIRMED else "")))
        else:
            ST.append((anum, f"COMMENT: a({n}) bound", OK if pub and has(pub, "C", rf"a\({n}\) >") else OUT,
                       f"optional: a({n}) > {sci(Xb)}"))
    for a, p in PENDING.items():
        if p:
            ST.append((a, "revision in progress", PEND, p[1]))

    status_table = "| entry | change | status | note |\n|---|---|---|---|\n" + "\n".join(
        f"| {a} | {item} | {st} | {note} |" for a, item, st, note in ST)
    st_of = {(a, item.split(":")[0]): st for a, item, st, note in ST}
    running = X < 10 ** 19
    nxt = []
    if any(st == UPD for a, it, st, n in ST):
        nxt.append(("When the running search reaches 10^19 (see NOTES.md), update in one edit each: "
                    if running else "Update ") + f"A385316's counts/bound comment, and A401035's completeness comment, "
                   "b-file and representations file (sections below show the text).")
    if superseded:
        nxt.append("A385316: delete the superseded a(6) bound comment(s) (shown below).")
    if dup:
        nxt.append("A401035: merge the two CROSSREFS lines into one (shown below).")
    if not all(found_new.values()):
        nxt.append("Submit the three new sequences (coordinate with Morfis Sallis); then rerun with "
                   "`--new2/--new3/--new4` to fill in the A-numbers.")
    nxt.append("After the new A-numbers exist: family cross-reference line in A385316, A401035, A258865; "
               "A385316 in the CROSSREFS of A374270, A374271, A374272, A349764, A374229.")
    if any(it.startswith(("COMMENT: same-sum", "COMMENT: larger")) and st == OUT for a, it, st, n_ in ST):
        nxt.append("A385316 and A401035: add the comments on representations with a common p+q+r and the larger "
                   "six-way number(s) from the cluster search (shown below).")
    pp_ns = {}
    for i in pp_items:
        if i[5] is not None and not (E.get(i[0]) and i[5] in E[i[0]]["terms"]):
            pp_ns.setdefault(i[0], []).append(i[1])
    pp_new = [f"{a} a({ns[0]})" if len(ns) == 1 else f"{a} a({ns[0]})-a({ns[-1]})" for a, ns in pp_ns.items()]
    if pp_new:
        nxt.append("New terms of the n-distinct-n-th-powers family: " + ", ".join(pp_new) +
                   " (DATA, EXAMPLE and EXTENSIONS lines in the section below).")
    nxt.append("Optional: A385316 table of counts (LINKS) and examples for a(2)-a(4).")
    next_steps = "\n".join(f"{i}. {t}" for i, t in enumerate(nxt, 1))

    def stx(entry, prefix):
        for a, item, st, note in ST:
            if a == entry and item.startswith(prefix):
                return st
        return ""

    pend_txt = {a: (f" — {PEND}: {p[1]}" if p else "") for a, p in PENDING.items()}
    cnt_cmt = [l for l in e3.get("C", []) if re.search(rf"a\({nexta}\) >", l)]
    sec_a385316 = f"""## A385316 — Smallest number that is the sum of 3 cubes of primes in exactly n different ways

Published: {revnote("A385316")}{pend_txt.get("A385316", "")}.

**DATA** — {stx("A385316", "DATA")}: `{a385316_data}`

**COMMENTS**

* {stx("A385316", "COMMENT: counts")}: published comment
  `{cnt_cmt[0] if cnt_cmt else "(none)"}`
""" + (f"""  When the search advances, replace its last two sentences by:
  ```
  Below {Xs} there are exactly {hist_X.get(5, 0)} numbers with 5 representations{", " + str(hist_X.get(6, 0)) + " with 6" if hist_X.get(6, 0) else ""} (A401035) and none with {nexta} or more. a({nexta}) > {Xs}, if it exists. - {AUTHOR}, {TODAY}
  ```
""" if stx("A385316", "COMMENT: counts") != OK else "") + f"""* {stx("A385316", "COMMENT: delete")}: {"delete these lines, superseded now that a(6) is known:" if superseded else "no superseded bounds left."}
""" + ("".join(f"  `{l}`\n" for l in superseded)) + (f"""* {stx("A385316", "COMMENT: same-sum")}: add (cluster search in `clus/`; each number re-counted exactly with `clus/rcount`; NOTES.md):
  ```
  {same_sum_cmt}
  ```
""" if same_sum_cmt else "") + f"""
**EXAMPLE**

* {stx("A385316", "EXAMPLE: a(6)")}: `a(6) = {ex(exact6[0]) if exact6 else ""}.`
* {stx("A385316", "EXAMPLE: a(2)")} (optional), before the a(5) example:
  ```
  a(2) = {ex(185527)}.
  a(3) = {ex(8627527)}.
  a(4) = {ex(999979163)}.
  ```

**LINKS** — {stx("A385316", "LINKS")} (optional): upload `submission/a385316_counts.txt` as
`{AUTHOR.strip('_')}, <a href="/A385316/a385316.txt">Number of n < N with exactly k representations, for N up to {Xs}</a>`

**CROSSREFS** — {stx("A385316", "CROSSREFS")}: currently `{" / ".join(e3.get("Y", []))}`; replace by:
```
Cf. A025418, A025419, A030078, A088919, A124980, A255018, A349764, A374270, A374271, A374272.
{ladder()}
```
"""

    cmp_cmt = [l for l in e5.get("C", []) if "are all the terms below" in l]
    sec_a401035 = f"""## A401035 — Numbers that are the sum of 3 cubes of primes in at least 5 ways

Published: {revnote("A401035")}{pend_txt.get("A401035", "")}. (Editors also removed keyword "more".)

**DATA** — {stx("A401035", "DATA")}: `{d401}`

**COMMENTS**

* {stx("A401035", "COMMENT: primes")}: "The primes need not be distinct; representations are counted as unordered triples p <= q <= r." (answers Sean A. Irvine's question)
* {stx("A401035", "COMMENT: completeness")}: published
  `{cmp_cmt[0] if cmp_cmt else "(none)"}`
""" + (f"""  When the search advances, replace the completeness sentences by:
  ```
  a(1)-a({len(ge5)}) are all the terms below {Xs}. {mult_cmt}{distinct_cmt}. - {AUTHOR}, {TODAY}
  ```
""" if stx("A401035", "COMMENT: completeness") != OK else "") + (f"""* {stx("A401035", "COMMENT: larger")}: add:
  ```
  {larger_cmt}
  ```
""" if larger_cmt else "") + f"""
**LINKS**

* {stx("A401035", "LINKS: b-file")}: `Table of n, a(n) for n = 1..{len(ge5)}` — upload `submission/b401035.txt` (published: n = 1..{pub_b})
* {stx("A401035", "LINKS: representations")}: `The terms below {Xs} with their representations` — upload `submission/a401035_reps.txt` as a401035.txt (published: below {pub_a})

**EXAMPLE** — {stx("A401035", "EXAMPLE")}: `a(1) = {ex(10588881419)}.`

**CROSSREFS** — {stx("A401035", "CROSSREFS: merge")} / {stx("A401035", "CROSSREFS: family")}: currently `{" / ".join(e5.get("Y", []))}`; replace by:
```
Cf. A030078, A385316.
{ladder(5)}
```
"""

    pp_lines = []
    for anum in dict.fromkeys(i[0] for i in pp_items):
        pub = E.get(anum) or {"terms": []}
        terms = pub["terms"]
        name = (pub.get("N") or [""])[0]
        pp_lines.append(f"**{anum}**: {name}\n")
        items = [i for i in pp_items if i[0] == anum]
        new = []    # (n, value, representations) of the terms not yet in the published DATA
        for _, n, s, e, m, v, Xb in items:
            if v is not None:
                reps = pp_reps(s, e, v)
                rs = " = ".join(" + ".join(f"{p}^{e}" for p in R) for R in reps)
                pp_lines.append(f"* a({n}) = {v}, {len(reps)} representations — {stx(anum, f'DATA: a({n})')}" +
                                (f" — ⚠ **not yet independently confirmed**: {PP_UNCONFIRMED[(anum, n)]}; "
                                 "submit only after it confirms" if (anum, n) in PP_UNCONFIRMED else ""))
                if v not in terms:
                    new.append((n, v, rs))
        if new:
            new.sort()
            ns = [n for n, _, _ in new]
            span = f"a({ns[0]})" if len(ns) == 1 else f"a({ns[0]})-a({ns[-1]})"
            if ns != list(range(len(terms) + 1, len(terms) + 1 + len(ns))):
                pp_lines.append(f"  (published DATA has {len(terms)} terms and the new ones are "
                                + ", ".join(f"a({n})" for n in ns) + "; check the offset and any gap first)")
            st = stx(anum, f"DATA: a({ns[0]})")
            pp_lines.append(f"\nOne edit adds {span}; the fields to change:\n")
            pp_lines.append(box("DATA", ",".join(map(str, terms + [v for _, v, _ in new])), f"{st}: replace by"))
            pp_lines.append(box("EXAMPLE", "\n".join(f"a({n}) = {v} = {rs}." for n, v, rs in new), f"{st}: add"))
            pp_lines.append(box("EXTENSIONS", f"{span} from {AUTHOR}, {TODAY}", f"{st}: add"))
        for _, n, s, e, m, v, Xb in items:
            if v is None:
                pp_lines.append(box("COMMENTS", f"a({n}) > {sci(Xb)}. - {AUTHOR}, {TODAY}",
                                    f"{stx(anum, f'COMMENT: a({n})')} (optional): add"))
        pp_lines.append("")
    pp_section = "\n".join(pp_lines)

    md = f"""# OEIS submission notes — sums of three prime cubes

Generated by `make_submission.py` on {TODAY}. Re-run it after the searches advance; every
bound and list below is recomputed from the run logs.

Notation: r(n) = number of unordered representations n = p^3 + q^3 + r^3 with primes
p <= q <= r (repetition allowed), as in A385316 and A401035.

## OEIS status (checked {TODAY} against the live entries)

{status_table}

### Next submissions

{next_steps}

## Submission order for the new sequences

The family of "at least m ways" sequences is A258865 (m = 1, existing), three new sequences
(m = 2, 3, 4) and A401035 (m = 5); A385316 gives the smallest n with exactly m ways.
{"The new sequences are " + NEW[2] + ", " + NEW[3] + ", " + NEW[4] + "; all cross-references below are complete." if have_new else """Cross-references between the entries need the A-numbers of the new sequences, which are only
assigned when they are submitted. Until then they appear below as the placeholders
**A_NEW2, A_NEW3, A_NEW4**:

1. Submit the three new sequences (section "New sequences"); each gets an A-number.
2. Re-run `python3 make_submission.py --new2 A4xxxxx --new3 A4xxxxx --new4 A4xxxxx` with those
   A-numbers; every placeholder in this file is then replaced.
3. Submit the CROSSREFS edits to A385316, A401035 and A258865 (and fill in the cross-references
   between the three new entries in their drafts)."""}

## Status of the search

* **Exhaustive search complete for all n < {X} (= {Xs}).**{" Searches up to 10^19 are still running (see NOTES.md)." if running else ""}
* {nt_X} triples (p <= q <= r) with p^3 + q^3 + r^3 < {Xs}.
* Values below {Xs} with exactly 2, 3, 4, 5 representations: {counts_line}.
* {"**a(6) = " + str(exact6[0]) + "**" if exact6 else "**No n < " + Xs + " has r(n) >= 6.**"}  (values with r >= 6 below the bound: {len(ge6)})
* A401035: {len(ge5)} terms below {Xs} ({len(ge5_new)} new beyond the 9 terms published before Nov 2026);
  {mult_txt}; {distinct_txt}.
* Every reported r >= 5 value was re-checked with an independent program (`verify.c`,
  two-pointer search over p <= q with exact cube match; above 10^19 `clus/rcount`, 128-bit, which
  solves p^3 = n (mod q+r) for every t = q+r).
{cl_status}
Method, validation and performance: see `NOTES.md`. In short: windowed exhaustive enumeration
of all triples, in two independent implementations (multi-threaded C/NEON on the CPU, Metal on
the GPU) that were cross-checked window by window on overlapping ranges. Validation: the program
reproduces exactly the count 39,151,313,376 of triples below 3.166*10^14 reported by
Alper Ferudun in the A401035 discussion, and the 9 originally published terms of A401035; it agrees
with a brute-force sort-and-count program on every value with r >= 3 below 10^12 and on every value
with r >= 2 below 10^10.

Bounds currently published: A385316 `{pub_bound_txt}`; A401035 completeness comment `{pub_cmt}`, b-file n = 1..{pub_b}.

Attribution: the drafts below sign as {AUTHOR}.

---

{sec_a385316}
---

{sec_a401035}
---

## New sequences: at least 2, 3, 4 ways

Status: {stx("new: at least 2 ways", "new")} / {stx("new: at least 3 ways", "new")} / {stx("new: at least 4 ways", "new")} (2 / 3 / 4 ways).
These companion sequences were requested by Andrew Howroyd and offered by Morfis Sallis in the
discussion of A401035 (Oct 16 2026); in the Nov 05 discussion of A401035 you noted you would
coordinate with Morfis. Their initial terms are not found by OEIS search as of {TODAY}.
Fields are laid out as in the OEIS web submission form; upload the b-files after the A-numbers
are assigned.

{newseq(2, d2, n2, "10^10", ex(185527) + ".", ex(389033) + "; here a prime is repeated.", "A030078, A180099, A374270, A385316")}
{newseq(3, d3, n3, "10^13", ex(8627527) + ".", None, "A030078, A349764, A374229, A374271, A385316")}
{newseq(4, d4, n4, Xs, ex(999979163) + ".", None, "A030078, A374272, A385316")}
---

## Sums of n distinct n-th powers of primes: new terms and bounds

Separate exhaustive search (`pp/pp.c`; `pp/pp2.c` for s = 11, the same method with unbounded windows;
results in `pp/runs/`): every set of s distinct primes with
e-th power sum below the bound is enumerated (split into its s/2 smallest and remaining primes, the
first half pre-sorted by sum), and all sums are counted exactly, in 128-bit arithmetic. It reproduces
every known term of A374270, A374271, A374272, A349764 and A374229, and agrees exactly with a brute
force on 9 ranges, including sums above 2^64. For each new term, an independent plain enumeration
and sort of all sets up to the term (`pp/ppcheck.c`; `pp/ppcheck128.c` above 2^64) confirms that no
smaller number has that many representations. Bounds are for exhaustive searches from 0.

{pp_section}
## Related entries (small additions) — {stx(", ".join(RELATED), "CROSSREFS")} / A258865 {stx("A258865", "CROSSREFS")}

* **A374270, A374271, A374272, A349764, A374229** (n distinct n-th powers of primes): the n = 3
  terms coincide with A385316(2..4); suggest adding A385316 to their CROSSREFS. (New terms from
  the separate search are in the section above.)
* **A258865** (Numbers that are a sum of the cubes of three primes) is the m = 1 member of the
  family. Its CROSSREFS are currently `Cf. A138854, A114923.` and `Cf. A030078, A258262 (subsequence).`;
  suggest adding the line
  `{ladder(1)}`
* **A180099** already has a 10000-term b-file; nothing to add.
* The distinct-primes analog of A385316 (smallest sum of three distinct prime cubes in exactly n
  ways) is 160, 185527, 8627527, 999979163, 10588881419, ... : it differs from A385316 only in
  a(1) as far as known, so a separate entry is probably not worthwhile.

## Files

| file | contents |
|---|---|
| submission/b401035.txt | A401035, all {len(ge5)} terms below {Xs} |
| submission/a401035_reps.txt | the same terms with all their representations |
| submission/b_ge2.txt | at least 2 ways, n = 1..{n2} |
| submission/b_ge3.txt | at least 3 ways, n = 1..{n3} |
| submission/b_ge4.txt | at least 4 ways, n = 1..{n4} |
| submission/a385316_counts.txt | number of n < N with exactly m representations, N up to {Xs} |
"""
    open("submission.md", "w").write(md)
    print(f"coverage X = {X} ({Xs}); A401035 terms: {len(ge5)}; >=4: {len(ge4)}; r>=6: {len(ge6)}")
    print(f"DATA A401035 {k401} terms/{len(d401)} chars; >=2 {k2}; >=3 {k3}; >=4 {k4}")


if __name__ == "__main__":
    main()
