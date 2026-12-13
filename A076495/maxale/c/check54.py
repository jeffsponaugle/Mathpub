# Check a split a(5) queue run (gen54.py): every job's slices ran (JOB lines = job lines, one STAT each), no SOL,
# and the slices merge back (undoing (Q, S) -> (Q p^e, S p)) to exactly genk3.py + genrest.py for c = 5, U = 10^E.
#   usage: check54.py QDIR GENDIR [E]     (QDIR holds jobs/ and done/; GENDIR holds genk3.py and genrest.py; E = 54)
import glob, os, subprocess, sys, collections
Q_DIR, GEN = sys.argv[1], sys.argv[2]; E = sys.argv[3] if len(sys.argv) > 3 else "54"
U = 10**int(E)
def norm(f):
    k, c, u, Q, S = f[:5]
    if '^' in u: b, e = u.split('^'); u = int(b)**int(e)
    return (int(k), int(c), int(u), int(Q), int(S))
allslices = []; bad = []; nodes = collections.Counter(); secs = collections.Counter(); nsol = 0; nstat = 0
for jf in sorted(glob.glob(f'{Q_DIR}/jobs/*.job')):
    name = os.path.basename(jf)[:-4]
    want = [norm(l.split()) for l in open(jf) if l.strip()]
    got = []; st = 0
    for l in open(f'{Q_DIR}/done/{name}.out'):
        f = l.split()
        if f[0] == 'JOB': got.append(norm(f[1:6])); secs[name[0]] += float(f[6])
        elif f[0] == 'SOL': nsol += 1
        elif f[0] == 'STAT': nodes[name[0]] += int(f[2]); st += 1
    if sorted(want) != sorted(got) or st != len(want): bad.append(name)
    allslices += want; nstat += st
print("jobs", len(glob.glob(f'{Q_DIR}/jobs/*.job')), "slices", len(allslices), "distinct", len(set(allslices)),
      "STAT lines", nstat, "SOL", nsol, "jobs with missing/extra slices:", bad or "none")
print("nodes: odd (x_ jobs)", nodes['x'], " rest (d_ jobs)", nodes['d'], " sum of slice times (s): x", round(secs['x']), "d", round(secs['d']))
# undo the splits: S' = 30030 -> 2310 (p = 13), 2310 -> 210 (p = 11), 210 -> 30 (p = 7)
odd = collections.Counter((Q, S) for (k, c, u, Q, S) in allslices if k == 3 and Q % 2 == 1)
rest = sorted(s for s in allslices if not (s[0] == 3 and s[3] % 2 == 1))
err = []
for Sp, p in [(30030, 13), (2310, 11), (210, 7)]:
    groups = collections.defaultdict(set)
    for (Q, S), n in list(odd.items()):
        if S != Sp: continue
        if n != 1: err.append(("dup", Q, S))
        e = 0; Q0 = Q
        while Q0 % p == 0: Q0 //= p; e += 1
        groups[Q0].add(e); del odd[(Q, S)]
    for Q0, es in groups.items():
        emax = 0
        while Q0 * p**(emax + 1) <= U: emax += 1
        if es != set(range(emax + 1)): err.append(("incomplete", Q0, Sp // p, p, sorted(set(range(emax + 1)) - es)))
        odd[(Q0, Sp // p)] += 1
dups = [k for k, n in odd.items() if n != 1]
base_k3 = sorted((int(f[3]), int(f[4])) for f in (l.split() for l in subprocess.run(["python3", f"{GEN}/genk3.py", "5", E], capture_output=True, text=True).stdout.splitlines()))
base_rest = sorted(norm(l.split()) for l in subprocess.run(["python3", f"{GEN}/genrest.py", "5", E], capture_output=True, text=True).stdout.splitlines())
print("merge errors:", err[:5] or "none", " duplicates after merge:", dups[:5] or "none")
print("odd: merged", len(odd), "base genk3", len(base_k3), "equal:", sorted(odd) == base_k3)
print("rest:", len(rest), "base genrest", len(base_rest), "equal:", rest == base_rest)
