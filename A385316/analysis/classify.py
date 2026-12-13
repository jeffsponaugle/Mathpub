import re, sys, collections
def parse(fn):
    out = {}
    for line in open(fn):
        a = line.split()
        if len(a) < 2: continue
        n, m = int(a[0]), int(a[1])
        reps = [tuple(map(int, t)) for t in re.findall(r"\{(\d+),(\d+),(\d+)\}", line)]
        assert len(reps) == m, line
        out[n] = reps
    return out
def part(reps):
    c = collections.Counter(sum(t) for t in reps)
    return tuple(sorted(c.values(), reverse=True))
def rng(n):
    for lo, hi, name in [(1e17, 1.01e17, "1e17"), (3e16, 3e17, "3e16-3e17"), (6e17, 1e18, "6e17-1e18"),
                         (2e18, 3e18, "2e18-3e18"), (3e18, 1e19, ">3e18"), (0, 3e18, "<3e18")]:
        if lo <= n < hi: return name
groups = collections.defaultdict(collections.Counter)
data = {}
for fn in sys.argv[1:]:
    data.update(parse(fn))
for n, reps in data.items():
    groups[(len(reps), rng(n))][part(reps)] += 1
for key in sorted(groups):
    tot = sum(groups[key].values())
    print(key, tot, " ".join(f"{'+'.join(map(str,p))}:{c}" for p, c in sorted(groups[key].items(), key=lambda x: -x[1])))
