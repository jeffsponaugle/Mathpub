#!/usr/bin/env python3
# Job queue for a(5) (c = 5, k = 1..16) to 10^E with sle and sleworker.sh, largest jobs first, as gen54.py,
# but each piece's cost is its node count in an earlier run of the same pieces (PREVDONE: that run's
# done/ directory, read from its x_*.out JOB/STAT pairs).
#   gen56.py E PREVDONE QDIR      writes QDIR/jobs/*.job, QDIR/queue (job names in order), QDIR/manifest
# The odd slices of sigma(x) = 3x + 5 (genk3.py) are split exactly as in gen54.py: (Q, S) -> (Q*p^e, S*p),
# e >= 0, Q*p^e <= U, for the smallest prime p not dividing S.  Pieces that are new at 10^E (Q > the earlier
# bound) count as 0 in the estimate and go into the batched jobs at the end.
# Not split further: splitting the three largest pieces (3^6*5^2*7*11^6*13^4, 3^6*5^2*7^4*11^6*13^4 and
# 3^6*5^6*7*11^6*13^4, S = 30030) by 17 was measured at 10^48 (runs/maxale/a5_1e54/split/split17_1e48.out):
# 17^2 holds about 90% of each, so it would shrink the largest job by only about 10%.
import sys, os, subprocess, glob
E = int(sys.argv[1]); PD = sys.argv[2]; QD = sys.argv[3]
U = 10**E
here = os.path.dirname(os.path.abspath(__file__))
def gen(script):
    out = subprocess.run([sys.executable, os.path.join(here, script), '5', str(E)], capture_output=True, text=True, check=True).stdout
    return [l.split() for l in out.splitlines() if l.strip()]
odd, rest = gen('genk3.py'), gen('genrest.py')
meas = {}                                         # (Q, S) -> nodes in the earlier run
for f in glob.glob(os.path.join(PD, 'x_*.out')):
    pend = None
    for l in open(f):
        w = l.split()
        if w[0] == 'JOB': pend = (int(w[4]), int(w[5]))
        elif w[0] == 'STAT': meas[pend] = int(w[2]); pend = None
assert meas, "no earlier node counts found"
def isprime(n): return n > 1 and all(n % d for d in range(2, int(n**0.5) + 1))
def nextp(S):
    p = 2
    while S % p == 0:
        p += 1
        while not isprime(p): p += 1
    return p
SPLIT = {(18225, 30), (11390625, 30), (1476225, 30), (50625, 30), (922640625, 30), (13286025, 30), (455625, 30),
         (18225*7, 210), (18225*7**4, 210), (11390625*7, 210), (11390625*7**4, 210),
         (18225*7*11**6, 2310), (18225*7**4*11**6, 2310), (11390625*7*11**6, 2310)}
def expand(Q, S):
    if (Q, S) not in SPLIT: return [(Q, S)]
    p = nextp(S); out = []; q = Q
    while q <= U: out += expand(q, S * p); q *= p
    return out
pieces = []
for k, c, u, q, s in odd: pieces += expand(int(q), int(s))
known = sum(1 for p in pieces if p in meas)
pieces = [(meas.get(p, 0), p) for p in pieces]
pieces.sort(key=lambda x: (-x[0], x[1]))
tot = sum(n for n, p in pieces)
jobs = []                                          # (name, lines, estimated share)
big = [x for x in pieces if x[0] >= 0.003 * tot]
small = [x for x in pieces if x[0] < 0.003 * tot]
for n, (Q, S) in big: jobs.append([None, [f"3 5 10^{E} {Q} {S}"], n / tot])
cur, est = [], 0
for n, (Q, S) in small:
    cur.append(f"3 5 10^{E} {Q} {S}"); est += n
    if est >= 0.003 * tot or len(cur) >= 400: jobs.append([None, cur, est / tot]); cur, est = [], 0
if cur: jobs.append([None, cur, est / tot])
for i, j in enumerate(jobs): j[0] = f"x_{i:04d}"
# the other slices: k = 2 for all x alone (it has the long prime wheels), then the rest in two jobs
k2 = [r for r in rest if r[0] == '2']
oth = [r for r in rest if r[0] != '2']
dj = [["d_0000", [' '.join(r) for r in k2], None],
      ["d_0001", [' '.join(r) for r in oth[:len(oth) // 2]], None],
      ["d_0002", [' '.join(r) for r in oth[len(oth) // 2:]], None]]
order = jobs[:3] + dj + jobs[3:]                   # the d_ jobs early, after the three largest pieces
os.makedirs(os.path.join(QD, 'jobs'), exist_ok=True); os.makedirs(os.path.join(QD, 'done'), exist_ok=True)
with open(os.path.join(QD, 'manifest'), 'w') as m:
    for name, lines, share in order:
        open(os.path.join(QD, 'jobs', name + '.job'), 'w').write('\n'.join(lines) + '\n')
        m.write(f"{name} {len(lines)} {'-' if share is None else '%.5f' % share} {lines[0]}\n")
open(os.path.join(QD, 'queue'), 'w').write(''.join(name + '\n' for name, l, s in order))
nl = sum(len(l) for n, l, s in order)
print(f"{len(order)} jobs, {nl} slices ({len(pieces)} odd pieces from {len(odd)} odd slices, {known} with an earlier "
      f"count; {len(rest)} others); largest estimated shares: {', '.join('%.1f%%' % (100 * s) for n, l, s in jobs[:8])}")
