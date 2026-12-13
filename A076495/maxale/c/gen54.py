#!/usr/bin/env python3
# Job queue for a(5) (c = 5, k = 1..16) to 10^E with sle and sleworker.sh, largest jobs first.
#   gen54.py E SPLITDIR QDIR      writes QDIR/jobs/*.job, QDIR/queue (job names in order), QDIR/manifest
# Odd x of sigma(x) = 3x + 5: the slices of genk3.py, with the largest ones split by the powers of the
# next prime: (Q, S) -> (Q*p^e, S*p), e >= 0, Q*p^e <= U, for the smallest prime p not dividing S.  The
# pieces cover exactly the same x.  Their cost is estimated from node counts measured at 10^50 and 10^48
# (SPLITDIR; 10^48 counts are scaled by 8).  These jobs are named x_NNNN and run with -X.  The other
# slices (genrest.py: k = 2 all x, k = 3 even x, k = 1 and 4..16 all x) are jobs d_NNNN, default mode.
import sys, os, subprocess
E = int(sys.argv[1]); SD = sys.argv[2]; QD = sys.argv[3]
U = 10**E
here = os.path.dirname(os.path.abspath(__file__))
def gen(script):
    out = subprocess.run([sys.executable, os.path.join(here, script), '5', str(E)], capture_output=True, text=True, check=True).stdout
    return [l.split() for l in out.splitlines() if l.strip()]
odd, rest = gen('genk3.py'), gen('genrest.py')
meas = {}                                         # (Q, S) -> nodes, as at 10^50
for l in open(os.path.join(SD, 'k3odd_slices.txt')):
    e, q, s, n, t = l.split()
    if e == '50': meas[(int(q), int(s))] = int(n)
def load(fn, scale):
    cur = None
    for l in open(os.path.join(SD, fn)):
        f = l.split()
        if f[0] == 'JOB': cur = (int(f[4]), int(f[5]))
        elif f[0] == 'STAT': meas[cur] = int(f[2]) * scale
load('split7_1e50.out', 1)
for fn in ('split2_1e48.out', 'split3_1e48.out', 'split4_1e48.out'): load(fn, 8)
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
print(f"{len(order)} jobs, {nl} slices ({sum(len(l) for n, l, s in jobs)} odd pieces from {len(odd)} odd slices, {len(rest)} others); "
      f"largest estimated shares: {', '.join('%.1f%%' % (100 * s) for n, l, s in jobs[:8])}")
