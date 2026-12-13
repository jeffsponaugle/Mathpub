# Aggregate near-return statistics from near_out/ by dyadic scale k (lo in [2^k, 2^(k+1))).
# For a "random-looking" map, the number of n in a range with T^L(n) - n = j
# (orbit staying above n before step L) is roughly independent of small j, so the
# count of exact returns (j = 0, i.e. new cycles) is estimated by the near-return
# count per unit offset. Estimates are normalised to a full dyadic interval.
import glob, math, re, collections
H = collections.defaultdict(lambda: [0, 0])     # (k, sign, b) -> [count, sumL]
logm = collections.defaultdict(float)           # k -> sampled log-measure sum ln(hi/lo)
tau = collections.defaultdict(lambda: collections.Counter())
starts = collections.Counter(); cycles = []
for f in glob.glob('near_out/*.txt'):
    txt = open(f).read()
    if 'RANGE' not in txt: continue
    lo, hi = map(int, re.search(r'RANGE (\d+) (\d+)', txt).groups())
    k = lo.bit_length() - 1
    logm[k] += math.log(hi / lo); starts[k] += hi - lo
    for line in txt.splitlines():
        p = line.split()
        if p[0] == 'H':
            h = H[(k, int(p[1]), int(p[2]))]; h[0] += int(p[3]); h[1] += int(p[4])
        elif p[0] == 'TAU': tau[k][int(p[1])] += int(p[2])
        elif p[0] == 'CYCLE': cycles.append((int(p[1]), int(p[3])))
ks = sorted(logm)
def lam(k, b):  # predicted exact cycles per dyadic interval at scale k, from offset bucket b
    c = H[(k, 0, b)][0] + H[(k, 1, b)][0]
    return math.log(2) * c / (2 * 2**b * logm[k]), c
print('cycles seen in sampled ranges:', sorted(cycles))
print('\npredicted cycles per dyadic interval [2^k,2^(k+1)), from offsets |d| in [2^b,2^(b+1)):')
B = [0, 2, 4, 6, 8, 10, 12, 14, 16]
print(' k   starts     ' + ''.join(f'  b={b:<6}' for b in B))
for k in ks:
    row = []
    for b in B:
        if 2**(b + 1) > 2**k / 1000: row.append('      -  '); continue
        l, c = lam(k, b); row.append(f' {l:7.4f}{"*" if c < 20 else " "}')
    print(f'{k:2d} {starts[k]:11d} ' + ''.join(row))
print('(* = fewer than 20 near-returns in that bucket)')
# pooled estimate per scale: all buckets with 2^(b+1) <= 2^k/1000
print('\n k  pooled-lambda  near-returns  mean-L-of-near-returns  P(tau>100)  P(tau>200)')
pooled = {}
for k in ks:
    c = w = sl = 0
    for b in range(24):
        if 2**(b + 1) > 2**k / 1000: break
        for s in (0, 1):
            c += H[(k, s, b)][0]; sl += H[(k, s, b)][1]
        w += 2 * 2**b
    if w == 0: continue
    pooled[k] = math.log(2) * c / (w * logm[k])
    T = tau[k]; n = sum(T.values())
    t100 = sum(v for t, v in T.items() if t > 100) / n; t200 = sum(v for t, v in T.items() if t > 200) / n
    print(f'{k:2d}  {pooled[k]:10.4f}  {c:10d}  {sl / max(c, 1):10.1f}  {t100:12.3e}  {t200:12.3e}')

# Exact returns (cycles) vs near-returns at the smallest offsets, per offset value.
print('\nexact vs near-returns per single offset value, by range of scales:')
groups = [('2^12..2^17', range(12, 17)), ('2^17..2^27 (full)', range(17, 27)), ('2^27..2^41 (samples)', range(27, 41))]
for name, R in groups:
    R = [k for k in R if k in logm]
    lm = sum(logm[k] for k in R)
    ex = sum(1 for n, L in cycles if (n.bit_length() - 1) in R)
    out = []
    for b in range(0, 6):
        c = sum(H[(k, s, b)][0] for k in R for s in (0, 1))
        out.append(f'|d| in [{2**b},{2**(b+1)}): {c / 2**(b+1):6.2f}')
    print(f'  {name:22s} log-measure {lm:6.2f}  exact cycles {ex}   near per offset value: ' + '  '.join(out))
