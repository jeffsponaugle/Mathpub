# Queues for the 210 wide classes of n = 20 on jeff-model1 and jeff-model3, from the per-class estimates of est_batched.py (its json output).
#   q20w_m3   jeff-model3, one class at a time on 22 cores with 78 GB
#   q20w_big  jeff-model1, one class at a time on all 48 cores with 86 GB
#   q20w_A1   jeff-model1, one class at a time per socket (24 cores, 44 GB)        est. rows >= 8e9
#   q20w_A2   3 workers of 8 cores and 14.67 GB per socket                        >= 2.3e9
#   q20w_B    6 workers of 4 cores and 7.33 GB per socket                         >= 2.2e8
#   q20w_C    24 workers of 1 core and 1.83 GB per socket                         the rest
# usage: mkq20.py cl20.json prefix "classes for jeff-model3, comma separated"
import json, math, sys
cl = {tuple(map(int, k.split('x'))): v for k, v in json.load(open(sys.argv[1])).items()}
prefix = sys.argv[2]; m3 = [tuple(map(int, s.split('x'))) for s in sys.argv[3].split(',')]
THETA = 0.027e9; BETA = 1.45
def f(B): return math.exp(0.072 * math.log(max(1.0, B)) ** 1.4)
def batches(v, M):
    if v['Bb'] >= 2: B = v['Bb'] * (v['g'] * v['Mb'] / M) ** BETA
    else: B = (min(1.2, v['Zb'] / THETA / v['Mb']) * v['g'] * v['Mb'] / M) ** BETA
    return max(1.0, B)
def rows(k, M): return cl[k]['U'] * f(batches(cl[k], M))
BIGCUT = 8e10
big = sorted((k for k in cl if cl[k]['U'] >= BIGCUT), key=lambda k: -cl[k]['U'])
for k in m3: assert k in big, k
q = {'m3': sorted(m3, key=lambda k: -cl[k]['U']), 'big': [k for k in big if k not in m3], 'A1': [], 'A2': [], 'B': [], 'C': []}
mem = {'m3': 78, 'big': 86, 'A1': 44, 'A2': 14.67, 'B': 7.33, 'C': 1.83}
for k in sorted((k for k in cl if k not in big), key=lambda k: -cl[k]['U']):
    for t, lim in (('A1', 8e9), ('A2', 2.3e9), ('B', 2.2e8), ('C', 0)):
        if rows(k, mem[t]) >= lim: q[t].append(k); break
rate = {'m3': 22 * 1.75e6, 'big': 48 * 1.55e6, 'A1': 48 * 1.75e6, 'A2': 48 * 1.85e6, 'B': 48 * 1.95e6, 'C': 48 * 2.6e6}   # rows per second of the whole pool
tot = 0.0; t1 = 0.0
for t in ('m3', 'big', 'A1', 'A2', 'B', 'C'):
    r = sum(rows(k, mem[t]) for k in q[t]); sec = r / rate[t]; tot += r
    if t != 'm3': t1 += sec
    open(prefix + t, 'w').write(''.join('%dx%d\n' % k for k in q[t]))
    print('%-3s %3d classes, -m %-5g est. rows %.3g, %.1f h: %s' % (t, len(q[t]), mem[t], r, sec / 3600,
          ' '.join('%dx%d(%.2g, %.0f min, %.0f b)' % (k[0], k[1], rows(k, mem[t]), rows(k, mem[t]) / (rate[t] / (2 if t == 'A1' else 1)) / 60, batches(cl[k], mem[t])) for k in q[t][:45])))
print('all: %d classes, est. rows %.3g; jeff-model3 %.1f h, jeff-model1 %.1f h' % (sum(len(v) for v in q.values()), tot,
      sum(rows(k, 78) for k in q['m3']) / rate['m3'] / 3600, t1 / 3600))
assert sum(len(v) for v in q.values()) == 210 and len(set(sum(q.values(), []))) == 210
