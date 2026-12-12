# usage: mkq_next.py N sizes(N-2) sizes(N-1) prefix [top-classes]
# Queues for the wide classes (w >= h) of N, from the measured rows of the same classes at N-2 and N-1
# (files as written by logstats.sh: "WxH states rows ..."): the estimate for N is rows(N-1) times the
# growth of that class from N-2 to N-1, at least the median growth of its height.
# Writes prefixTOP (the classes named in the comma-separated list, for the machine with the most memory),
# prefixA1 (>= 8e9 rows: one at a time on all cores of a pool), prefixA2 (>= 2.3e9), prefixB (>= 2.2e8), prefixC.
import collections, sys
n = int(sys.argv[1]); prefix = sys.argv[4]; top = sys.argv[5].split(',') if len(sys.argv) > 5 else []
def load(fn):
    d = {}
    for l in open(fn):
        f = l.split(); w, h = map(int, f[0].split('x')); d[(w, h)] = int(f[2])
    return d
a = load(sys.argv[2]); b = load(sys.argv[3])
gh = collections.defaultdict(list)
for k in b:
    if k in a and a[k] > 1e6: gh[k[1]].append(b[k] / a[k])
med = {h: sorted(v)[len(v) // 2] for h, v in gh.items()}
def est(w, h):
    k = (min(w, n - 1), min(h, n - 1))
    g = b[k] / a[k] if k in a and a[k] > 1e6 else med.get(k[1], 7.5)
    if k[1] in med: g = max(g, med[k[1]])
    if w == n or h == n: g = max(g, 2.0)
    return b[k] * g
cl = sorted(((est(w, h), w, h) for w in range(1, n + 1) for h in range(1, w + 1)), reverse=True)
tot = sum(c[0] for c in cl)
print('estimated rows at n=%d: %.3g (n=%d: %.3g, x%.2f)' % (n, tot, n - 1, sum(b.values()), tot / sum(b.values())))
q = collections.OrderedDict((t, []) for t in ('TOP', 'A1', 'A2', 'B', 'C'))
for e, w, h in cl:
    name = '%dx%d' % (w, h)
    q['TOP' if name in top else 'A1' if e >= 8e9 else 'A2' if e >= 2.3e9 else 'B' if e >= 2.2e8 else 'C'].append((e, name))
for t in q:
    open(prefix + t, 'w').write(''.join(nm + '\n' for e, nm in q[t]))
    print('%-3s: %3d classes, est. rows %.3g (%.0f%%): %s' % (t, len(q[t]), sum(e for e, nm in q[t]), 100 * sum(e for e, nm in q[t]) / tot, ' '.join('%s(%.2g)' % (nm, e) for e, nm in q[t][:30])))
