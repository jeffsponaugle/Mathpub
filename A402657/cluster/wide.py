# usage: wide.py N file...   a(n) = 2 * sum_{w>h} T(w,h) + sum_k T(k,k) from class result files ("WxH value ms cores mem time")
import sys
n = int(sys.argv[1]); T = {}; ms = {}
for fn in sys.argv[2:]:
    for line in open(fn):
        f = line.split()
        if len(f) < 2 or 'x' not in f[0] or f[0].startswith('POOL'): continue
        w, h = map(int, f[0].split('x'))
        if f[1] == 'FAILED': print('FAILED:', f[0]); continue
        v = int(f[1])
        if (w, h) in T and T[(w, h)] != v: print('TWO DIFFERENT VALUES for', f[0], T[(w, h)], v)
        T[(w, h)] = v
        if len(f) > 3 and f[2].isdigit() and f[3].isdigit(): ms[(w, h)] = int(f[2]) * int(f[3])
wide = [(w, h) for w in range(1, n + 1) for h in range(1, w + 1)]
miss = [k for k in wide if k not in T]
print('wide classes (w >= h): %d of %d present' % (len(wide) - len(miss), len(wide)), 'missing: %s' % miss if miss else '')
if not miss:
    a = sum((2 if w > h else 1) * T[(w, h)] for (w, h) in wide)
    print('a(%d) = 2 * sum(w > h) + sum(w = h) = %d' % (n, a))
tall = [(w, h) for w in range(1, n + 1) for h in range(w + 1, n + 1)]
have = [k for k in tall if k in T and (k[1], k[0]) in T]
bad = [k for k in have if T[k] != T[(k[1], k[0])]]
print('tall classes present: %d of %d; compared with their mirror image: %d, unequal: %d %s' % (sum(1 for k in tall if k in T), len(tall), len(have), len(bad), bad[:10]))
if len(T) == n * n:
    print('all %d classes present; plain sum = %d' % (n * n, sum(T.values())))
cs = sum(ms.values()) / 1000.0
print('core-seconds on record: %.0f  (wide %.0f, tall %.0f)' % (cs, sum(v for k, v in ms.items() if k[0] >= k[1]) / 1000.0, sum(v for k, v in ms.items() if k[0] < k[1]) / 1000.0))
