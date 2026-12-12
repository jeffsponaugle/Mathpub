# usage: mkq.py N stats-file REFN which thrA thrB prefix
# Writes prefixA, prefixB, prefixC: the selected classes of n, ordered by estimated cost (largest first), in three size tiers.
# The estimate is the measured "rows tried" of the corresponding class at REFN (stats file: "WxH states rows ...").
# which: comma-separated filters: wide (w >= h), tall (w < h), wmin=K, wmax=K
import sys
n = int(sys.argv[1]); ref = int(sys.argv[3]); which = sys.argv[4].split(','); thrA = float(sys.argv[5]); thrB = float(sys.argv[6]); prefix = sys.argv[7]
rows = {}
for line in open(sys.argv[2]):
    f = line.split(); w, h = map(int, f[0].split('x')); rows[(w, h)] = int(f[2])
def est(w, h):
    if w >= h:              # wide: the height matters as an absolute number, the width relative to n
        hh = min(ref, h); ww = max(hh, min(ref, max(1, round(w * ref / n))))
    else:                   # tall: both relative to n
        ww = min(ref, max(1, round(w * ref / n))); hh = max(ww + 1, min(ref, max(1, round(h * ref / n))))
        hh = min(hh, ref); ww = min(ww, ref)
    return rows[(ww, hh)]
sel = []
for w in range(1, n + 1):
    for h in range(1, n + 1):
        ok = True
        for c in which:
            if c == 'wide' and not w >= h: ok = False
            if c == 'tall' and not w < h: ok = False
            if c.startswith('wmin=') and w < int(c[5:]): ok = False
            if c.startswith('wmax=') and w > int(c[5:]): ok = False
        if ok: sel.append((est(w, h), w, h))
sel.sort(reverse=True)
q = {'A': [], 'B': [], 'C': []}
for e, w, h in sel: q['A' if e >= thrA else 'B' if e >= thrB else 'C'].append('%dx%d' % (w, h))
for k in q: open(prefix + k, 'w').write(''.join(s + '\n' for s in q[k]))
tot = sum(e for e, w, h in sel)
print('classes %d: A %d (%.0f%% of est. work), B %d (%.0f%%), C %d (%.0f%%); est total %.0fM ref-rows' % (len(sel), len(q['A']), 100 * sum(e for e, w, h in sel if e >= thrA) / tot, len(q['B']), 100 * sum(e for e, w, h in sel if thrB <= e < thrA) / tot, len(q['C']), 100 * sum(e for e, w, h in sel if e < thrB) / tot, tot / 1e6))
print('A:', ' '.join(q['A'][:60]))
