# usage: chkmissing.py N planned-file result-file...
# planned-file: the classes "WxH" (w >= h) that the second program was meant to confirm, one per line.
# result-files: its results, whole classes ("WxH value ...") or parts ("WxH_W2xH2 value ...") as cmpchk.py reads them.
# Prints, one per line, the mirror image "HxW" of every planned class with w > h that has no complete value
# (no whole value, and not all of its parts), ready to be appended to a queue of the main program.
# A summary, with the planned classes k x k that are missing (they have no mirror image), goes to stderr.
import sys
n = int(sys.argv[1])
planned = [tuple(map(int, l.split()[0].split('x'))) for l in open(sys.argv[2]) if l.strip() and not l.startswith('#')]
whole = {}; parts = {}
for fn in sys.argv[3:]:
    try: lines = open(fn).read().splitlines()
    except IOError: continue
    for l in lines:
        f = l.split()
        if len(f) < 2 or 'x' not in f[0] or f[0].startswith(('POOL', 'MPOOL')): continue
        if '_' in f[0]:
            c, p = f[0].split('_'); k = tuple(map(int, c.split('x'))); q = tuple(map(int, p.split('x')))
            if f[1].isdigit() or q not in parts.setdefault(k, {}): parts.setdefault(k, {})[q] = f[1]
        else:
            k = tuple(map(int, f[0].split('x')))
            if f[1].isdigit() or k not in whole: whole[k] = f[1]
def done(k):
    if whole.get(k, '').isdigit(): return True
    w, h = k
    need = [(a, b) for a in range(1, min(w, n - w) + 1) for b in range(1, h + 1)]
    return bool(need) and all(parts.get(k, {}).get(q, '').isdigit() for q in need)
missing = [k for k in planned if not done(k)]
for w, h in missing:
    if w > h: print('%dx%d' % (h, w))
sys.stderr.write('planned %d classes, complete %d, missing %s (of these, without a mirror image: %s)\n' % (
    len(planned), len(planned) - len(missing), ['%dx%d' % k for k in missing], ['%dx%d' % k for k in missing if k[0] == k[1]]))
