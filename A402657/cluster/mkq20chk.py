# usage: mkq20chk.py OUTDIR      (run in the project folder; reads results/)
#
# Queues for the checks of a(20) on jeff-model1 (48 cores, 92 GiB) and jeff-model3 (22 cores, 85 GiB), made on
# Dec 10 2026 from the class values and sizes of n = 20 and from what the checks of n = 17 to 19 cost.
#
# Second program (verify/a402657_check, no memory limit of its own):
#   model1  OUTDIR/m1/q20c_H4, q20c_S   the 110 small classes: every class up to 4 rows tall and every class 13 or
#                                       more rows tall, for pool.sh with CHK=1 (est. 15 GiB at most, 4 at a time)
#   model3  OUTDIR/m3/jobs20_m3         for mpool.sh, one job at a time under an address-space limit: the classes
#                                       5 rows tall and 15x6 .. 20x6, whole where the estimate allows it, and in
#                                       parts (one per second rectangle of the bottom row, largest first) for
#                                       8x5, 9x5 (run only if the whole class fails), 7x5, 6x5 and 5x5.
#                                       A job that does not fit fails late, at 60 to 70% of its running time (the
#                                       largest level is the one with about 7 rows left), so 8x5 (est. 82 to
#                                       99 GiB) is not tried whole.
#   OUTDIR/m?/chk20_planned             the classes each machine is meant to confirm (for chkmissing.py)
# Main program on mirror images (tall classes "hxw" = width h, height w) of the classes with w > h that are
# 7 to 12 rows tall, and of 7x6 .. 14x6:
#   model1  OUTDIR/m1/q20t_big          one at a time on the whole machine, most share of a(20) per row first
#   model3  OUTDIR/m3/q20t_m3B, _m3C    the small ones (2 x 11 cores, then 22 x 1 core)
#           OUTDIR/m3/q20t_m3A          the large ones with the least share per row, one at a time
# Estimated rows of a mirror image: the tall class of the same width and the same number of rows above the
# bottom-left rectangle at n = 19, times its growth per term from n = 17 to 19; where n = 19 has no such class,
# the one of n = 17 times 6.2^3 (growth per term was 4.2 to 6.1 from n = 16 to 17 and 3.9 to 7.2 from 17 to 19).
import collections, json, math, os, re, sys
out = sys.argv[1]; R = 'results/'; N = 20
def sizes(fn):
    d = {}
    for l in open(R + fn):
        f = l.split()
        if len(f) < 7 or 'x' not in f[0]: continue
        w, h = map(int, f[0].split('x')); d[(w, h)] = dict(states=int(f[1]), rows=int(f[2]), batches=int(f[7]) if len(f) > 7 else 1)
    return d
def values(fns):
    d = {}
    for fn in fns:
        for l in open(R + fn):
            f = l.split()
            if len(f) < 5 or 'x' not in f[0] or f[0].startswith('POOL') or '_' in f[0] or not f[1].isdigit(): continue
            w, h = map(int, f[0].split('x')); d[(w, h)] = int(f[1])
    return d
pat = re.compile(r'reducedclass (\d+)x\d+, bottom left (\d+) x (\d+): (\d+)\s+\(largest level (\d+) states, (\d+) states in all levels, (\d+) transitions, (\d+) threads, ([\d.]+) s, state storage peak (\d+) MB')
def chk(fn):
    d = {}
    for l in open(R + fn):
        if l.startswith('second'): continue
        m = pat.search(l)
        if m: g = m.groups(); d[(int(g[1]), int(g[2]))] = dict(tr=int(g[6]), cs=float(g[8]) * int(g[7]) / 2, mb=int(g[9]))
    return d
s17, s19, s20 = sizes('n17_class_sizes.txt'), sizes('n19_class_sizes.txt'), sizes('n20_class_sizes.txt')
t17, t19 = sizes('n17_tall_class_sizes.txt'), sizes('n19_tall_class_sizes.txt')
v20 = values(['n20_classes_jeff-model1.txt', 'n20_classes_jeff-model3.txt'])
c18, c19 = chk('n18_classes_second_program.log'), chk('n19_classes_second_program.log')
wide = [(w, h) for w in range(1, N + 1) for h in range(1, w + 1)]
wt = lambda k: 2 if k[0] > k[1] else 1
a20 = sum(wt(k) * v20[k] for k in wide); sh = lambda ks: 100.0 * sum(wt(k) * v20[k] for k in ks) / a20
name = lambda k: '%dx%d' % k

# ---- second program: estimates from the same class at n = 19 and its growth from n = 18
def sp_est(k):          # (GiB low, GiB high, transitions, core-seconds)
    p = (min(k[0], 19), k[1]); q = (min(k[0], 18), k[1])
    if p not in c19: return None
    g = c19[p]['mb'] / c18[q]['mb'] if q in c18 and c18[q]['mb'] >= 50 else 4.0
    gt = c19[p]['tr'] / c18[q]['tr'] if q in c18 and c18[q]['tr'] > 0 else 3.0
    if k[1] >= 13: g = max(g, 18.0)                 # 12 x 12 grew 17.8 times once n - h reached 7
    gib = c19[p]['mb'] / 1024.0
    return (gib * g / 1.2, gib * g, c19[p]['tr'] * gt, c19[p]['cs'] * gt)      # low: without the one-off 20% of the 128-bit counts
small = [k for k in wide if k[1] <= 4 or k[1] >= 13]
big_h4 = [k for k in small if k[1] == 4 or k in ((13, 13), (14, 13), (15, 13), (14, 14))]
est = {k: sp_est(k) for k in wide}
whole3 = [(10, 5), (9, 5)] + [(w, 5) for w in range(11, 21)]
parts3 = [(8, 5), (9, 5), (7, 5), (6, 5)]
whole3b = [(16, 6), (15, 6), (17, 6), (18, 6), (19, 6), (20, 6)]
parts3b = [(5, 5)]
def part_frac(w2, h2, h):   # share of the class's memory that a part takes (rough: class 6 x 6 of n = 19)
    if h2 == h: return {1: 0.54, 2: 0.59, 3: 0.54, 4: 0.46, 5: 0.38, 6: 0.30, 7: 0.25, 8: 0.20}.get(w2, 0.15)
    return {1: 0.28, 2: 0.12}.get(h - h2, 0.03)
def part_jobs(k):
    w, h = k; lo, hi, tr, cs = est[k]
    ps = [(w2, h2) for w2 in range(1, min(w, N - w) + 1) for h2 in range(1, h + 1)]
    ps.sort(key=lambda p: -part_frac(p[0], p[1], h) - (0.001 if p[0] == 2 else 0))
    return ['%d %d %d %d %.0f' % (w, h, w2, h2, max(1, hi * part_frac(w2, h2, h))) for w2, h2 in ps]
jobs3 = ['%d %d 0 0 %.0f' % (k[0], k[1], est[k][1]) for k in whole3]
for k in parts3: jobs3 += part_jobs(k)
jobs3 += ['%d %d 0 0 %.0f' % (k[0], k[1], est[k][1]) for k in whole3b]
for k in parts3b: jobs3 += part_jobs(k)
planned3 = sorted(set(whole3 + parts3 + whole3b + parts3b))

# ---- mirror images
def G(a, d):
    k17 = (a, 17 - d); k19 = (a, 19 - d)
    return math.sqrt(t19[k19]['rows'] / float(t17[k17]['rows'])) if k17 in t17 and k19 in t19 else None
def tall_est(a, b):     # rows of the tall class a x b at n = 20: (low, mid, high)
    d = N - b
    if (a, b - 1) in t19:
        m = t19[(a, b - 1)]['rows'] * (G(a, d) or 6.6) * 1.05; return (0.8 * m, m, 1.3 * m)
    if b - 1 == a and (a, a) in s19 and a >= 7:
        m1 = s19[(a, a)]['rows'] * {7: 7.31, 8: 5.73, 9: 4.57, 10: 5.69, 11: 6.10}.get(a, 6.0)
        m2 = s20[(a, a)]['rows'] * (t19[(a, a + 1)]['rows'] / float(s19[(a, a)]['rows']) if (a, a + 1) in t19 else 0.8)
        return (min(m1, m2) * 0.85, (m1 + m2) / 2, max(m1, m2) * 1.25)
    if (a, b - 3) in t17 and b - 3 > a: x = t17[(a, b - 3)]['rows']; return (x * 5.5 ** 3, x * 6.2 ** 3, x * 7.0 ** 3)
    if (a, b) in t17: x = t17[(a, b)]['rows']; return (x * 5.5 ** 3, x * 6.3 ** 3, x * 7.0 ** 3)
    m = s20[(b, a)]['rows'] * 2.5; return (0.4 * m, m, 2.0 * m)
mir = []
for h in range(6, 13):
    for w in range(h + 1, N + 1):
        if h == 6 and w >= 15: continue
        lo, mid, hi = tall_est(h, w); mir.append(dict(c=(h, w), lo=lo, mid=mid, hi=hi, share=sh([(w, h)])))
dens = lambda m: m['share'] / m['mid']
m3A_names = ['6x13', '6x14', '7x13', '7x14', '8x14', '9x13', '10x11', '7x15', '10x12', '9x14', '10x13', '7x18', '7x19', '7x20']
m3A = sorted([m for m in mir if name(m['c']) in m3A_names], key=lambda m: -dens(m))
rest = [m for m in mir if name(m['c']) not in m3A_names]
m3B = sorted([m for m in rest if 2e9 <= m['mid'] < 1.5e11], key=lambda m: -m['mid'])
m3C = sorted([m for m in rest if m['mid'] < 2e9], key=lambda m: -m['mid'])
m1big = sorted([m for m in rest if m['mid'] >= 1.5e11], key=lambda m: -dens(m))

# ---- write
def put(path, lines):
    os.makedirs(os.path.dirname(path), exist_ok=True); open(path, 'w').write(''.join(l + '\n' for l in lines))
bytr = lambda ks: sorted(ks, key=lambda k: -(est[k][2] if est[k] else 0))
put(out + '/m1/q20c_none', [])
put(out + '/m1/q20c_H4', [name(k) for k in bytr(big_h4)])
put(out + '/m1/q20c_S', [name(k) for k in bytr([k for k in small if k not in big_h4])])
put(out + '/m1/chk20_planned', [name(k) for k in small])
put(out + '/m1/q20t_big', [name(m['c']) for m in m1big])
for q in ('q20t_fb', 'q20t_A1', 'q20t_A2', 'q20t_B', 'q20t_C'): put(out + '/m1/' + q, [])
put(out + '/m3/jobs20_m3', jobs3)
put(out + '/m3/chk20_planned', [name(k) for k in planned3])
put(out + '/m3/q20_none', []); put(out + '/m3/q20t_fb', [])
put(out + '/m3/q20t_m3A', [name(m['c']) for m in m3A]); put(out + '/m3/q20t_m3B', [name(m['c']) for m in m3B]); put(out + '/m3/q20t_m3C', [name(m['c']) for m in m3C])
json.dump(dict(mirror=[dict(c=name(m['c']), lo=m['lo'], mid=m['mid'], hi=m['hi'], share=m['share']) for m in mir],
               second={name(k): est[k] for k in wide if est[k]}), open(out + '/estimates.json', 'w'), indent=0)

# ---- report
sp_all = set(small) | set(planned3); mir_w = set((m['c'][1], m['c'][0]) for m in mir)
assert not (sp_all & mir_w)
left = [k for k in wide if k not in sp_all and k not in mir_w]
print('a(20) = %d' % a20)
print('second program: %d classes, %.3f%% of a(20)  (model1: %d small ones, %.3f%%; model3: %d, %.3f%%)' % (len(sp_all), sh(sp_all), len(small), sh(small), len(planned3), sh(planned3)))
print('mirror images:  %d classes, %.3f%%' % (len(mir), sum(m['share'] for m in mir)))
print('not checked:    %s, %.3f%%' % (' '.join(name(k) for k in left), sh(left)))
print('\nmodel1, second program: H4 queue %d classes (est. up to %.1f GiB), S queue %d classes; est. %.3g transitions, %.0f core-s' % (
    len(big_h4), max(est[k][1] for k in big_h4 if est[k]), len(small) - len(big_h4), sum(est[k][2] for k in small if est[k]), sum(est[k][3] for k in small if est[k])))
print('model3, second program, whole classes (est. GiB without / with the 128-bit step, core-s, share):')
tcs = 0
for k in whole3 + whole3b:
    e = est[k]; tcs += e[3]; print('   %-5s %5.0f .. %5.0f GiB  %7.0f core-s  %.3f%%' % (name(k), e[0], e[1], e[3], sh([k])))
print('   whole classes together %.0f core-s (9x5 and 15x6 only if they fit)' % tcs)
for k in parts3 + parts3b:
    e = est[k]; print('   %-5s in %d parts: about %.0f core-s (4 times the whole class), largest part est. %.0f .. %.0f GiB, %.3f%%' % (
        name(k), min(k[0], N - k[0]) * k[1], 4 * e[3], 0.59 * e[0], 0.59 * e[1], sh([k])))
def tot(ms): return sum(m['mid'] for m in ms), sum(m['lo'] for m in ms), sum(m['hi'] for m in ms), sum(m['share'] for m in ms)
for nm, ms in (('model1 q20t_big', m1big), ('model3 q20t_m3B', m3B), ('model3 q20t_m3C', m3C), ('model3 q20t_m3A', m3A), ('all mirror images', mir)):
    print('%-18s %2d classes, est. rows %.3g (%.3g .. %.3g), %.3f%% of a(20)' % ((nm, len(ms)) + tot(ms)))
print('\nmodel1 q20t_big in order: ' + ' '.join('%s(%.2g, %.2f%%)' % (name(m['c']), m['mid'], m['share']) for m in m1big))
print('model3 q20t_m3A in order: ' + ' '.join('%s(%.2g, %.2f%%)' % (name(m['c']), m['mid'], m['share']) for m in m3A))
print('model3 q20t_m3B: ' + ' '.join('%s(%.2g)' % (name(m['c']), m['mid']) for m in m3B))
print('model3 q20t_m3C: ' + ' '.join('%s(%.2g)' % (name(m['c']), m['mid']) for m in m3C))
