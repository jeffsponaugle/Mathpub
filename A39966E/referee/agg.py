import re, glob
tg = ts = tv = tn = 0
for f in sorted(glob.glob('runs/*.out')):
    txt = open(f).read()
    m = re.search(r"\[(.*?)\] graphs generated: (\d+)\s+saturated by definition: (\d+)\s+not saturated: (\d+)\s+distinct among the first (\d+) .*?: (\d+)", txt)
    v = re.search(r"violations: total=(\d+)", txt)
    if not m:
        print(f, "NOT FINISHED / no summary"); continue
    g, s, ns, firstk, dist = map(int, m.groups()[1:])
    tg += g; ts += s; tn += ns; tv += int(v.group(1))
    extra = [l for l in txt.splitlines() if 'VIOLATION' in l or 'NOT SATURATED' in l or 'INTERNAL' in l]
    print("%-14s %-40s generated=%d saturated(def)=%d notsat=%d distinct=%d/%d lemma-violations=%s flagged-lines=%d" % (f, m.group(1), g, s, ns, dist, firstk, v.group(1), len(extra)))
    for l in txt.splitlines():
        if 'Lemma' in l or 'min(' in l: print("      ", l.split('] ')[1].strip())
print("TOTAL generated=%d saturated-by-definition=%d not-saturated=%d lemma violations=%d" % (tg, ts, tn, tv))
