#!/usr/bin/env python3
# pairscan_merge.py DIR -- merge pairscan's part_*.pairs (parts in chunk order) into pairs_all.txt: "v first_k count" for v >= 4
import glob, re, sys
D = sys.argv[1]
parts = sorted(glob.glob(f"{D}/part_*.pairs"), key=lambda f: int(re.search(r"part_(\d+)", f).group(1)))
first, cnt, edges = {}, {}, []
for f in parts:
    e = []
    for line in open(f):
        p = line.split()
        if p[0] == "edge": e.append((int(p[1]), int(p[2]))); continue
        v, k, c = map(int, p)
        first[v] = min(k, first.get(v, k)); cnt[v] = cnt.get(v, 0) + c
    edges.append(e)
for (a, b) in zip(edges, edges[1:]):                    # last term of one part, first term of the next
    (ln, lv), (fn, fv) = a[1], b[0]
    assert fn == ln + 1, (ln, fn)
    if lv == fv and lv >= 4: first[lv] = min(ln, first.get(lv, ln)); cnt[lv] = cnt.get(lv, 0) + 1
with open(f"{D}/pairs_all.txt", "w") as o:
    for v in sorted(first): o.write(f"{v} {first[v]} {cnt[v]}\n")
print(len(parts), "parts;", len(first), "heights >= 4 with a pair; last term", edges[-1][1])
for v in sorted(first)[:12]: print(v, first[v], cnt[v])
