#!/usr/bin/env python3
# vizmerge.py DIR NBLOCKS -- merge vizscan's part_*.blocks / part_*.tall into blockmax_100T.bin ({int64 n, int64 a(n)} per block)
# and tall_100T.txt ("n h" sorted by n)
import glob, struct, sys
D, NB = sys.argv[1], int(float(sys.argv[2]))
best = [None] * NB
for f in sorted(glob.glob(f"{D}/part_*.blocks")):
    raw = open(f, "rb").read(); r = struct.unpack("<%dQ" % (len(raw) // 8), raw)
    for i in range(0, len(r), 3):
        b, m, n = r[i:i + 3]
        cur = best[b]
        if cur is None or m > cur[0] or (m == cur[0] and n < cur[1]): best[b] = (m, n)
missing = [b for b in range(NB) if best[b] is None]
assert not missing, f"{len(missing)} blocks missing, e.g. {missing[:5]}"
with open(f"{D}/blockmax_100T.bin", "wb") as o:
    for m, n in best: o.write(struct.pack("<qq", n, m))
tall = sorted({tuple(map(int, l.split())) for f in glob.glob(f"{D}/part_*.tall") for l in open(f)})
with open(f"{D}/tall_100T.txt", "w") as o:
    for n, h in tall: o.write(f"{n} {h}\n")
print(NB, "blocks; tallest", max(best), "; smallest block max", min(best), ";", len(tall), "terms >= 20000;",
      sum(1 for n, h in tall if h >= 100000), ">= 100000")
