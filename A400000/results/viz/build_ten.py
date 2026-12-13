#!/usr/bin/env python3
# build_ten.py -- ten.html: the first 10^13 terms of A400000 as 10^6 buildings, one per block of 10^7 terms
# (blockmax_10T.bin from src/blockmax.c on mathb: 10^6 records {int64 n, int64 a(n)} of the tallest term per block)
import base64, json, os, struct
D0 = os.path.dirname(os.path.abspath(__file__))
B = 10**7
raw = open(f"{D0}/blockmax_10T.bin", "rb").read()
rec = struct.unpack("<%dq" % (len(raw) // 8), raw)
N = len(rec) // 2
assert N == 10**6
h = rec[1::2]; n = rec[0::2]
off = [n[k] - 1 - k * B for k in range(N)]
assert all(0 <= o < B for o in off)
hb = b"".join(struct.pack("<H", min(v, 65535)) for v in h)
big = [[k, v] for k, v in enumerate(h) if v >= 65535]
pb = b"".join(struct.pack("<I", o)[:3] for o in off)
tpl = open(f"{D0}/ten_template.html").read()
out = (tpl.replace("__SEQ__", base64.b64encode(hb).decode()).replace("__POS__", base64.b64encode(pb).decode())
          .replace("__BIG__", json.dumps(big)))
open(f"{D0}/ten.html", "w").write(out)
top = sorted(range(N), key=lambda k: -h[k])[:5]
print("ten.html", len(out), "bytes; blocks >= 65535:", len(big), "; min block max", min(h), "; median", sorted(h)[N // 2],
      "; tallest:", [(h[k], n[k]) for k in top])
