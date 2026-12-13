#!/usr/bin/env python3
# build_million.py -- million.html: the first 10^6 terms of A400000 as a 3D city (first1M.u16 from mathb)
import base64, json, os, struct
D0 = os.path.dirname(os.path.abspath(__file__))
raw = open(f"{D0}/first1M.u16", "rb").read()
a = struct.unpack("<%dH" % (len(raw) // 2), raw)
assert len(a) == 10**6
seq = bytes(min(v, 255) for v in a)
big = [[k, v] for k, v in enumerate(a) if v >= 255]
tpl = open(f"{D0}/million_template.html").read()
out = tpl.replace("__SEQ__", base64.b64encode(seq).decode()).replace("__BIG__", json.dumps(big))
open(f"{D0}/million.html", "w").write(out)
print("million.html", len(out), "bytes;", len(big), "terms >= 255; max", max(a))
