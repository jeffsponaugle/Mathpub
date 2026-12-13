import sys, json, subprocess
import numpy as np
RUN = "/fast/a400000/run2"; SEG = 1 << 31
def decode(path):
    raw = subprocess.run(["zstd", "-q", "-dc", "--long=31", path], capture_output=True, check=True).stdout
    b = np.frombuffer(raw, dtype=np.uint8)
    out = b.astype(np.int32); keep = np.ones(len(b), dtype=bool)
    skip = -1; pos = []; val = []
    for p in np.flatnonzero(b == 255).tolist():
        if p <= skip: continue
        v = int(b[p + 1]) | int(b[p + 2]) << 8; L = 3
        if v == 65535: v = int.from_bytes(bytes(b[p + 3:p + 7]), "little"); L = 7
        keep[p + 1:p + L] = False; skip = p + L - 1; pos.append(p); val.append(v)
    out[pos] = val
    return out[keep]
def back(n, L):          # a(n-L .. n-1) as an array, plus a(n)
    k0 = max(0, (n - L - 1) // SEG); k1 = (n - 1) // SEG
    G = np.concatenate([decode(f"{RUN}/seq/seq_{k * SEG + 1:015d}.u8.zst") for k in range(k0, k1 + 1)])
    off = n - (k0 * SEG + 1)
    lo = max(0, off - L)
    return G[lo:off], int(G[off])
giants = [(int(h), int(n)) for h, n in (l.split() for l in open(sys.argv[1]))]
LB = 3 * SEG
ref, h0 = back(giants[0][1], LB)
out = []
for h, n in giants[1:]:
    pre, hv = back(n, LB); assert hv == h
    m = min(len(pre), len(ref))
    d = np.flatnonzero(pre[::-1][:m] != ref[::-1][:m])
    same = int(d[0]) if len(d) else m
    j = same + 1                                   # first differing term is a(n - j)
    rec = {"h": h, "n": n, "same": same, "window": m, "limited_by_start": len(pre) < LB or len(ref) < LB}
    if len(d):
        rec["diff_at"] = n - j; rec["mine"] = pre[-j:][:1].tolist() + []; rec["ref"] = ref[-j:][:1].tolist()
        rec["mine_ctx"] = pre[-j - 3:-j + 4].tolist(); rec["ref_ctx"] = ref[-j - 3:-j + 4].tolist()
    print(rec, flush=True); out.append(rec)
    del pre
json.dump(out, open(sys.argv[2], "w"))
