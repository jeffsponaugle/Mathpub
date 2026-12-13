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
cache = {}
def chunk(k):
    if k not in cache: cache[k] = decode(f"{RUN}/seq/seq_{k * SEG + 1:015d}.u8.zst")
    return cache[k]
def window(n, back, fwd):            # a(n-back .. n+fwd)
    k0 = (n - back - 1) // SEG; k1 = (n + fwd - 1) // SEG
    G = np.concatenate([chunk(k) for k in range(k0, k1 + 1)])
    off = n - (k0 * SEG + 1)
    return G[off - back:off + fwd + 1]
A = chunk(0)
giants = [(int(h), int(n)) for h, n in (l.split() for l in open(sys.argv[1]))]
res = {"giants": []}
BACK = 1 << 24
ref = window(giants[0][1], BACK, 0)[:-1]          # run-up of the first record giant
for h, n in giants:
    W = window(n, BACK, 300_000_000)
    assert W[BACK] == h, (h, n, W[BACK])
    pre = W[:BACK]
    # identical run-up length with the first giant (counting back from n-1)
    d = np.flatnonzero(pre[::-1] != ref[::-1]); same = int(d[0]) if len(d) else BACK
    post = W[BACK + 1:]; M = len(post)
    mism = np.flatnonzero(post != A[:M] + 1) + 1    # i with a(n+i) != a(i)+1
    frac = []
    for lo, hi in [(1, 10**3), (10**3, 10**4), (10**4, 10**5), (10**5, 10**6), (10**6, 10**7), (10**7, 10**8), (10**8, 3 * 10**8)]:
        sel = mism[(mism >= lo) & (mism < hi)]; frac.append([lo, hi, int(len(sel)), hi - lo])
    res["giants"].append({"h": h, "n": n, "same_runup": same, "first_mismatch": mism[:25].tolist(), "mismatch_by_decade": frac,
                          "runup": pre[-40:].tolist()})
    print(h, n, "identical run-up", same, "first mismatches", mism[:12].tolist(), flush=True)
json.dump(res, open(sys.argv[2], "w"))
