# runup_far.py G1 G2 PMAX -- walk back from two positions until a(G1-p) != a(G2-p); report the first such p
import sys, subprocess
import numpy as np
RUN = "/fast/a400000/run2"; SEG = 1 << 31
def decode(k):
    raw = subprocess.run(["zstd", "-q", "-dc", "--long=31", f"{RUN}/seq/seq_{k * SEG + 1:015d}.u8.zst"], capture_output=True, check=True).stdout
    b = np.frombuffer(raw, dtype=np.uint8); out = b.astype(np.int32); keep = np.ones(len(b), dtype=bool)
    skip = -1; pos = []; val = []
    for p in np.flatnonzero(b == 255).tolist():
        if p <= skip: continue
        v = int(b[p + 1]) | int(b[p + 2]) << 8; L = 3
        if v == 65535: v = int.from_bytes(bytes(b[p + 3:p + 7]), "little"); L = 7
        keep[p + 1:p + L] = False; skip = p + L - 1; pos.append(p); val.append(v)
    out[pos] = val
    return out[keep]
caches = [{}, {}]                 # one per giant; we walk backwards, so the highest-numbered chunk is the stale one
def chunk(w, k):
    c = caches[w]
    if k not in c:
        if len(c) >= 2: c.pop(max(c))
        c[k] = decode(k)
    return c[k]
def rng(w, lo, hi):         # a(lo..hi) inclusive, from giant w's cache
    out = []; n = lo
    while n <= hi:
        k = (n - 1) // SEG; c = chunk(w, k); off = n - (k * SEG + 1); m = min(hi - n + 1, len(c) - off)
        out.append(c[off:off + m]); n += m
    return np.concatenate(out)
g1, g2, pmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
blk = 1 << 28; p = 1
while p <= pmax:
    q = min(p + blk - 1, pmax)
    A = rng(0, g1 - q, g1 - p)[::-1]; B = rng(1, g2 - q, g2 - p)[::-1]
    d = np.flatnonzero(A != B)
    if len(d):
        pp = p + int(d[0]); print(f"first difference at p = {pp}: a({g1 - pp}) = {A[d[0]]}, a({g2 - pp}) = {B[d[0]]}; identical for p < {pp}", flush=True); break
    if (q // blk) % 32 == 0: print(f"identical through p = {q}", flush=True)
    p = q + 1
else:
    print(f"identical for all p <= {pmax}")
