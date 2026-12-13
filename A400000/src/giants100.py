#!/usr/bin/env python3
# giants100.py TOWERS OUT.json [REF_N] -- for each tower "h n" (terms >= 100000): its echo (i with a(n+i) != a(i)+1,
# i <= 3*10^8) and how far back its run-up a(n-1), a(n-2), ... is identical to the first giant's (up to 3*2^31 terms).
import sys, json, subprocess
import numpy as np
RUN = "/fast/a400000/run2"; SEG = 1 << 31; FWD = 300_000_000; LB = 3 * SEG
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
cache = {}
def chunk(k):
    if k not in cache:
        if len(cache) >= 3: cache.pop(next(iter(cache)))
        cache[k] = decode(k)
    return cache[k]
def term(n): k = (n - 1) // SEG; return int(chunk(k)[n - 1 - k * SEG])
def back_seg(n, j0, j1):            # a(n-j1 .. n-j0) reversed: element t is a(n-j0-t)
    lo, hi = n - j1, n - j0
    parts = []
    for k in range((hi - 1) // SEG, (lo - 1) // SEG - 1, -1):
        c = chunk(k); a = max(lo, k * SEG + 1); b = min(hi, k * SEG + len(c))
        parts.append(c[a - 1 - k * SEG:b - k * SEG][::-1])
    return np.concatenate(parts)
towers = [tuple(map(int, l.split())) for l in open(sys.argv[1]) if l.strip()]
REF = int(sys.argv[3]) if len(sys.argv) > 3 else 147875405265
A = decode(0)[:FWD + 1]
out = []
for h, n in towers:
    assert term(n) == h, (h, n, term(n))
    # echo
    post = np.concatenate([chunk(k)[max(n + 1, k * SEG + 1) - 1 - k * SEG:min(n + FWD, (k + 1) * SEG) - k * SEG]
                           for k in range(n // SEG, (n + FWD - 1) // SEG + 1)])
    mism = np.flatnonzero(post[:FWD] != A[:len(post[:FWD])] + 1) + 1
    dec = [[lo, hi, int(((mism >= lo) & (mism < hi)).sum()), hi - lo] for lo, hi in [(1, 10**3), (10**3, 10**4), (10**4, 10**5), (10**5, 10**6), (10**6, 10**7), (10**7, 10**8), (10**8, 3 * 10**8)]]
    rec = {"h": h, "n": n, "first_mismatch": mism[:25].tolist(), "mismatch_by_decade": dec}
    # identical run-up with the reference giant, compared in windows of 2^26 terms going back
    if n == REF: rec.update({"same": None, "ref": True})
    else:
        same, W, lim = 0, 1 << 26, min(LB, n - 1, REF - 1)
        while same < lim:
            j1 = min(same + W, lim)
            x, y = back_seg(n, 1 + same, j1), back_seg(REF, 1 + same, j1)
            d = np.flatnonzero(x != y)
            if len(d): same += int(d[0]); break
            same = j1
        rec.update({"same": same, "same_lb": same >= lim, "window": lim})
        if same < lim:
            j = same + 1
            rec.update({"diff_at": n - j, "mine": term(n - j), "theirs": term(REF - j)})
    rec["runup"] = back_seg(n, 1, 40)[::-1].tolist()
    print(json.dumps({k: v for k, v in rec.items() if k not in ("runup", "mismatch_by_decade")}), flush=True)
    out.append(rec)
json.dump(out, open(sys.argv[2], "w"))
