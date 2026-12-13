#!/usr/bin/env python3
# viz_data100.py RUN_DIR OUT_DIR GROUP -- data for the 100T pictures, on mathb (viz_data.py + heat_render.py in one pass):
#   heat.npy / heat.json / heat2.png  terms per (column of GROUP checkpoint segments, log-height band), from the
#                                     cumulative counts stored in every checkpoint (no decompression)
#   viz.json  skyline (five tallest per 2^31 segment, counts >= 1000 and >= 256), distribution, first appearances,
#             records, and the echo after each record >= 100000
import sys, os, glob, json, subprocess
import numpy as np
from PIL import Image
from matplotlib import cm
RUN, OUT, GROUP = sys.argv[1], sys.argv[2], int(sys.argv[3])
HMAX = 1048575; H1 = HMAX + 1; SEG = 1 << 31
os.makedirs(OUT, exist_ok=True)
cks = sorted(glob.glob(f"{RUN}/ckpt/ck_*.bin")); ns = [int(os.path.basename(c)[3:-4]) for c in cks]
if ns and ns[0] == 0: cks, ns = cks[1:], ns[1:]
for k, n in enumerate(ns):
    assert n == min((k + 1) * SEG, ns[-1]), (k, n)
ROWS, LO, HI = 720, 0.5, 524288.0
edges = LO * (HI / LO) ** (np.arange(ROWS + 1) / ROWS)
lo_i = np.clip(np.ceil(edges[:-1]).astype(np.int64), 1, H1); hi_i = np.clip(np.ceil(edges[1:]).astype(np.int64), 1, H1)
single = np.clip(np.floor(np.sqrt(edges[:-1] * edges[1:]) + 0.5).astype(np.int64), 1, HMAX)
cols = (len(cks) + GROUP - 1) // GROUP
heat = np.zeros((ROWS, cols), dtype=np.int64); sky = []
prev = np.zeros(H1, dtype=np.int64); prevn = 0; acc = np.zeros(H1, dtype=np.int64); acc_n = 0; col = 0
for k, c in enumerate(cks):
    cnt = np.fromfile(c, dtype="<i8", count=H1, offset=56)
    h = cnt - prev; prev = cnt
    assert h.min() >= 0 and h.sum() == ns[k] - prevn, (c, h.sum(), ns[k] - prevn)
    nz = np.flatnonzero(h)
    sky.append([prevn + 1, ns[k], nz[-5:][::-1].tolist(), int(h[1000:].sum()), int(h[256:].sum())]); prevn = ns[k]
    acc += h; acc_n += 1
    if acc_n == GROUP or k == len(cks) - 1:
        C = np.concatenate([[0], np.cumsum(acc)]); band = C[hi_i] - C[lo_i]
        empty = hi_i <= lo_i; band[empty] = acc[single[empty]]
        heat[:, col] = band; acc[:] = 0; acc_n = 0; col += 1
    if k % 2000 == 1999: print("checkpoint", k + 1, "of", len(cks), flush=True)
total = prev
np.save(f"{OUT}/heat.npy", heat)
lg = np.where(heat > 0, np.log10(np.maximum(heat, 1)), 0.0); vmax = float(lg.max())
lut = (cm.get_cmap("magma")(np.linspace(0, 1, 256))[:, :3] * 255).astype(np.uint8)
idx = np.clip((0.30 + 0.70 * lg / vmax) * 255, 0, 255).astype(np.uint8)
rgb = lut[idx]; rgb[heat == 0] = (20, 18, 42)
Image.fromarray(rgb[::-1].copy()).save(f"{OUT}/heat2.png", optimize=True)
json.dump({"rows": ROWS, "lo": LO, "hi": HI, "cols": cols, "group": GROUP, "seg": SEG, "n_end": ns[-1], "vmax_log10": vmax},
          open(f"{OUT}/heat.json", "w"))
print("heat done", cols, "columns, vmax", vmax, flush=True)
first, records = [], []
for line in open(f"{RUN}/events.log"):
    p = line.split()
    if len(p) != 3: continue
    v, n = int(p[1]), int(p[2])
    if n > ns[-1]: continue
    (first if p[0] == "first" else records).append((v, n))
fmin = {}
for v, n in first: fmin[v] = min(n, fmin.get(v, n))
rmin = {}
for v, n in records: rmin[v] = min(n, rmin.get(v, n))
first = sorted(fmin.items(), key=lambda t: t[1]); records = sorted(rmin.items(), key=lambda t: t[1])
def decode(path):
    raw = subprocess.run(["zstd", "-q", "-dc", "--long=31", path], capture_output=True, check=True).stdout
    b = np.frombuffer(raw, dtype=np.uint8); out = b.astype(np.int32); keep = np.ones(len(b), dtype=bool)
    skip = -1; pos = []; val = []
    for p in np.flatnonzero(b == 255).tolist():
        if p <= skip: continue
        v = int(b[p + 1]) | int(b[p + 2]) << 8; L = 3
        if v == 65535: v = int.from_bytes(bytes(b[p + 3:p + 7]), "little"); L = 7
        keep[p + 1:p + L] = False; skip = p + L - 1; pos.append(p); val.append(v)
    out[pos] = val
    return out[keep]
def chunk(k): return decode(f"{RUN}/seq/seq_{k * SEG + 1:015d}.u8.zst")
A = chunk(0)
echo = []
for hv, n0 in [r for r in records if r[0] >= 100000]:
    k = (n0 - 1) // SEG
    G = np.concatenate([chunk(k), chunk(k + 1)]); off = n0 - (k * SEG + 1)
    assert G[off] == hv
    M = min(len(G) - off - 1, len(A)); d = G[off + 1:off + 1 + M] - (A[:M] + 1); bad = np.flatnonzero(d)
    L = int(bad[0]) if len(bad) else M; W = 3000
    echo.append({"height": hv, "n": n0, "echo_len": L, "checked": M, "mismatch_first_1e7": int(len(bad[bad < 10_000_000])),
                 "before": G[off - 60:off].tolist(), "after": G[off + 1:off + 1 + W].tolist(), "start": A[:W].tolist(),
                 "at_break_after": G[off + 1 + max(L - 60, 0):off + 1 + L + 200].tolist(),
                 "at_break_start": A[max(L - 60, 0):L + 200].tolist(), "break_from": max(L - 60, 0) + 1})
    print("echo", hv, n0, "length", L, flush=True)
    del G
dist = [[int(h), int(total[h])] for h in np.flatnonzero(total)]
json.dump({"n_end": ns[-1], "skyline": sky, "dist": dist, "first": first, "records": records, "echo": echo}, open(f"{OUT}/viz.json", "w"))
print("done", len(sky), "segments", cols, "columns", flush=True)
