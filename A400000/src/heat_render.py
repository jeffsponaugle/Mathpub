# heat_render.py RUN OUT -- the density map again, saved as heat.npy, with a brighter low end on the page's plate colour
import sys, os, glob, json
import numpy as np
from PIL import Image
from matplotlib import cm
RUN, OUT = sys.argv[1], sys.argv[2]
HMAX = 1048575; H1 = HMAX + 1
cks = sorted(glob.glob(f"{RUN}/ckpt/ck_*.bin")); ns = [int(os.path.basename(c)[3:-4]) for c in cks]
info = json.load(open(f"{OUT}/heat.json")); NEND = info["n_end"]
keep = [k for k, n in enumerate(ns) if 0 < n <= NEND]; cks = [cks[k] for k in keep]; ns = [ns[k] for k in keep]
ROWS, LO, HI, GROUP = info["rows"], info["lo"], info["hi"], info["group"]
edges = LO * (HI / LO) ** (np.arange(ROWS + 1) / ROWS)
lo_i = np.clip(np.ceil(edges[:-1]).astype(np.int64), 1, H1); hi_i = np.clip(np.ceil(edges[1:]).astype(np.int64), 1, H1)
single = np.clip(np.floor(np.sqrt(edges[:-1] * edges[1:]) + 0.5).astype(np.int64), 1, HMAX)
cols = (len(cks) + GROUP - 1) // GROUP
heat = np.zeros((ROWS, cols), dtype=np.int64)
prev = np.zeros(H1, dtype=np.int64); acc = np.zeros(H1, dtype=np.int64); acc_n = 0; col = 0
for k, c in enumerate(cks):
    cnt = np.fromfile(c, dtype="<i8", count=H1, offset=56)
    acc += cnt - prev; prev = cnt; acc_n += 1
    if acc_n == GROUP or k == len(cks) - 1:
        C = np.concatenate([[0], np.cumsum(acc)]); band = C[hi_i] - C[lo_i]
        empty = hi_i <= lo_i; band[empty] = acc[single[empty]]
        heat[:, col] = band; acc[:] = 0; acc_n = 0; col += 1
assert col == info["cols"], (col, info["cols"])
np.save(f"{OUT}/heat.npy", heat)
lg = np.where(heat > 0, np.log10(np.maximum(heat, 1)), 0.0); vmax = float(lg.max())
lut = (cm.get_cmap("magma")(np.linspace(0, 1, 256))[:, :3] * 255).astype(np.uint8)
idx = np.clip((0.30 + 0.70 * lg / vmax) * 255, 0, 255).astype(np.uint8)
rgb = lut[idx]; rgb[heat == 0] = (20, 18, 42)
Image.fromarray(rgb[::-1].copy()).save(f"{OUT}/heat2.png", optimize=True)
print("done", cols, vmax)
