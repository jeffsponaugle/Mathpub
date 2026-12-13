"""Finish a rainbow walk image from finish_rainbow.py: thin axis lines through
(0, 0), the previous picture's frame as a box, and a legend note "Box
highlights path to 10^(EXP-1)" in a small chip just under the caption, or, if
something is in the way there, at the nearest spot where it covers nothing.
Usage: add_prevbox.py IN.png OUT.png EXP x0 y0 x1 y1 [ox oy]
  box in pixels from prevbox.c; origin in pixels as render.c prints it ("px of origin")
"""
import sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont
Image.MAX_IMAGE_PIXELS = None

src, out, e = sys.argv[1], sys.argv[2], int(sys.argv[3])
x0, y0, x1, y1 = (float(v) for v in sys.argv[4:8])
origin = tuple(float(v) for v in sys.argv[8:10]) if len(sys.argv) > 9 else None
im = Image.open(src).convert("RGB"); W = im.width
def font(px):
    for p in ("/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Helvetica.ttc"):
        try: return ImageFont.truetype(p, px)
        except OSError: pass
    return ImageFont.load_default(size=px)
small = font(int(W * 0.0105))
ink, ink2, edge = (11, 11, 11), (82, 81, 78), (225, 224, 217)

a = np.array(im)
bw, bh = int(W * 0.40), int(W * 0.088)                    # the caption box of finish_rainbow.py: find it by its outline
def outline_hits(c):
    cx, cy = c
    return int((a[cy + int(W * 0.006) + 1, cx + bw // 4:cx + 3 * bw // 4] == edge).all(axis=1).sum())
cx, cy = max([(0, 0), (W - bw, 0), (0, W - bh), (W - bw, W - bh)], key=outline_hits)
cap = (cx + int(W * 0.008), cy + int(W * 0.006), cx + bw - int(W * 0.004), cy + bh - int(W * 0.004))

if origin:                                                # axes through (0, 0): 5 px of 60% gray ink over the walk, not over the caption
    ox, oy = origin; w, alpha = W / 2000, 0.6
    def cover(c, i): return np.clip(np.minimum(i + 0.5, c + w / 2) - np.maximum(i - 0.5, c - w / 2), 0, 1)
    rows = np.arange(max(0, int(oy - w)), min(W, int(oy + w) + 2))
    cols = np.arange(max(0, int(ox - w)), min(W, int(ox + w) + 2))
    ah = np.repeat(cover(oy, rows)[:, None], W, axis=1)             # horizontal line, full width
    ah[:, cols] = np.maximum(ah[:, cols], cover(ox, cols)[None, :])  # where the two lines cross
    av = np.repeat(cover(ox, cols)[None, :], W, axis=0)             # vertical line, outside those rows
    av[rows] = 0
    ah[(rows >= cap[1]) & (rows <= cap[3]), cap[0]:cap[2] + 1] = 0
    av[cap[1]:cap[3] + 1, (cols >= cap[0]) & (cols <= cap[2])] = 0
    k = alpha * ah[..., None]; a[rows] = (a[rows] * (1 - k) + np.array(ink2) * k + 0.5).astype(np.uint8)
    k = alpha * av[..., None]; a[:, cols] = (a[:, cols] * (1 - k) + np.array(ink2) * k + 0.5).astype(np.uint8)
    im = Image.fromarray(a)
d = ImageDraw.Draw(im)

lw = max(4, W // 1250)                                    # the box: dark line with a white halo on both sides
d.rectangle((x0 - 2 * lw, y0 - 2 * lw, x1 + 2 * lw, y1 + 2 * lw), outline=(255, 255, 255), width=3 * lw)
d.rectangle((x0 - lw, y0 - lw, x1 + lw, y1 + lw), outline=ink, width=lw)

note = f"Box highlights path to 10^{e - 1}"
padx, pady, gap = int(W * 0.008), int(W * 0.0045), int(W * 0.005)
l, t, r, b = d.textbbox((0, 0), note, font=small, anchor="ls")
s = -d.textbbox((0, 0), "B", font=small, anchor="ls")[1]   # icon: a small square, cap height
cw, ch = padx + s + gap + (r - l) + padx, pady + (b - t) + pady

# where the chip may go: no walk, axis or box pixel within m of it; it may sit close to the caption
m, g, B = int(W * 0.006), int(W * 0.004), 10
occ = np.asarray(im).min(axis=2) < 250
occ[cap[1]:cap[3] + 1, cap[0]:cap[2] + 1] = False
occ[max(0, int(y0) - 3 * lw):int(y1) + 3 * lw + 1, max(0, int(x0) - 3 * lw):int(x1) + 3 * lw + 1] = True
def free_at(X, Y):
    return X - m >= 0 and Y - m >= 0 and X + cw + m <= W and Y + ch + m <= W and not occ[Y - m:Y + ch + m, X - m:X + cw + m].any()
top = cap[1] < W / 2
X, Y = cap[0], (cap[3] + g if top else cap[1] - g - ch)    # preferred: just under (or over) the caption
where = "under the caption" if top else "over the caption"
if not free_at(X, Y):                                     # else the nearest free spot (10-px blocks, summed-area table)
    nb = W // B
    blk = occ[:nb * B, :nb * B].reshape(nb, B, nb, B).any(axis=(1, 3))
    S = np.zeros((nb + 1, nb + 1), np.int64); S[1:, 1:] = blk.cumsum(0).cumsum(1)
    kx, ky = -(-(cw + 2 * m) // B), -(-(ch + 2 * m) // B)
    by, bx = np.nonzero((S[ky:, kx:] - S[:-ky, kx:] - S[ky:, :-kx] + S[:-ky, :-kx]) == 0)
    px, py = bx * B + m, by * B + m
    ok = (px + cw + g <= cap[0]) | (px >= cap[2] + g) | (py + ch + g <= cap[1]) | (py >= cap[3] + g)
    px, py = px[ok], py[ok]
    k = int(np.argmin((px - X) ** 2 + (py - Y) ** 2))
    where = f"moved {int(np.hypot(px[k] - X, py[k] - Y))} px from {(X, Y)}"
    X, Y = int(px[k]), int(py[k])
assert free_at(X, Y)
d.rounded_rectangle((X, Y, X + cw, Y + ch), radius=int(W * 0.004), fill=(255, 255, 255), outline=edge, width=max(1, W // 2500))
base = Y + pady - t
d.rectangle((X + padx, base - s, X + padx + s, base), outline=ink, width=lw)
d.text((X + padx + s + gap - l, base), note, font=small, fill=ink2, anchor="ls")
im.save(out, compress_level=6)
print(f"{out}: axes at {origin}; note chip at ({X}, {Y}), {where}; covers nothing")
