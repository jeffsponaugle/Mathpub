"""Annotate a rainbow walk image (PPM from render.c) and save it as PNG:
title, rule, and a color bar (Turbo, same range as render.c) placed in the
corner of the image that covers the least of the walk.
Usage: finish_rainbow.py IN.ppm OUT.png EXP
"""
import sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont
Image.MAX_IMAGE_PIXELS = None

src, out, e = sys.argv[1], sys.argv[2], int(sys.argv[3])
im = Image.open(src).convert("RGB"); W = im.width
d = ImageDraw.Draw(im)
def font(px):
    for p in ("/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Helvetica.ttc"):
        try: return ImageFont.truetype(p, px)
        except OSError: pass
    return ImageFont.load_default(size=px)
big, small = font(int(W * 0.018)), font(int(W * 0.0105))
def turbo(t):
    c = lambda v: min(1, max(0, v))
    r = c(0.13572138 + t * (4.61539260 + t * (-42.66032258 + t * (132.13108234 + t * (-152.94239396 + t * 59.28637943)))))
    g = c(0.09140261 + t * (2.19418839 + t * (4.84296658 + t * (-14.18503333 + t * (4.27729857 + t * 2.82956604)))))
    b = c(0.10667330 + t * (12.64194608 + t * (-60.58204836 + t * (110.36276771 + t * (-89.90310912 + t * 27.34824973)))))
    return (int(255 * r), int(255 * g), int(255 * b))
bw, bh = int(W * 0.40), int(W * 0.088)
a = np.asarray(im)
corners = [(0, 0), (W - bw, 0), (0, W - bh), (W - bw, W - bh)]
cover = [int((a[cy:cy + bh, cx:cx + bw].min(axis=2) < 250).sum()) for cx, cy in corners]
cx, cy = corners[int(np.argmin(cover))]
print("caption corner", (cx, cy), "covers", min(cover), "path pixels")
d.rounded_rectangle((cx + int(W * 0.008), cy + int(W * 0.006), cx + bw - int(W * 0.004), cy + bh - int(W * 0.004)),
                    radius=int(W * 0.004), fill=(255, 255, 255), outline=(225, 224, 217), width=max(1, W // 2500))
x, y = cx + int(W * 0.016), cy + int(W * 0.012)
d.text((x, y), f"Prime walk to n = 10^{e}", font=big, fill=(11, 11, 11)); y += int(W * 0.026)
d.text((x, y), "every n moves n units; a prime n first turns 90° clockwise", font=small, fill=(82, 81, 78)); y += int(W * 0.018)
x0, x1, h = x, cx + bw - int(W * 0.03), int(W * 0.010)
for px in range(x0, x1):                                     # color bar, same mapping as render.c
    t = (px - x0) / (x1 - x0 - 1)
    d.line([(px, y), (px, y + h)], fill=turbo(0.10 + 0.85 * t))
y += h + int(W * 0.004)
d.text((x0, y), "n = 1", font=small, fill=(82, 81, 78))
lbl = f"n = 10^{e}"
d.text((x1 - d.textlength(lbl, font=small), y), lbl, font=small, fill=(82, 81, 78))
mid = "color by step n (linear)"
d.text(((x0 + x1) / 2 - d.textlength(mid, font=small) / 2, y), mid, font=small, fill=(137, 135, 129))
im.save(out, compress_level=6)
print("wrote", out, im.size)
