"""Turn a rendered walk image (PPM from render.c) into an annotated PNG.
Usage: finish_image.py IN.ppm OUT.png EXP "end (x, y)" [a4]
"""
import sys
from PIL import Image, ImageDraw, ImageFont
Image.MAX_IMAGE_PIXELS = None

src, out, e, endtxt = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
has_a4 = len(sys.argv) > 5
im = Image.open(src).convert("RGB")
W = im.width
d = ImageDraw.Draw(im)
def font(px):
    for p in ("/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Helvetica.ttc"):
        try: return ImageFont.truetype(p, px)
        except OSError: pass
    return ImageFont.load_default(size=px)
big, small = font(int(W * 0.018)), font(int(W * 0.0105))
ink, ink2 = (11, 11, 11), (82, 81, 78)
import numpy as np
lines_n = 4 + (1 if len(sys.argv) > 5 else 0)
bw, bh = int(W * 0.416), int(W * 0.040) + lines_n * int(W * 0.0145)
# put the caption box in the corner that hides the least of the walk
a = np.asarray(im)
corners = {(0, 0): None, (W - bw, 0): None, (0, W - bh): None, (W - bw, W - bh): None}
for (cx, cy) in corners:
    corners[(cx, cy)] = int((a[cy:cy + bh, cx:cx + bw].min(axis=2) < 250).sum())
(cx, cy) = min(corners, key=corners.get)
print("caption corner", (cx, cy), "covers", corners[(cx, cy)], "path pixels; options", list(corners.values()))
x, y = cx + int(W * 0.016), cy + int(W * 0.012)
d.rounded_rectangle((cx + int(W * 0.008), cy + int(W * 0.006), cx + bw - int(W * 0.004), cy + bh - int(W * 0.004)),
                    radius=int(W * 0.004), fill=(255, 255, 255), outline=(225, 224, 217), width=max(1, W // 2500))
d.text((x, y), f"Prime walk to n = 10^{e}", font=big, fill=ink)
y += int(W * 0.026)
lines = ["every n moves n units; a prime n first turns 90° clockwise",
         "path shades from light blue (early) to dark navy (late)",
         f"square: start (0, 0)    dark dot: {endtxt}"]
if has_a4 and sys.argv[5] == "a4":
    lines.append("orange: the point of a(4) = 198,037,530,658, passed 5 times")
elif has_a4:
    lines.append(sys.argv[5])
for t in lines:
    d.text((x, y), t, font=small, fill=ink2); y += int(W * 0.0145)
im.save(out, optimize=False, compress_level=6)
print("wrote", out, im.size)
