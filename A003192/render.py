#!/usr/bin/env python3
"""Draw WITNESS lines (as printed by uk) as SVG pictures.

usage: render.py results/10x10_open.txt [more files ...]
writes  <dir>/path_<cols>x<rows>_<kind>_<moves>.svg  next to each input file
"""
import os, sys

CELL = 36
PAD = 14


def render(line, outdir):
    head, body = line.split(":")
    _, cols, rows, kind, moves = head.split()
    cols, rows, moves = int(cols), int(rows), int(moves)
    pts = [tuple(int(x) for x in tok.split(",")) for tok in body.split()]
    w, h = cols * CELL + 2 * PAD, rows * CELL + 2 * PAD + 22
    xy = lambda rc: (PAD + rc[1] * CELL + CELL / 2, PAD + rc[0] * CELL + CELL / 2)
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" font-family="Helvetica,Arial,sans-serif">' % (w, h, w, h),
           '<rect width="100%" height="100%" fill="#ffffff"/>']
    for r in range(rows):
        for c in range(cols):
            fill = "#f3efe6" if (r + c) % 2 == 0 else "#ddd5c3"
            out.append('<rect x="%d" y="%d" width="%d" height="%d" fill="%s"/>' % (PAD + c * CELL, PAD + r * CELL, CELL, CELL, fill))
    out.append('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#555" stroke-width="1.5"/>' % (PAD, PAD, cols * CELL, rows * CELL))
    seq = pts + ([pts[0]] if kind == "closed" else [])
    d = " ".join("%s%.1f,%.1f" % ("M" if i == 0 else "L", *xy(p)) for i, p in enumerate(seq))
    out.append('<path d="%s" fill="none" stroke="#1f4e9c" stroke-width="2.4" stroke-linejoin="round" stroke-linecap="round"/>' % d)
    for p in pts:
        out.append('<circle cx="%.1f" cy="%.1f" r="3.1" fill="#1f4e9c"/>' % xy(p))
    if kind == "open":
        for p in (pts[0], pts[-1]):
            out.append('<circle cx="%.1f" cy="%.1f" r="5.6" fill="#c8102e" stroke="#fff" stroke-width="1.2"/>' % xy(p))
    out.append('<text x="%d" y="%d" font-size="13" fill="#222">%d x %d board: uncrossed knight\'s %s with %d moves</text>'
               % (PAD, rows * CELL + PAD + 17, cols, rows, "tour (closed)" if kind == "closed" else "path", moves))
    out.append("</svg>")
    name = os.path.join(outdir, "path_%dx%d_%s_%d.svg" % (cols, rows, kind, moves))
    with open(name, "w") as f:
        f.write("\n".join(out) + "\n")
    return name


for fn in sys.argv[1:]:
    for line in open(fn):
        if line.startswith("WITNESS"):
            print(render(line, os.path.dirname(os.path.abspath(fn))))
