#!/usr/bin/env python3
"""Plot log a(n) / log q0(n) for A398436 as a standalone SVG (no dependencies).

q0(n) = smallest prime dividing no earlier term. Every prime factor of a(n) is
>= q0(n), so a(n) >= q0^2 (exponent >= 2), and a term with 3 or more prime
factors would need a(n) >= q0^3 (exponent >= 3).

Usage: python3 plot_exponent.py [results/a398436_log.tsv] [exponent.svg]
Hovering a dot in a browser shows n, a(n), its factors, q0 and the exponent.
"""
import csv, math, sys
from html import escape

log_path = sys.argv[1] if len(sys.argv) > 1 else "results/a398436_log.tsv"
out_path = sys.argv[2] if len(sys.argv) > 2 else "exponent.svg"

rows = []
with open(log_path) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        n, a, q0 = int(r["n"]), int(r["a(n)"]), int(r["q0_before"])
        rows.append((n, a, r["factors"], q0, math.log(a) / math.log(q0)))
N = rows[-1][0]
assert [r[0] for r in rows] == list(range(1, N + 1)), "log has gaps"

# geometry
W, H = 1100, 620
L, R, T, B = 72, 28, 112, 64          # plot margins
PW, PH = W - L - R, H - T - B
XMIN, XMAX = 1.0, max(2500, N * 1.25)
DOT = "·"
YMIN, YMAX = 1.9, 3.12
def X(n): return L + PW * math.log10(n / XMIN) / math.log10(XMAX / XMIN)
def Y(v): return T + PH * (YMAX - v) / (YMAX - YMIN)

out = []
o = out.append
o(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="100%" '
  f'role="img" aria-labelledby="ttl dsc">')
o('<title id="ttl">A398436: exponent log a(n) / log q0(n)</title>')
o(f'<desc id="dsc">Dot plot of log a(n)/log q0(n) for n = 1 to {N}. Every value lies between 2 and 3; '
  f'the largest is {max(r[4] for r in rows):.3f}.</desc>')
o("""<style>
  .bg{fill:#fcfcfb} .ink{fill:#0b0b0b} .ink2{fill:#52514e} .mut{fill:#898781}
  .grid{stroke:#e1e0d9;stroke-width:1} .axis{stroke:#c3c2b7;stroke-width:1}
  .ref{stroke:#52514e;stroke-width:1.5;stroke-dasharray:6 4}
  .dot{fill:#2a78d6;fill-opacity:.7;stroke:transparent;stroke-width:5}
  .dot:hover{fill-opacity:1;stroke:#0b0b0b;stroke-opacity:.25}
  .hl{fill:#2a78d6;stroke:#fcfcfb;stroke-width:2}
  .lead{stroke:#898781;stroke-width:1}
  text{font-family:-apple-system,BlinkMacSystemFont,"Helvetica Neue",Helvetica,Arial,sans-serif;
       font-variant-numeric:tabular-nums}
  @media (prefers-color-scheme: dark){
    .bg{fill:#1a1a19} .ink{fill:#f0efec} .ink2{fill:#c3c2b7}
    .grid{stroke:#2c2c2a} .axis{stroke:#383835} .ref{stroke:#c3c2b7}
    .dot{fill:#3987e5} .dot:hover{stroke:#f0efec} .hl{fill:#3987e5;stroke:#1a1a19}
  }
</style>""")
o(f'<rect class="bg" width="{W}" height="{H}"/>')

# title block
o(f'<text class="ink" x="{L}" y="38" font-size="20" font-weight="600">'
  f'A398436: log a(n) / log q0(n), n = 1..{N}</text>')
o(f'<text class="ink2" x="{L}" y="64" font-size="13.5">q0(n) is the smallest prime dividing no earlier term. '
  f'Every prime factor of a(n) is at least q0(n),</text>')
o(f'<text class="ink2" x="{L}" y="84" font-size="13.5">so the exponent is at least 2, and a term with 3 or more '
  f'prime factors would need it to reach 3.</text>')

# grid + y ticks
yt = [2.0, 2.2, 2.4, 2.6, 2.8, 3.0]
for v in yt:
    if v not in (2.0, 3.0):
        o(f'<line class="grid" x1="{L}" x2="{L+PW}" y1="{Y(v):.1f}" y2="{Y(v):.1f}"/>')
    o(f'<text class="mut" x="{L-10}" y="{Y(v)+4:.1f}" font-size="12" text-anchor="end">{v:.1f}</text>')
# x ticks (log scale)
xt = [t for t in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000) if t <= XMAX]
for t in xt:
    o(f'<line class="grid" x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{T}" y2="{T+PH}"/>')
    o(f'<text class="mut" x="{X(t):.1f}" y="{T+PH+20}" font-size="12" text-anchor="middle">{t:,}</text>')
o(f'<line class="axis" x1="{L}" x2="{L+PW}" y1="{T+PH}" y2="{T+PH}"/>')
o(f'<text class="ink2" x="{L+PW/2:.1f}" y="{H-18}" font-size="13" text-anchor="middle">n (log scale)</text>')
o(f'<text class="ink2" transform="translate(20 {T+PH/2:.1f}) rotate(-90)" font-size="13" '
  f'text-anchor="middle">log a(n) / log q0(n)</text>')

# reference lines
o(f'<line class="ref" x1="{L}" x2="{L+PW}" y1="{Y(3):.1f}" y2="{Y(3):.1f}"/>')
o(f'<text class="ink2" x="{L+PW-6}" y="{Y(3)-8:.1f}" font-size="12.5" text-anchor="end">'
  f'3: the least a non-semiprime term could have (a(n) ≥ q0³)</text>')
o(f'<line class="ref" x1="{L}" x2="{L+PW}" y1="{Y(2):.1f}" y2="{Y(2):.1f}"/>')
o(f'<text class="ink2" x="{L+PW-6}" y="{Y(2)+18:.1f}" font-size="12.5" text-anchor="end">'
  f'2: the floor for a semiprime (a(n) ≥ q0²)</text>')

# dots, each with a hover tooltip
for n, a, fac, q0, e in rows:
    tip = f"n = {n}: a(n) = {a:,} = {fac.replace('*', DOT)}, q0 = {q0:,}, exponent {e:.3f}"
    o(f'<circle class="dot" cx="{X(n):.1f}" cy="{Y(e):.1f}" r="2.3"><title>{escape(tip)}</title></circle>')

# selective direct labels: overall max, and max for n >= 50
top = max(rows, key=lambda r: r[4])
top50 = max((r for r in rows if r[0] >= 50), key=lambda r: r[4])
def label(r, dx, dy, lines):
    """Leader line from the point to a two-line label; dx < 0 puts the label on the left."""
    n, a, fac, q0, e = r
    x, y = X(n), Y(e)
    anchor, tx = ("end", x + dx - 4) if dx < 0 else ("start", x + dx + 4)
    o(f'<circle class="hl" cx="{x:.1f}" cy="{y:.1f}" r="4.5"/>')
    o(f'<line class="lead" x1="{x:.1f}" y1="{y:.1f}" x2="{x+dx:.1f}" y2="{y+dy+4:.1f}"/>')
    for i, s in enumerate(lines):
        weight = ' font-weight="600"' if i == 0 else ""
        o(f'<text class="ink" x="{tx:.1f}" y="{y+dy+i*16:.1f}" font-size="12.5" '
          f'text-anchor="{anchor}"{weight}>{escape(s)}</text>')
label(top, 34, -22, [f"{top[4]:.3f} at n = {top[0]}, the largest",
                     f"a({top[0]}) = {top[1]} = {top[2].replace('*', DOT)}, q0 = {top[3]}"])
label(top50, -30, -62, [f"{top50[4]:.3f} at n = {top50[0]}, the largest for n ≥ 50",
                        f"a({top50[0]}) = {top50[1]:,} = {top50[2].replace('*', DOT)}, q0 = {top50[3]:,}"])

o("</svg>")
open(out_path, "w").write("\n".join(out))
print(f"wrote {out_path}: n = 1..{N}, max {top[4]:.4f} at n = {top[0]}, "
      f"max for n >= 50 {top50[4]:.4f} at n = {top50[0]}, min {min(r[4] for r in rows):.4f}")
