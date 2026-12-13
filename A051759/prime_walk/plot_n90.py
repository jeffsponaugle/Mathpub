"""Render walk_n<deg>[b]_<N>.npz (from walk_n90.py) to PNG: path with grid and
x/y axes through the origin, plus distance-from-start vs n.
Usage: plot_n90.py 1e9 [a|b|d] [D]   (D = number of directions, 4 -> 90 deg)
Rule d (from walk_turnstep.py): every n moves n; a prime turns first.  If the
file holds summits, they are drawn as dots (open circle = not yet confirmed)."""
import sys
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.ticker import AutoMinorLocator

tag = sys.argv[1] if len(sys.argv) > 1 else "1e9"
RULE = sys.argv[2] if len(sys.argv) > 2 else "a"
D = int(sys.argv[3]) if len(sys.argv) > 3 else 4
stem = f"walk_n{360 // D}{'' if RULE == 'a' else RULE}_{tag}"
TITLE = {"a": f"Turn {360 // D}° clockwise at primes, step n at non-primes",
         "b": f"Turn {360 // D}° clockwise at non-primes, step p at primes",
         "d": f"Step n at every n; at primes turn {360 // D}° clockwise first"}[RULE]
# random-walk scaling: sqrt(sum of squared step lengths); rule b has steps p at primes only
SCALE = {"a": lambda m: m**1.5 * np.sqrt(np.log(m)), "b": lambda m: m**1.5 / np.sqrt(np.log(m)),
         "d": lambda m: m**1.5 * np.sqrt(np.log(m))}[RULE]
SCALE_LBL = {"a": "∝ n^1.5 √ln n", "b": "∝ n^1.5 / √ln n", "d": "∝ n^1.5 √ln n"}[RULE]
z = np.load(f"{stem}.npz"); n, mil = z["n"], z["mil"]
big = max(abs(z["x"]).max(), abs(z["y"]).max())
U, UNAME = next((u, nm) for u, nm in ((1e12, "trillions"), (1e9, "billions"), (1e6, "millions"), (1, "")) if big >= 5 * u)
x, y = z["x"] / U, z["y"] / U
fig = plt.figure(figsize=(13, 6.8), dpi=150)
ax = fig.add_axes([0.07, 0.08, 0.50, 0.84])
ax.grid(which="major", color="#c9c8c0", lw=0.7)
ax.grid(which="minor", color="#ecebe5", lw=0.5)
ax.xaxis.set_minor_locator(AutoMinorLocator(5)); ax.yaxis.set_minor_locator(AutoMinorLocator(5))
ax.axhline(0, color="#2c2c2a", lw=1.2, zorder=3); ax.axvline(0, color="#2c2c2a", lw=1.2, zorder=3)
pts = np.column_stack([x, y]); segs = np.stack([pts[:-1], pts[1:]], 1)
t = np.log10(np.maximum(n[1:], 1)) / np.log10(n[-1])
lc = LineCollection(segs, cmap="Blues", norm=plt.Normalize(0.2, 1.0), linewidths=0.5, zorder=2)
lc.set_array(0.25 + 0.75 * t**3); ax.add_collection(lc); ax.autoscale(); ax.set_aspect("equal", adjustable="datalim")
ax.apply_aspect(); xl, yl = ax.get_xlim(), ax.get_ylim()
ax.text(xl[1], 0, " x", va="center", ha="left", fontsize=11, color="#2c2c2a")
ax.text(0, yl[1], " y", va="top", ha="left", fontsize=11, color="#2c2c2a")
for m, a, b in ([] if "summits" in z.files else mil):   # summits replace milestone dots
    if m in (5 * 10**8, 10**9):
        ax.plot(a / U, b / U, "o", color="#eb6834", ms=6, zorder=5, mec="white", mew=1)
        ax.annotate(f"n = {m/1e9:g}B" if m >= 10**9 else f"n = {m/1e6:g}M", (a / U, b / U),
                    xytext=(7, 5), textcoords="offset points", fontsize=9, zorder=6,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.8))
if "summits" in z.files:
    SM = z["summits"]; ext = max(np.ptp(x), np.ptp(y))
    ax.scatter(SM[:, 2] / U, SM[:, 3] / U, s=30, color="#eb6834", edgecolor="white", linewidth=0.8, zorder=6)
    if not bool(z["confirmed"]):
        ax.scatter(SM[-1, 2] / U, SM[-1, 3] / U, s=90, facecolor="none", edgecolor="#eb6834", lw=1.3, zorder=6)
    for p_, _, sx_, sy_ in SM:
        if np.hypot(sx_, sy_) / U > 0.04 * ext:
            ax.annotate(f"{p_:,}", (sx_ / U, sy_ / U), xytext=(7, -12), textcoords="offset points", fontsize=8.5,
                        zorder=7, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
ax.plot(0, 0, "s", color="#2c2c2a" if "summits" in z.files else "#eb6834", ms=6, mec="white", mew=1, zorder=5)
ax.annotate("start (0, 0)", (0, 0), xytext=(-72, -16) if "summits" in z.files else (7, -14),
            textcoords="offset points", fontsize=9, zorder=6,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.8))
ax.set_xlabel(f"x ({UNAME})"); ax.set_ylabel(f"y ({UNAME})")
ax.set_title(f"{TITLE}, n ≤ {tag.replace('e', '×10^') if not tag.startswith('1e') else '10$^{' + tag[2:] + '}$'}", fontsize=11, loc="left")
for s in ("top", "right"): ax.spines[s].set_visible(False)

ax2 = fig.add_axes([0.65, 0.12, 0.33, 0.76])
d = np.hypot(z["x"].astype(float), z["y"].astype(float)); sel = n > 50
ax2.loglog(n[sel], np.maximum.accumulate(d[sel]), color="#2a78d6", lw=1.2, label="farthest so far")
ax2.loglog(n[sel], d[sel], color="#2a78d6", lw=0.4, alpha=0.35, label="distance from start")
nn = np.logspace(2, np.log10(n[-1]), 50)
far = np.maximum.accumulate(d[sel]); k = np.median(far[n[sel] > 1e4] / SCALE(n[sel][n[sel] > 1e4].astype(float)))
ax2.loglog(nn, k * SCALE(nn), "--", color="#898781", lw=1, label=SCALE_LBL)
ax2.set_xlabel("n"); ax2.set_ylabel("distance"); ax2.legend(frameon=False, fontsize=9, loc="upper left")
ax2.set_title("Distance from start", fontsize=11, loc="left")
ax2.grid(color="#c9c8c0", lw=0.6, which="major"); ax2.grid(color="#ecebe5", lw=0.4, which="minor")
for s in ("top", "right"): ax2.spines[s].set_visible(False)
fig.savefig(f"{stem}.png", facecolor="white")
