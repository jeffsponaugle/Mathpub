"""Picture of the rule-d prime walk with the points of a(1)..a(4).

Walk: every n moves n units; a prime n first turns 90 degrees clockwise.
a(k) = first step that passes over a point already passed k times:
a(1) = 34, a(2) = 46 at (14, -7); a(3) = 895944; a(4) = 198037530658.

Panels: (a) n <= 46, every step; (b) n <= 10^6 with an inset of a(3)'s four
runs; (c) n <= 2.2*10^11 (every 5000th run corner, from walkpts.c); (d) the five
runs through a(4), simulated exactly from the state after step 198037530299
(probe from walkpts.c).  The local simulations check that the marked points
are passed at exactly the known steps.
Usage: plot_an.py SAMPLES.bin PROBE.txt OUT.png
"""
import sys, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap

SAMPLES, PROBE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
ORANGE, SURF = "#eb6834", "#fcfcfb"
BLUES = LinearSegmentedColormap.from_list("blues", ["#b7d3f6", "#6da7ec", "#2a78d6", "#1c5cab", "#104281"])
UX, UY = (0, 1, 0, -1), (1, 0, -1, 0)
DIRS = ("up", "right", "down", "left")

def is_prime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def local_runs(m0, x, y, h, m1):
    """Exact runs of steps m0+1..m1 from the state after step m0 (heading count h)."""
    runs, cur = [], None
    for n in range(m0 + 1, m1 + 1):
        if is_prime(n): h = (h + 1) % 4; cur = None
        if cur is None:
            cur = {"h": h, "x0": x, "y0": y, "steps": []}; runs.append(cur)
        cur["steps"].append(n)
        x += UX[h] * n; y += UY[h] * n
        cur["x1"], cur["y1"] = x, y
    return runs

def pass_step(r, px, py):
    """Step of run r that passes over (px, py) (start of the run excluded), or None."""
    h = r["h"]
    if UX[h] == 0 and px != r["x0"]: return None
    if UY[h] == 0 and py != r["y0"]: return None
    d = (py - r["y0"]) * UY[h] if UX[h] == 0 else (px - r["x0"]) * UX[h]
    if d <= 0: return None
    tot = 0
    for n in r["steps"]:
        tot += n
        if tot >= d: return n
    return None

def style(ax, unit, uname):
    ax.set_facecolor(SURF)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.set_xlabel(f"x{uname}", color=INK2, fontsize=9); ax.set_ylabel(f"y{uname}", color=INK2, fontsize=9)
    if unit != 1:
        f = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / unit:g}")
        ax.xaxis.set_major_formatter(f); ax.yaxis.set_major_formatter(f)

def path(ax, xs, ys, ns, lw):
    pts = np.column_stack([xs, ys]).astype(float)
    segs = np.stack([pts[:-1], pts[1:]], 1)
    t = np.log10(np.maximum(ns[1:], 1)) / np.log10(max(ns[-1], 10))
    lc = LineCollection(segs, cmap=BLUES, norm=plt.Normalize(0, 1), linewidths=lw, zorder=2)
    lc.set_array(t); ax.add_collection(lc)

def marker(ax, x, y, text, dx=8, dy=8, ha="left"):
    ax.plot(x, y, "o", ms=9, color=ORANGE, mec="white", mew=1.6, zorder=6)
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, fontsize=9, color=INK,
                zorder=7, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.9))

def start(ax):
    ax.plot(0, 0, "s", ms=6, color=INK2, mec="white", mew=1.2, zorder=5)

fig, axs = plt.subplots(2, 2, figsize=(14, 13.5), dpi=150)
fig.patch.set_facecolor("white")

# ---------- (a) n <= 46: every step ----------
ax = axs[0, 0]
x = y = 0; h = 0; XS, YS = [0], [0]
for n in range(1, 47):
    if is_prime(n): h = (h + 1) % 4
    x += UX[h] * n; y += UY[h] * n; XS.append(x); YS.append(y)
path(ax, np.array(XS), np.array(YS), np.arange(47), 2.2)
ax.plot(XS, YS, "o", ms=2.2, color="#1c5cab", zorder=3)
for n in (15, 34, 46):                                        # the three steps through (14, -7)
    ax.plot([XS[n - 1], XS[n]], [YS[n - 1], YS[n]], color="#0d366b", lw=3.2, zorder=4)
for n, (dx, dy) in {15: (10, 18), 34: (16, 6), 46: (-34, -24)}.items():
    ax.annotate(f"step {n}", ((XS[n - 1] + XS[n]) / 2, (YS[n - 1] + YS[n]) / 2), xytext=(dx, dy),
                textcoords="offset points", fontsize=8, color=INK2,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
start(ax)
marker(ax, 14, -7, "a(1) = 34, a(2) = 46\npoint (14, −7): passed by\nsteps 15, 34, 46", dx=12, dy=-40)
ax.set_aspect("equal", adjustable="datalim"); ax.autoscale()
style(ax, 1, "")
ax.set_title("(a)  n ≤ 46: every step", loc="left", fontsize=11, color=INK)

# ---------- (b) n <= 10^6 with inset of a(3) ----------
ax = axs[0, 1]
N = 10**6
sv = np.ones(N + 1, bool); sv[:2] = False
for i in range(2, int(N ** 0.5) + 1):
    if sv[i]: sv[i * i::i] = False
hh = np.cumsum(sv) & 3
nn = np.arange(N + 1)
step = nn.copy(); step[0] = 0
X = np.cumsum(np.where(hh == 1, step, np.where(hh == 3, -step, 0)))
Y = np.cumsum(np.where(hh == 0, step, np.where(hh == 2, -step, 0)))
corner = np.r_[0, np.nonzero(sv[1:])[0], N]                   # run ends (step before each prime) and N
path(ax, X[corner], Y[corner], corner, 0.6)
start(ax)
A3 = (2445644477, -312954769)
ax.plot(*A3, "o", ms=9, color=ORANGE, mec="white", mew=1.6, zorder=6)
ax.annotate("a(3) = 895,944", A3, xytext=(-20, 95), textcoords="offset points", fontsize=9, color=INK, ha="center",
            zorder=7, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.9),
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax.set_aspect("equal", adjustable="datalim"); ax.autoscale()
style(ax, 1e9, " (×10⁹)")
ax.set_title("(b)  n ≤ 10⁶", loc="left", fontsize=11, color=INK)
# inset: the runs around a(3), exact (from the arrays above)
m0 = 895500
runs3 = local_runs(m0, int(X[m0]), int(Y[m0]), int(hh[m0]), 896050)
hits3 = [(pass_step(r, *A3), r) for r in runs3 if pass_step(r, *A3)]
assert [s for s, _ in hits3] == [895577, 895804, 895897, 895944], [s for s, _ in hits3]
ins = ax.inset_axes([0.03, 0.03, 0.44, 0.31])
for r in runs3:
    hit = pass_step(r, *A3) is not None
    ins.plot([r["x0"], r["x1"]], [r["y0"], r["y1"]], color="#0d366b" if hit else "#86b6ef",
             lw=2.4 if hit else 1.0, zorder=4 if hit else 2, solid_capstyle="round")
ins.text(1.04, 0.5, "passes (dark lines):\n" + "\n".join(f"{k}. step {s:,} ({DIRS[r['h']]})" for k, (s, r) in enumerate(hits3, 1)),
         transform=ins.transAxes, fontsize=8, color=INK2, va="center", ha="left")
ins.plot(*A3, "o", ms=8, color=ORANGE, mec="white", mew=1.4, zorder=6)
span = 4.2e7
ins.set_xlim(A3[0] - span, A3[0] + span); ins.set_ylim(A3[1] - 0.7 * span, A3[1] + 0.7 * span)
ins.set_aspect("equal", adjustable="datalim"); ins.set_xticks([]); ins.set_yticks([])
for s in ins.spines.values(): s.set_color(AXIS)
ins.set_facecolor("white")
ins.set_title("around a(3): its four passing runs", fontsize=8, color=INK2)

# ---------- (c) n <= 2.2e11 ----------
ax = axs[1, 0]
rec = np.fromfile(SAMPLES, dtype=np.dtype([("n", "<u8"), ("x", "<f8"), ("y", "<f8")]))
path(ax, rec["x"], rec["y"], rec["n"].astype(float), 0.35)
start(ax)
A4 = (251433657127349842, -158723435588800697)
ax.plot(*A4, "o", ms=9, color=ORANGE, mec="white", mew=1.6, zorder=6)
ax.annotate("a(4) = 198,037,530,658\n(close-up in (d))", A4, xytext=(60, 60), textcoords="offset points", fontsize=9,
            color=INK, zorder=7, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.9),
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax.annotate("start (0, 0): a(1), a(2), a(3) are all\nwithin a speck of it at this scale", (0, 0), xytext=(-40, -150),
            textcoords="offset points", ha="left", fontsize=8.5, color=INK2, zorder=7,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax.set_aspect("equal", adjustable="datalim"); ax.autoscale()
style(ax, 1e17, " (×10¹⁷)")
ax.set_title("(c)  n ≤ 2.2·10¹¹  (every 5000th run corner)", loc="left", fontsize=11, color=INK)

# ---------- (d) the five runs through a(4) ----------
ax = axs[1, 1]
txt = open(PROBE).read()
m = re.search(r"probe (\d+): x (-?\d+) y (-?\d+) heading_count (\d)", txt)
m0, px, py, ph = int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4))
runs4 = local_runs(m0, px, py, ph, 198037530700)
hits4 = [(pass_step(r, *A4), r) for r in runs4 if pass_step(r, *A4)]
assert [s for s, _ in hits4] == [198037530346, 198037530406, 198037530466, 198037530526, 198037530658], [s for s, _ in hits4]
for r in runs4:
    hit = pass_step(r, *A4) is not None
    ax.plot([r["x0"], r["x1"]], [r["y0"], r["y1"]], color="#0d366b" if hit else "#86b6ef",
            lw=3.0 if hit else 1.4, zorder=4 if hit else 2, solid_capstyle="round")
ax.text(0.02, 0.03, "passes over the a(4) point\n(dark lines):\n" +
        "\n".join(f"{k}. step {s:,} ({DIRS[r['h']]})" for k, (s, r) in enumerate(hits4, 1)) +
        "\n\n3 runs on the column\n   x = 251,433,657,127,349,842\n2 runs on the row\n   y = −158,723,435,588,800,697",
        transform=ax.transAxes, fontsize=8, color=INK2, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.4", fc="white", ec=GRID, alpha=0.95), zorder=8)
ax.plot(*A4, "o", ms=11, color=ORANGE, mec="white", mew=1.8, zorder=6)
ax.annotate("a(4)", A4, xytext=(-16, -20), textcoords="offset points", fontsize=10, color=INK, ha="right",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9))
ax.plot(runs4[0]["x0"], runs4[0]["y0"], "s", ms=5, color=INK2, zorder=5)
ax.annotate(f"position after step {m0:,}", (runs4[0]["x0"], runs4[0]["y0"]), xytext=(-6, 8), textcoords="offset points",
            ha="right", fontsize=8, color=INK2, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.9))
ax.set_aspect("equal", adjustable="datalim"); ax.autoscale()
style(ax, 1e13, " (×10¹³)")
ax.set_title(f"(d)  steps {m0 + 1:,} – 198,037,530,700: the five runs through a(4)", loc="left", fontsize=11, color=INK)

fig.suptitle("Prime walk: every n moves n units, a prime first turns 90° clockwise.   "
             "a(k) = first step passing a point already passed k times", x=0.02, ha="left", fontsize=12.5, color=INK)
fig.text(0.02, 0.008, "Path shades from light (early) to dark (late); dark heavy lines are the runs through the marked point; "
         "orange = the points of a(k).\nPanels (b)–(d) recompute the passes exactly (exact integers, Miller–Rabin) and "
         "check them against the known steps; (c) and (d) use exact positions from walkpts.c.", fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0.035, 1, 0.97))
fig.savefig(OUT, facecolor="white")
print("wrote", OUT)
