"""Plot a 90-deg clockwise step-p prime walk up to N, start at origin heading up:
  rule b (default): each non-prime turns 90 deg clockwise, each prime p moves p.
  rule c:           each prime p turns 90 deg clockwise and then moves p;
                    non-primes do nothing (a square spiral).
Only the x and y axes are drawn, plus a dot at each summit: the last x-record before the walk next returns
to x <= 0.  A summit is unconfirmed (open circle) if the walk has not yet
returned by N.  Four panels: the walk up to N and up to three earlier n, since
the early summits are invisible at full scale.
Usage: plot_summits.py N [b|c] [n1 n2 n3]"""
import sys
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["path.simplify"] = False; plt.rcParams["agg.path.chunksize"] = 20000

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**7
args = sys.argv[2:]
RULE = args.pop(0) if args and args[0] in ("b", "c") else "b"
ZOOM = [int(float(a)) for a in args[:3]] if len(args) >= 3 else [200_000, 15_000, 3_000]
sv = np.ones(N + 1, bool); sv[:2] = False
for i in range(2, int(N**0.5) + 1):
    if sv[i]: sv[i*i::i] = False
if RULE == "b":
    nonprime = ~sv; nonprime[0] = False     # n = 1, 4, 6, 8, ... turn; 0 is not part of the walk
    h = np.cumsum(nonprime) & 3
else:
    h = np.cumsum(sv) & 3                   # k-th prime turns first, so heads k mod 4
P = np.nonzero(sv)[0]; hp = h[P]
X = np.cumsum(np.where(hp == 1, P, np.where(hp == 3, -P, 0)))
Y = np.cumsum(np.where(hp == 0, P, np.where(hp == 2, -P, 0)))

summits, best, cand, crossed = [], 0, None, False
for i in range(len(P)):
    if X[i] <= 0: crossed = True
    elif X[i] > best:
        best = X[i]
        if crossed and cand is not None: summits.append(cand)
        cand, crossed = i, False
confirmed = crossed                          # has the last excursion ended?
summits.append(cand)

S = np.array(summits)
fig, axs = plt.subplots(2, 2, figsize=(14, 14), dpi=150)
for ax, M in zip(axs.flat, [N] + ZOOM):
    k = np.searchsorted(P, M, side="right")
    xs, ys = np.concatenate(([0], X[:k])), np.concatenate(([0], Y[:k]))
    for i in range(0, k, 5000):             # chunked: Agg cannot draw one huge path unsimplified
        ax.plot(xs[i:i + 5001], ys[i:i + 5001], color="#185FA5",
                lw=0.35 if k > 10**4 else 0.7, zorder=1)
    Sk = S[P[S] <= M]
    sz = min(30, 150 / max(len(Sk), 1) ** 0.5)
    ax.scatter(X[Sk], Y[Sk], s=sz, color="#eb6834", edgecolor="white" if len(Sk) < 200 else "none",
               linewidth=0.8, zorder=3)
    if M == N and not confirmed:
        ax.scatter(X[S[-1]], Y[S[-1]], s=70, facecolor="none", edgecolor="#eb6834", linewidth=1.2, zorder=3)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_position("zero"); ax.spines[sp].set_color("#2c2c2a")
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.set_aspect("equal", adjustable="datalim")
    ax.ticklabel_format(style="sci", scilimits=(-3, 4))
    ax.tick_params(labelsize=8, colors="#5f5e5a")
    ax.set_title(f"n ≤ {M:,}   ({len(Sk)} summits)", fontsize=11, loc="left")
fig.suptitle({"b": "Turn 90° clockwise at non-primes, step p at primes",
              "c": "At each prime p: turn 90° clockwise, then step p"}[RULE] + "   ·   dots: summits "
             "(last x-record before the walk returns to x ≤ 0)", fontsize=12, x=0.02, ha="left")
fig.tight_layout()
out = f"summits_walk{'' if RULE == 'b' else '_c'}_{N:.0e}.png".replace("+0", "").replace("+", "")
fig.savefig(out, facecolor="white")
if RULE == "c":
    print("summits are exactly the primes p_k with k = 1 mod 4:", np.array_equal(S, np.arange(0, len(P), 4)[:len(S)])
          and len(S) == (len(P) + 3) // 4 - (0 if confirmed else 0))
print(out, f"rule {RULE}:", len(S), "summits, first", [int(P[i]) for i in S[:25]], "last confirmed:", confirmed,
      "end:", (int(X[-1]), int(Y[-1])))
