"""Heuristic: how likely is the smallest unused prime q0 to survive until a(n) passes q0^3?

Model: every coprime composite c tested at step k is the winner with probability
rho_k = B_k / ln P_k, where B_k = prod_{p | P_k} p/(p-1) (P + c is automatically
coprime to every prime dividing P). q0 is used exactly when a tested multiple
q0*m (m an unused prime) wins. So the expected number of 'hits' on q0 over a
stretch is Lambda = sum over q0-multiples tested of rho_k, and
P(q0 survives the stretch) ~ exp(-Lambda).

Part 1 checks the model on the data: for every completed epoch (q0 waiting until
used), Lambda over the epoch should look like an Exp(1) sample (mean ~1).
Part 2 projects forward from several points n0: Lambda needed for q0 to be
skipped all the way from a(n0) to q0^3 (a(n) extrapolated as a power of n).
"""
import csv, math, sys, bisect

rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")]
A = [int(r["a(n)"]) for r in rows]
F = [[int(p) for p in r["factors"].split("*")] for r in rows]
Q = [int(r["q0_before"]) for r in rows]
N = len(A)

LIM = 3_000_000
sv = bytearray([1]) * (LIM + 1); sv[0] = sv[1] = 0
for i in range(2, int(LIM ** .5) + 1):
    if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
primes = [i for i in range(LIM + 1) if sv[i]]

# per-step state before step k (0-based index k means term n = k+1)
lnP, B, used = [], [], set()
lp, b = 0.0, 1.0
for k in range(N):
    lnP.append(lp); B.append(b)
    for p in set(F[k]):
        used.add(p); b *= p / (p - 1)
    lp += math.log(A[k])

# Part 1: Lambda per epoch, from the actual windows
used = set(); epochs = []; cur = None
for k in range(N):
    q0 = Q[k]; lo = A[k - 1] if k else 0; hi = A[k]
    rho = B[k] / max(lnP[k], 1e-9) if k else 1.0
    if cur is None or cur["q0"] != q0:
        cur = {"q0": q0, "start": k + 1, "lam": 0.0, "a0": lo}; epochs.append(cur)
    # unused primes m >= q0 with lo < q0*m <= hi
    i = bisect.bisect_right(primes, lo // q0); j = bisect.bisect_right(primes, hi // q0)
    assert hi // q0 <= LIM
    hits = sum(1 for m in primes[i:j] if m >= q0 and m not in used)
    cur["lam"] += min(rho, 1.0) * hits
    cur["end"] = k + 1; cur["a1"] = hi
    for p in F[k]: used.add(p)
done = [e for e in epochs if A[e["end"] - 1] % e["q0"] == 0]
ongoing = [e for e in epochs if e not in done]
lams = sorted(e["lam"] for e in done if e["start"] >= 10)
print(f"completed epochs (start n >= 10): {len(lams)}; Lambda mean {sum(lams)/len(lams):.2f}, "
      f"median {lams[len(lams)//2]:.2f}, max {lams[-1]:.2f}   (Exp(1): mean 1, median 0.69)")
for e in ongoing:
    print(f"ongoing: q0={e['q0']} since n={e['start']} (now n={e['end']}), Lambda so far {e['lam']:.2f}")
big = sorted((e for e in epochs if e["start"] >= 10), key=lambda e: -(e["end"] - e["start"]))[:5]
for e in sorted(big, key=lambda e: e["start"]):
    print(f"  long wait: q0={e['q0']:>6} n={e['start']}..{e['end']} ({e['end']-e['start']+1} steps), Lambda {e['lam']:.2f}")

# Part 2: projection from n0 to q0^3
def project(n0, fit_from):
    k0 = n0 - 1
    q0 = Q[n0] if n0 < N else None
    if q0 is None:  # smallest unused prime after the last term
        u = set(p for f in F for p in f); q0 = next(p for p in primes if p not in u)
    kappa = math.log(A[k0] / A[fit_from - 1]) / math.log(n0 / fit_from)
    a_prev, lp, b, lam = A[k0], lnP[k0] + math.log(A[k0]), B[k0], 0.0
    target = q0 ** 3; k = n0
    while True:
        k += 1
        a = A[k0] * (k / n0) ** kappa
        top = min(a, target)
        lam += (b / lp) * (top - a_prev) / (q0 * math.log(top / q0))
        if a >= target: break
        lp += math.log(a); a_prev = a
    return q0, kappa, k, lam

print("\nforward projection: expected hits on q0 if it stayed unused until a(n) = q0^3")
for n0, ff in [(40, 20), (100, 50), (335, 168), (1000, 500), (N, N // 2)]:
    q0, kappa, kend, lam = project(n0, ff)
    print(f"  from n={n0:>5}: q0={q0:>6}, growth exponent {kappa:.2f}, would reach q0^3 near n={kend:>8,}; "
          f"Lambda = {lam:8.1f}  -> P(skip) ~ e^-{lam:.0f}")
