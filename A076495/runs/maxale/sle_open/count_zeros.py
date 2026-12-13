"""Count the n <= 10000 with no known a(n), from the exhaustive searches and the settle runs.
Run from the repo root: python3 -I runs/maxale/sle_open/count_zeros.py"""
S = "runs/studio/"


def stats(path):
    d = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        w = line.split()
        if int(w[2]):
            d[int(w[0])] = int(w[2])
    return d


A = stats(S + "band2e20_plus_k1.txt")       # least x <= 2e20, all k
B = stats(S + "lpfw_band_a4258_n1e4.txt")   # least x <= 2361183095096696897536, k >= 2
K1 = stats(S + "bf_k1_1e8.txt")             # k = 1, complete for n <= 10^4
C = stats(S + "lpf_2p60_n1e4.txt")          # least x <= 2^60, all k (lpf, another program)
BOUND_A, BOUND_B, BOUND_C = 2 * 10**20, 2361183095096696897536, 2**60
# settled beyond B's bound by sle/Sage runs to the 2^k*p bound (sle_2518, sle_open NOTES, draft section 3)
SETTLED = {2518: 2**51 * 4503599627367977, 4018: 2**43 * 17592186040397,
           6982: 2**39 * 1099511620793, 9822: 2**40 * 2199023245729,
           8326: 2**47 * 281474976702329, 9922: 2**45 * 70368744167741}
bfile = {}
for line in open("results/b076495_ext.txt"):
    if line.strip():
        n, x = map(int, line.split()[:2])
        bfile[n] = x

known, problems, from_b_only = {}, [], []
for n in range(1, 10001):
    b = min([v for v in (B.get(n), K1.get(n)) if v] or [0])
    a, c, s = A.get(n, 0), C.get(n, 0), SETTLED.get(n, 0)
    if a:
        if a > BOUND_A or b != a or c != (a if a <= BOUND_C else 0) or s:
            problems.append((n, a, b, c, s))
        known[n] = a
    elif b:
        if b <= BOUND_A or c or s:
            problems.append((n, a, b, c, s))
        known[n] = b
        from_b_only.append(n)
    elif s:
        if s <= BOUND_B or c:
            problems.append((n, a, b, c, s))
        known[n] = s
    elif c:
        problems.append((n, a, b, c, s))
for n, x in bfile.items():
    if known.get(n, 0) != x:
        problems.append(("b-file", n, x, known.get(n, 0)))
zeros = [n for n in range(1, 10001) if n not in known]
print("b-file lines:", len(bfile), "n =", min(bfile), "..", max(bfile))
print("known n <= 10000:", len(known))
print("from B only (2e20 < x <= 2.36e21):", from_b_only)
print("settled by sle/Sage beyond B:", sorted(SETTLED))
print("zeros:", len(zeros), zeros)
print("problems:", problems or "none")
