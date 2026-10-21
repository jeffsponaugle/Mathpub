import sys
def load(fn):
    d = {}
    for line in open(fn):
        k, _, v = line.partition(':')
        d[k.strip()] = set(int(x) for x in v.split())
    return d
B, T = load(sys.argv[1]), load(sys.argv[2])
fam = {'1 2 12': 6, '1 2 56': 28}   # infinite families M*p (p prime not dividing M)
def isprime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True
bad = 0
for k in B:
    b = B[k]
    if k in fam:
        M = fam[k]
        b = {n for n in b if not (n % M == 0 and isprime(n // M) and M % (n // M) != 0)}
    t = T.get(k, set())
    if b != t:
        bad += 1
        print("MISMATCH", k, "brute-only:", sorted(b - t)[:20], "tree-only:", sorted(t - b)[:20])
print("cases:", len(B), "mismatches:", bad)
