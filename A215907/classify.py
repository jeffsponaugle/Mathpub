"""Classify odd n < N: is Lucas L(n) a sum of two squares?
Uses Blair Kelly's lucas.txt (algebraic/primitive/Aurifeuillian format).
Output per odd n: status in {T (term), N (not term), U (undetermined)}."""
import re, sys, random

path = sys.argv[1]
N = int(sys.argv[2]) if len(sys.argv) > 2 else 10000

lines = {}
for ln in open(path):
    m = re.match(r'^L(\d+)([AB]?)\s+(?:\(([^)]*)\)\s*)?(\S+)\s*$', ln)
    if m:
        lines[(int(m.group(1)), m.group(2))] = m.group(4)

F = [0, 1]; L = [2, 1]
for i in range(2, N + 2):
    F.append(F[-1] + F[-2]); L.append(L[-1] + L[-2])

def mr(n, k=8):
    if n < 4: return n in (2, 3)
    if n % 2 == 0: return False
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in [2, 3, 5, 7, 11, 13, 17, 19][:k]:
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

primes_of = {}   # n -> set of primes appearing on lines L n, L nA, L nB
comps_of = {}    # n -> list of composite cofactors
divs = lambda n: [d for d in range(1, n + 1) if n % d == 0]

def known_primes(n):
    s = set()
    for d in divs(n):
        if d < n: s |= primes_of.get(d, set())
    return s

for n in range(3, N, 2):
    if (n, '') not in lines: continue
    primes_of[n] = set(); comps_of[n] = []
    kp = known_primes(n)
    parts = [('', L[n])]
    if lines[(n, '')] == 'A.B':
        k = n // 5
        parts = [('A', 5*F[k]**2 - 5*F[k] + 1), ('B', 5*F[k]**2 + 5*F[k] + 1)]
    for tag, V in parts:
        if tag == '':
            pass
        toks = lines[(n, tag)].split('.')
        for p in kp:
            while V % p == 0: V //= p
        for d in divs(n):
            if d < n:
                for c in comps_of.get(d, []):
                    while V % c == 0: V //= c
        for t in toks[:-1]:
            p = int(t.rstrip('*'))
            assert V % p == 0 or p in kp, (n, tag, t)
            primes_of[n].add(p)
            while V % p == 0: V //= p
        last = toks[-1]
        kind, nd = last[0], int(last[1:])
        if V == 1 and kind == 'P':   # last prime repeats an earlier one (e.g. L3 = 2.2)
            continue
        assert len(str(V)) == nd, (n, tag, last, len(str(V)))
        if kind == 'P':
            assert mr(V, 3), (n, tag)
            primes_of[n].add(V)
        else:
            assert not mr(V, 1), (n, tag)
            comps_of[n].append(V)

out = []
for n in range(1, N, 2):
    if n == 1:
        out.append((1, 'T', '')); continue
    if (n, '') not in lines: break
    V = L[n]; bad = False
    ps = set(); cs = []
    for d in divs(n):
        if d > 1:
            ps |= primes_of[d]; cs += comps_of[d]
    for p in ps:
        e = 0
        while V % p == 0: V //= p; e += 1
        if p % 4 == 3 and e % 2 == 1: bad = True
    # V is now the product of composite cofactors (possibly with shared primes)
    if bad:
        out.append((n, 'N', 'known p=3 mod 4 to odd power'))
    elif V == 1:
        out.append((n, 'T', 'fully factored'))
    elif V % 4 == 3:
        out.append((n, 'N', 'unfactored cofactor = 3 mod 4'))
    else:
        out.append((n, 'U', 'cofactors ' + ','.join('C%d' % len(str(c)) for c in cs)))

for n, s, why in out:
    print(n, s, why)
