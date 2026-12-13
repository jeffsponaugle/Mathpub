# Computer-assisted proof that every trajectory of f(n) = n + A396771(n)
# (second-smallest non-divisor) merges with the trajectory of 1 (A140485).
M = 840  # lcm(1..8)

def s_true(n):
    c = 0; k = 2
    while True:
        if n % k:
            c += 1
            if c == 2: return k
        k += 1

def s_mod(r):          # second non-divisor if it is <= 8 (then determined by r mod 840)
    c = 0
    for k in range(2, 9):
        if r % k:
            c += 1
            if c == 2: return k
    return None        # "special": at most one of 2..8 fails to divide r

succ = {r: (r + s_mod(r)) % M for r in range(M) if s_mod(r) is not None}
special = [r for r in range(M) if s_mod(r) is None]
print("special residues mod 840:", special, " all = 0 mod 12:", all(r % 12 == 0 for r in special))

# (1) non-special residues are closed under succ
print("non-special closed under succ:", all(succ[r] in succ for r in succ))

# trunk
a = [None, 1]
while len(a) < 3000: a.append(a[-1] + s_true(a[-1]))
C = {a[n] % M for n in range(10, 10 + 196)}
print("a(10) =", a[10], "; |C| =", len(C), "; C closed:", all(succ[r] in C for r in C))
print("a(n+196)=a(n)+840 for 10<=n<2700:", all(a[n + 196] == a[n] + 840 for n in range(10, 2700)))
print("a(n+98)=a(n)+420  for 10<=n<2800:", all(a[n + 98] == a[n] + 420 for n in range(10, 2800)))

# (2) every non-special residue reaches C; max distance
D = 0
for r in succ:
    x, d = r, 0
    while x not in C:
        x = succ[x]; d += 1
        assert d < 10000
    D = max(D, d)
print("every non-special residue reaches C; max steps D =", D)

# (3) second non-divisor is never divisible by 12 (it is a prime power or 2*odd prime power)
print("s(n) % 12 != 0 for n < 10^6:", all(s_true(n) % 12 for n in range(1, 10**6)))

# (4) check n < 10^6 directly: steps until the trajectory hits the trunk
#     (trunk membership via periodicity: for v >= a(10), v on trunk iff v mod 840 in C)
first9 = set(a[1:10])
def on_trunk(v): return v in first9 or (v >= a[10] and v % M in C)
worst = (0, 0)
for n in range(1, 10**6):
    x, d = n, 0
    while not on_trunk(x):
        x += s_true(x); d += 1
    worst = max(worst, (d, n))
print("max steps to reach trunk for n < 10^6: %d (n=%d)" % worst)
