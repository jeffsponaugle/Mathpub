#!/usr/bin/env python3
"""Singular series for r(n) = #{p<=q<=r prime : p^3+q^3+r^3 = n} (pure Python).
sigma_l(n) = l^k * #{units a,b,c mod l^k : a^3+b^3+c^3 = n} / phi(l^k)^3 ; depends on n mod l (mod 9 for l=3).
For l = 1 mod 3 it is constant on n = 0 and on each of the 3 cubic cosets (Gauss periods eta_j):
  sigma(0) = 1 + sum_j eta_j^3 / |H|^2 ,  sigma(n in C_k) = 1 + sum_j eta_j^3 eta_{j+k} / |H|^3."""
import math

def primes(L):
    s = bytearray([1]) * (L + 1); s[0] = s[1] = 0
    for i in range(2, int(L ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, L + 1, i)))
    return [i for i in range(L + 1) if s[i]]

def local(l):
    """returns (kind, data): l=2,3 explicit tables; l=2 mod 3 (s0, s1); l=1 mod 3 (s0, [s_C0,s_C1,s_C2], e, ge)"""
    if l == 2: return ("tab", 2, [0.0, 2.0])
    if l == 3:
        t = [0.0] * 9
        for r in (1, 8): t[r] = 27 / 8
        for r in (3, 6): t[r] = 9 / 8
        return ("tab", 9, t)
    if l % 3 == 2:
        return ("two", 1 - 1 / (l - 1) ** 2, 1 + 1 / (l - 1) ** 3)
    e = (l - 1) // 3
    g = next(a for a in range(2, l) if pow(a, e, l) != 1)
    tw = 2 * math.pi / l
    cubes = [pow(x, 3, l) for x in range(1, l)]
    eta0 = sum(math.cos(tw * c) for c in cubes) / 3
    eta1 = sum(math.cos(tw * (g * c % l)) for c in cubes) / 3
    eta = [eta0, eta1, -1 - eta0 - eta1]
    H = (l - 1) / 3
    s0 = 1 + sum(x ** 3 for x in eta) / H ** 2
    sk = [1 + sum(eta[j] ** 3 * eta[(j + k) % 3] for j in range(3)) / H ** 3 for k in range(3)]
    return ("one", s0, sk, e, pow(g, e, l))

def tables(L):
    return {l: local(l) for l in primes(L)}

def dist(l, t):
    """list of (prob, sigma)"""
    if t[0] == "tab":
        q, tab = t[1], t[2]; return [(1 / q, s) for s in tab]
    if t[0] == "two":
        return [(1 / l, t[1]), ((l - 1) / l, t[2])]
    H = (l - 1) / 3
    return [(1 / l, t[1])] + [(H / l, s) for s in t[2]]

def moments(T, mmax):
    M = [1.0] * (mmax + 1)
    for l, t in T.items():
        d = dist(l, t)
        for m in range(mmax + 1):
            M[m] *= sum(p * s ** m for p, s in d)
    return M

def sig(n, l, t):
    if t[0] == "tab": return t[2][n % t[1]]
    r = n % l
    if t[0] == "two": return t[1] if r == 0 else t[2]
    if r == 0: return t[1]
    c = pow(r, t[3], l)
    k = 0 if c == 1 else (1 if c == t[4] else 2)
    return t[2][k]

def S(n, T):
    s = 1.0
    for l, t in T.items():
        s *= sig(n, l, t)
    return s

if __name__ == "__main__":
    import time
    for L in (100, 1000, 10000, 30000):
        t0 = time.time(); T = tables(L); M = moments(T, 12)
        print(f"L={L:6d} ({time.time()-t0:.1f}s) M_m:", " ".join(f"{x:.3e}" for x in M[1:]))
    T = tables(1000)
    for l in (2, 3, 7, 13, 19, 31, 37, 43, 61, 67, 73, 79, 97, 103, 109, 127, 139):
        d = dist(l, T[l])
        mx = max(s for p, s in d)
        print(f"l={l:4d} sigma(0)={T[l][1] if T[l][0]!='tab' else T[l][2][0]:.3f} max={mx:.3f}  E6={sum(p*s**6 for p,s in d):8.3f}  E7={sum(p*s**7 for p,s in d):8.3f}")
