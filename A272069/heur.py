from math import log, exp
import itertools
# --- SNFS relative cost, L_N[1/3, (32/9)^(1/3)], N = 10^D
def L(D, c=(32/9)**(1/3)):
    lnN = D*log(10); return exp(c * lnN**(1/3) * log(lnN)**(2/3))
ref = {'3,709+ (NFS@Home 2026)': 709*log(3)/log(10), '2,1193- (Bos-Kleinjung-Lenstra)': 1193*log(2)/log(10),
       '2,1277- (Lu, 2026)': 1277*log(2)/log(10)}
for p in (769, 821, 877):
    D = p*log(3)/log(10)
    print('3,%d+  SNFS difficulty %.1f  ' % (p, D) + '  '.join('%.1fx %s' % (L(D)/L(d), k.split()[0]) for k, d in ref.items()))
for k, d in ref.items(): print('  ref', k, 'difficulty %.1f' % d)
# --- P(cofactor C (D digits, no factor < 10^y) is a product of primes = 1 mod 4 | composite, product = 1 mod 4)
def Jk(u, k, steps=400):
    # (1/k!) * integral over simplex sum t_i = 1, t_i >= 1/u of prod 1/t_i   (numeric, k<=4)
    a = 1/u
    if k == 1: return 1.0
    if k == 2: return log(u-1)
    h = (1-k*a)/steps
    tot = 0.0
    if k == 3:
        for i in range(steps):
            t1 = a + (i+.5)*h
            for j in range(steps):
                t2 = a + (j+.5)*h
                t3 = 1-t1-t2
                if t3 >= a: tot += 1/(t1*t2*t3)
        return tot*h*h/6
    if k == 4:
        s = steps//4; h = (1-k*a)/s
        for i in range(s):
            t1 = a+(i+.5)*h
            for j in range(s):
                t2 = a+(j+.5)*h
                for l in range(s):
                    t3 = a+(l+.5)*h; t4 = 1-t1-t2-t3
                    if t4 >= a: tot += 1/(t1*t2*t3*t4)
        return tot*h**3/24
for D in (321, 319, 418):
    for y in (50, 60, 65):
        u = D/y
        J = [Jk(u, k) for k in (1, 2, 3, 4)]
        S = sum(J); P = [j/S for j in J]
        yes = sum(P[k-1]*2**(1-k) for k in (2, 3, 4)) / sum(P[1:])
        print('C%d, ECM-clean to 10^%d: P(k=1..4)=%s  P(term | composite)=%.2f' % (D, y, ['%.2f' % x for x in P], yes))
# --- expected count of prime terms in (a, b] using density ~ c*sqrt(ln 2p / (p ln 3)) over primes p = 1 mod 4, c fitted to p<=761
def primes(n):
    s = bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2, int(n**.5)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
P = [p for p in primes(100000) if p % 4 == 1]
dens = lambda p: (log(2*p)/(p*log(3)))**.5
c = 10 / sum(dens(p) for p in P if p <= 761)
print('fitted c = %.2f (10 prime terms <= 761)' % c)
for a, b in ((761, 1000), (761, 2000), (761, 10000), (761, 81761)):
    print('expected prime terms in (%d, %d]: %.1f' % (a, b, c*sum(dens(p) for p in P if a < p <= b)))
