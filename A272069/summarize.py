import re, sys
from math import log10
tab = {}
for l in open(sys.argv[1]):            # Cunningham-table status, n <= 900
    n, v, info = l.split(None, 2); tab[int(n)] = (v, info.strip(), 'Cunningham tables + page 149')
for l in open(sys.argv[2]):            # FactorDB status
    n, v, info = l.split(None, 2); n = int(n)
    if n in tab: assert tab[n][0] == v, (n, tab[n], v)   # sources must agree
    else: tab[n] = (v, info.strip(), 'FactorDB')
print('# Odd n <= 2000 that could be terms of A272069 (terms, plus every candidate from 709 on: primes = 1 mod 4 and composites 1405, 1937), status Nov 2026')
print('# n  status  SNFS-difficulty(3^n+1)  detail  [source]')
for n in sorted(tab):
    v, info, src = tab[n]
    isprime = n > 1 and all(n % q for q in range(2, int(n**.5) + 1))
    if n % 4 != 1: continue
    if not (v == 'YES' or (isprime and n >= 709) or n in (1405, 1937)): continue
    if n < 761 and v == 'NO' and n != 709: continue
    print('%5d  %-4s  %5.0f  %s  [%s]' % (n, v, n*log10(3), info, src))
