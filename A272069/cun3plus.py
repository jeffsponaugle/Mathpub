"""Parse Wagstaff's Cunningham table 3+ (3^n+1, n<=900) and decide, for odd n,
whether 3^n+1 is a sum of two squares (SOS), using only the factors in the table.

Usage: python3 -I cun3plus.py <pmain.txt> [extra_factors.txt]
extra_factors.txt: lines "n factor" (newer factors, e.g. from page149) that are
added to the table entry for n.
"""
import re, sys, random
from math import gcd

def is_prp(n, rounds=12):
    if n < 2: return False
    small = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
    for p in small:
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    rng = random.Random(12345)
    bases = small[:8] + [rng.randrange(2, n - 1) for _ in range(rounds)]
    for a in bases:
        a %= n
        if a in (0, 1, n - 1): continue
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def read_table(path):
    lines = open(path, encoding='latin-1').read().split('\n')
    start = next(i for i, l in enumerate(lines) if 'Table 3+' in l)
    end = next(i for i, l in enumerate(lines) if i > start and 'Table 5-' in l)
    body = lines[start:end]
    # join backslash continuations (digits continue on next line)
    joined, buf = [], ''
    for l in body:
        if l.rstrip().endswith('\\'):
            buf += l.rstrip()[:-1] if not buf else l.strip()[:-1]
            continue
        if buf:
            joined.append(buf + l.strip()); buf = ''
        else:
            joined.append(l.rstrip())
    entries = {}          # n -> {'': text, 'L': text, 'M': text}
    cur_n, cur_part = None, None
    for l in joined:
        m = re.match(r'^\s+(\d+)\s+(.*)$', l)
        # entries are consecutive n = 1, 2, 3, ...; anything else is a continuation
        if m and int(m.group(1)) == (cur_n or 0) + 1:
            cur_n, cur_part = int(m.group(1)), ''
            entries[cur_n] = {'': m.group(2)}
            continue
        m = re.match(r'^\s+([LM])\s+(.*)$', l)
        if m and cur_n is not None:
            cur_part = m.group(1)
            entries[cur_n][cur_part] = m.group(2)
            continue
        if cur_n is not None and re.match(r'^\s+[.\d]', l):
            entries[cur_n][cur_part] += ' ' + l.strip()
    return entries

def parse_factors(text):
    text = re.sub(r'\([^)]*\)', ' ', text)      # drop algebraic-factor list
    primes, tails = [], []
    for tok in re.split(r'[.\s]+', text):
        if not tok or tok in ('L', 'M'): continue
        tok = tok.rstrip('*')
        m = re.fullmatch(r'([PC])(\d+)', tok)
        if m: tails.append((m.group(1), int(m.group(2)))); continue
        m = re.fullmatch(r'(\d+)(?:\^(\d+))?', tok)
        if m: primes.append(int(m.group(1))); continue
        raise ValueError('bad token %r in %r' % (tok, text))
    return primes, tails

def mobius(n):
    res, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0: return 0
            res = -res
        p += 1
    return -res if n > 1 else res

def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]

def phi2d(d):
    """Phi_{2d}(3) for odd d."""
    num = den = 1
    for e in divisors(d):
        mu = mobius(d // e)
        if mu == 1: num *= 3**e + 1
        elif mu == -1: den *= 3**e + 1
    assert num % den == 0
    return num // den

def strip(x, primes):
    for q in primes:
        while x % q == 0: x //= q
    return x

def analyse(n, entries):
    """Return (verdict, info) for odd n, using table entries for all d | n."""
    N = 3**n + 1
    known = set()
    parts = []   # (d, part_label, tail_type, tail_digits)
    for d in divisors(n):
        ent = entries[d]
        for part, txt in ent.items():
            pr, tl = parse_factors(txt)
            known.update(pr)
            for t in tl: parts.append((d, part, t[0], t[1]))
    known.discard(2)
    for q in known:
        assert is_prp(q), (n, q)
    # valuations of known primes in N
    vals, R = {}, N
    while R % 2 == 0: R //= 2
    for q in sorted(known):
        v = 0
        while R % q == 0: R //= q; v += 1
        if v: vals[q] = v
    assert set(vals) == known, (n, known - set(vals))
    # reconstruct each abbreviated tail
    tails = []
    for d, part, typ, dig in parts:
        X = phi2d(d)
        if part in ('L', 'M'):
            h = d // 3; k = (h + 1) // 2
            LM = 3**h - 3**k + 1 if part == 'L' else 3**h + 3**k + 1
            X = gcd(X, LM)
        X = strip(X, known | {2})
        assert len(str(X)) == dig, (n, d, part, typ, dig, len(str(X)))
        tails.append((d, part, typ, X))
    prod = 1
    for t in tails: prod *= t[3]
    assert prod == R, (n, 'tail product mismatch')
    bad = [q for q, v in vals.items() if q % 4 == 3 and v % 2 == 1]
    if bad:
        return 'NO', 'known factor %d (%d digits) = 3 mod 4' % (min(bad), len(str(min(bad))))
    comp = []
    for d, part, typ, X in tails:
        if typ == 'P':
            assert is_prp(X), (n, d, 'P tail not PRP')
            if X % 4 == 3:
                return 'NO', 'prime tail P%d = 3 mod 4 (from d=%d)' % (len(str(X)), d)
        else:
            assert not is_prp(X), (n, d, 'C tail is PRP?')
            comp.append((d, part, X))
    if not comp:
        return 'YES', 'fully factored, all odd prime factors = 1 mod 4 (or even power)'
    cp = 1
    for c in comp: cp *= c[2]
    if cp % 4 == 3:
        return 'NO', 'composite part = 3 mod 4'
    desc = ', '.join('C%d (from 3^%d+1%s)' % (len(str(X)), d, part) for d, part, X in comp)
    return 'OPEN', 'all known factors = 1 mod 4; unfactored ' + desc

def main():
    entries = read_table(sys.argv[1])
    if len(sys.argv) > 2:
        # lines "n OLDTAIL NEWTEXT", e.g. "709 C327 30154...099.P168"
        for line in open(sys.argv[2]):
            if line.strip() and not line.startswith('#'):
                n, old, new = line.split()[:3]
                txt = entries[int(n)]['']
                assert old in txt, (n, old)
                entries[int(n)][''] = txt.replace(old, new)
    lo = 1; hi = 900
    res = {}
    for n in range(lo, hi + 1, 2):
        try:
            res[n] = analyse(n, entries)
        except AssertionError as e:
            res[n] = ('ERR', repr(e))
    return res

if __name__ == '__main__':
    res = main()
    for n, (v, info) in res.items():
        if n % 4 == 1 or v in ('YES', 'OPEN', 'ERR'):
            print('%4d %-4s %s' % (n, v, info))
