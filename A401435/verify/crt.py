#!/usr/bin/env python3
"""Put the residues of a term of A401435 together (Chinese remainder theorem).

a401435 -M P n, -W 64 n and -W 128 n print lines of the form

    a(15) mod 2305843009213693951 = 123456789
    a(15) mod 2^128 = 123456789

(also "a(15) by the transpose count (-T) mod ... = ...").  Give this script the
logs of such runs: for every n it combines the residues it finds and prints
the smallest number that has all of them.  That number is a(n) if the product
of the moduli exceeds a(n).  Two checks come for free:

  * the same modulus twice (two runs, or a count and its -T check) must show
    the same residue;
  * with more moduli than needed, the number found is far below the product of
    the moduli, which a wrong residue would spoil (it would give a number of
    about the size of the product).  The script prints both sizes.

usage: crt.py LOG [LOG ...]        (or the lines on standard input)
"""
import re, sys
from math import gcd, log2

LINE = re.compile(r'^a\((\d+)\)(?: by the transpose count \(-T\))? mod (2\^\d+|\d+) = (\d+)\s*$')

def modulus(s):
    return 2 ** int(s[2:]) if s.startswith('2^') else int(s)

def name_of(q):
    return '2^%d' % (q.bit_length() - 1) if q & (q - 1) == 0 else str(q)

def crt(pairs):
    """pairs: [(modulus, residue)], pairwise coprime -> (product, smallest solution)"""
    m, x = 1, 0
    for q, r in pairs:
        if gcd(m, q) != 1:
            raise ValueError('moduli %d and %d are not coprime' % (m, q))
        x += m * ((r - x) * pow(m, -1, q) % q)
        m *= q
    return m, x % m

def main():
    lines = []
    if len(sys.argv) > 1:
        for name in sys.argv[1:]:
            with open(name) as f:
                lines += [(name, l) for l in f]
    else:
        lines = [('stdin', l) for l in sys.stdin]
    found, bad = {}, False            # n -> {modulus: (residue, where)}
    for name, l in lines:
        mt = LINE.match(l.strip())
        if not mt:
            continue
        n, q, r = int(mt.group(1)), modulus(mt.group(2)), int(mt.group(3))
        old = found.setdefault(n, {}).get(q)
        if old is not None and old[0] != r:
            print('n = %d: modulus %s has residue %d in %s but %d in %s  DISAGREE' % (n, mt.group(2), old[0], old[1], r, name))
            bad = True
        elif old is not None:
            print('n = %d: modulus %s has the same residue in %s and %s' % (n, mt.group(2), old[1], name))
        else:
            found[n][q] = (r, name)
    if not found:
        sys.exit('no lines of the form "a(n) mod M = R" found')
    for n in sorted(found):
        res = dict((q, r) for q, (r, _) in found[n].items())
        for q in sorted(res):             # a modulus that divides another one (2^64 and 2^128): compare, keep the larger
            for q2 in sorted(res):
                if q in res and q2 in res and q < q2 and q2 % q == 0:
                    same = res[q2] % q == res[q]
                    print('n = %d: the residues modulo %s and %s %s' % (n, name_of(q), name_of(q2), 'agree' if same else 'DISAGREE'))
                    bad = bad or not same
                    del res[q]
        pairs = sorted(res.items())
        m, x = crt(pairs)
        print('n = %d: %d moduli (%s), product about 2^%.1f' % (n, len(pairs), ', '.join(name_of(q) for q, _ in pairs), log2(m)))
        print('  smallest number with these residues: %d  (%d digits, %d bits)' % (x, len(str(x)), x.bit_length()))
        if len(pairs) > 1:                # leave out one modulus at a time: the answer should not change
            for q, r in pairs:
                m2, x2 = crt([p for p in pairs if p[0] != q])
                print('  without %s: %s' % (name_of(q), 'the same number' if x2 == x else
                                            'a different number (the other moduli alone do not reach it, or a residue is wrong)'))
        spare = m.bit_length() - x.bit_length()
        print('  the product of the moduli has %d bits more than the number%s' % (spare, '' if spare >= 20 else ': TOO FEW to be sure that the number is a(n) itself'))
    return 1 if bad else 0

if __name__ == '__main__':
    sys.exit(main())
