# One slice of sigma(x) = k*x + c, c < x <= U: the x = Q*y with gcd(y, S) = 1, where S is a product
# of small primes and Q is built from those primes (Q = 1 allowed).  Since sigma(Q*y) = sigma(Q)*sigma(y)
# for such y, this is res_solve_sigma_abc(sigma(Q), k*Q, c, U//Q, coprime_to=S); when U//Q is small
# it is done by brute force instead.  Every x <= U is Q*y for exactly one Q (its S-smooth part), so
# the slices over all Q in s_prefixes(S, U) cover each x <= U exactly once.
# Load after sigma_linear_eq.sage.
SLICE_SMALL = 10^4


def s_prefixes(S, U):
    '''All Q <= U whose prime factors all divide S.'''
    Qs = [ZZ(1)]
    for p in prime_divisors(S):
        Qs = [q * p^e for q in Qs for e in range(ZZ(U).exact_log(p) + 1) if q * p^e <= U]
    return sorted(Qs)


def solve_slice(k, c, U, Q, S):
    V = U // Q
    if V <= SLICE_SMALL:
        ys = [y for y in srange(1, V + 1) if gcd(y, S) == 1 and sigma(Q * y) == k * Q * y + c]
    else:
        ys = [y for y in res_solve_sigma_abc(sigma(Q), k * Q, c, V, refs=False, coprime_to=S, verbose=0)
              if gcd(y, S) == 1]
    xs = sorted(set(Q * y for y in ys if Q * y > c))
    for x in xs:
        assert x <= U and sigma(x) == k * x + c, (k, c, U, Q, S, x)
    return xs
