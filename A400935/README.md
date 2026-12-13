# A400935 Local Extender

Fast, self-contained local tool for computing and extending [OEIS A400935](https://oeis.org/A400935) (and [OEIS A116294](https://oeis.org/A116294)) with mathematically proved completeness and independent term-by-term verification.

## Background

- **A400935**: Numbers $N$ whose decimal digits are the concatenation of two consecutive positive integers $a$ and $a+1$, and which are also pronic numbers $N = b(b+1)$.
- **A116294**: The corresponding $b$ values, so $\text{A400935}(n) = \text{A116294}(n)\cdot(\text{A116294}(n)+1)$.

If $a+1$ has $d$ decimal digits ($10^{d-1} \le a+1 < 10^d$, with $a \ge 1$), then:
$$N = a \cdot 10^d + (a + 1) = a(10^d + 1) + 1 = b(b + 1)$$
$$\iff b^2 + b - 1 \equiv 0 \pmod{10^d + 1} \iff (2b + 1)^2 \equiv 5 \pmod{10^d + 1}.$$

Key properties exploited by [`extend_a400935.py`](extend_a400935.py):

1. **Exactness & Disjointness**: Every valid $b$ satisfies $1 \le b \le 10^d - 2 < 10^d + 1$, and the $N$-intervals for distinct $d$ are strictly disjoint and increasing in $d$. Exhaustively solving $d = 1, 2, \dots, D$ yields a complete, strictly sorted prefix of the sequence.
2. **Quadratic Reciprocity Filter**: Since $10^d + 1$ is odd and coprime to $5$, solutions exist if and only if every prime $p \mid (10^d + 1)$ satisfies $p \equiv \pm 1 \pmod 5$. A single proved prime witness $p \equiv 2, 3 \pmod 5$ eliminates $d$ (and all odd multiples of $d$ with the same $2$-adic valuation).
3. **Cyclotomic & Aurifeuillean Decomposition**:
   - For $d = 2^k m$ ($m$ odd), $10^d + 1 = \prod_{r \mid m} \Phi_{2^{k+1} r}(10)$.
   - For $n = 20m$ ($m$ odd), $\Phi_n(10) \mid \Phi_{20}(10^m) = (P - Q)(P + Q)$ splits algebraically in half before factoring, where $x = 10^m$, $y = 10^{(m+1)/2}$, $P = x^4 + 5x^3 + 7x^2 + 5x + 1$, and $Q = y(x^3 + 2x^2 + 2x + 1)$.
4. **Staged Parallel Factoring + Verifiable Cache**: Uses PARI/GP (`gp`) in staged passes (trial division $\to$ Pollard-Rho/SQUFOF/first-stage ECM $\to$ full ECM $\to$ MPQS) across parallel workers, proving every prime via `isprime()` (APR-CL/ECPP) and persisting results to `factor_cache.json`.
5. **Independent Python Verification**: Solves mod each prime power via Tonelli–Shanks + Hensel lifting, combines via CRT, asserts $\prod p^e = 10^d + 1$, asserts $b(b+1) = a\cdot 10^d + (a+1)$, and asserts `str(N) == f"{a}{a+1}"`.

## Requirements

- Python 3.10+
- PARI/GP (`gp`) on `PATH` (e.g. `brew install pari`)

## Usage

```bash
# Exhaustively solve up to d=90 (3,694 terms in ~1 second)
python3 extend_a400935.py --max-d 90

# Push further (uses persistent factor_cache.json so progress resumes cleanly)
python3 extend_a400935.py --max-d 110 --workers 8

# Cap output b-files to e.g. 2,500 terms (useful for OEIS b-file size limits)
python3 extend_a400935.py --max-d 90 --limit 2500
```

Outputs:
- `b400935.txt` — standard OEIS b-file for A400935
- `b116294.txt` — standard OEIS b-file for A116294
- `factor_cache.json` — verifiable cache of proved factorizations / bad-prime witnesses for $\Phi_n(10)$
