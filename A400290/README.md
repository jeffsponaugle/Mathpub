# A400289 / A400290: extension

A400289: bases b such that the base-b digits of prime(b\*x+y) are the reversal of the base-b
digits of prime(b\*y+x) for some 0 < x < y < b.
A400290: the least such index b\*x+y, for b = A400289(n).

## Files

| file | contents |
|---|---|
| `a400290.c` | fast search (primesieve + OpenMP); `./a400290 [Bmin] Bmax` prints `b index x y digits` |
| `ref.c` | brute force straight from the definition, with a table of all primes up to prime(Bmax^2) |
| `ref_stream.c` | brute force for single bases, streaming the primes (no tables); counts all solutions |
| `verify.c` | recomputes prime(b\*x+y), prime(b\*y+x) with primecount and checks the reversal |
| `make_bfiles.py` | writes `b400289.txt`, `b400290.txt`, `a400290_table.txt` |
| `build.sh` | builds everything (macOS, Homebrew primesieve/primecount/libomp) |

## Method (a400290.c)

prime(n) < n(ln n + ln ln n) < b^3 for n < b^2, so both primes have 2 or 3 digits in base b,
and both have the same length (neither is divisible by b). Let N = pi(b^2).

* **2-digit solutions** have b\*x+y < b\*y+x <= N. They are found by scanning the pairs (x,y)
  with y <= N/b (about b/(2 ln b) of them in each coordinate), in cache-friendly tiles, using a
  table of the primes below b^2.
* **3-digit solutions** have b\*x+y > N, so every 3-digit solution comes after every 2-digit one.
  Write p = prime(b\*x+y) = (t2, m, t0)_b and q = prime(b\*y+x) = (t0, m, t2)_b. Here
  1 <= t2 < t0 <= T = floor(prime(b^2-2)/b^2), which is about 2 ln b, and 0 <= m < b. For each m
  the program reads, from a mod-30 wheel bitset, the primality of the T numbers j\*b^2+m\*b+t in
  every block j. Every pair with p and q both prime is then tested for
  pi(p) = b\*(pi(q) mod b) + floor(pi(q)/b). The test uses bounds from a coarse pi table first,
  and an exact rank query on the bitset only when those bounds allow a match.

## Results

`fast200000.txt` holds all bases b <= 2\*10^5: 519 terms of A400289, with a(n) of A400290, x, y and
the number of digits. `b400289.txt` and `b400290.txt` are the b-files (n = 1..519).
`a400290_table.txt` adds both primes and their digits. `oeis_edits.txt` has suggested edits for
the drafts.

* For each of the 519 bases the pair (x,y) is unique.
* Both primes have 3 base-b digits only for b = 17, 78, 170, 1441, 7422, 56923, 135098, 166054.
  For every other term they have 2 digits.
* PARI in the drafts: A400289's `forvec` lets y reach b, so it also returns b = 5. A400290's
  `[1, b]*xy` gives b\*y+x instead of b\*x+y. Corrected versions are in `oeis_edits.txt`.

## Verification

* `ref` (full brute force) agrees with `a400290` for every base 3 <= b <= 6500. That covers all
  47 terms of A400289 in the draft and all 41 terms of A400290 in the draft.
* `ref_stream` (independent brute force over all pairs) was run on 952 bases:
  * all 519 terms b <= 2\*10^5: the least index agrees, and each base has exactly one pair (x,y);
  * every base in [20000,20200], [50000,50100] and [99900,100000], plus 30 random bases in
    (10^5, 2\*10^5]: no solutions, matching the fast search.
* `verify` (primecount nth_prime) confirms all 519 solutions.
* Two versions of the fast program, run on two machines (M4 Max, M2 Ultra), give identical
  output for b <= 10^5.

## Reproducing

    ./build.sh
    ./a400290 3 200000 > fast200000.txt   # ~44 GB RAM, ~12 min on 24 cores
    ./verify < fast200000.txt > verify200000.txt
    python3 make_bfiles.py fast200000.txt verify200000.txt 200000

`logs/` holds the intermediate runs and the brute-force check outputs.
