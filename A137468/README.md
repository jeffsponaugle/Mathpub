# A137468 — fifth powers whose digits are all odd

OEIS [A137468](https://oeis.org/A137468): 1, 759375 = 15^5, 39135393 = 33^5.
The entry says a(4) > 10^57 if it exists (G. Resta, 2020).

## Can it be extended?

Almost certainly not by finding a new term. A D-digit number has all-odd digits with
probability about 2^-D, and n^5 has about 5 log10(n) digits. So the expected number of
solutions with n > N is about sum n^(-5 log10 2) = sum n^-1.505 ~ N^-0.505 / 0.505.
That is about 3e-6 beyond Resta's bound (n > 2.5e11) and about 1e-10 beyond n = 10^20.
What a computer can add is a much larger **exhaustive search bound**.

## Method (`a137468.c`)

Single file, pthreads, no libraries. For each decade 10^(m-1) <= n < 10^m write
n = R·10^K + u with u < 10^K:

* **Bottom table.** n^5 mod 10^K depends only on u, so u must lie in
  S_K = {u : the K low digits of u^5 are all odd}. Every residue lifts in exactly 5 ways
  (digit j of (r + d·10^j)^5 is (A + 5d) mod 10), so |S_K| = 5^K. S_K is built once by a
  digit DFS from the bottom and stored in buckets keyed by u / 10^w (8 bytes per entry).
  Each entry also stores c = digits K..K+H-1 of u^5 and d = 5u^4 mod 10^H. Digits
  K..K+H-1 of n^5 are then (c + d·R) mod 10^H, one multiply per candidate.
* **Top DFS.** The leading digits of n^5 are fixed by the leading digits of n. The search
  descends over n's digits from the top and keeps a prefix only while every digit of n^5
  it determines is odd:
  * over R with exact big-number arithmetic (common prefix of p^5 and (p+1)^5 − 1);
  * inside an R-block with doubles: n^5 / 10^E = I0 + v(u), where I0 is an exact
    integer and v is a degree-5 polynomial with absolute error < 1e-5. Every comparison
    has a 1e-3 margin, so pruning is conservative.
* **Leaves** (10^w consecutive u) look up their bucket of S_K with prefetching. Each
  candidate goes through three stages:
  1. the next H low digits (one multiply);
  2. three more top digits from v(u);
  3. an exact check of every digit of n^5 in base 10^9.

Cost per decade: about 3.2·5^(m−w) leaves and 10^w/2^K candidates per leaf, roughly
5^m / 1.6^K, against 5^m for the plain digit tree. Decades m <= 9 are brute-forced.

## Validation

`./a137468 --selftest` (about 10 s on 8 threads) checks:

* e = 5, n < 10^12: exactly {1, 15, 33}. Decades 1–9 are brute force, 10–12 use the
  block method.
* e = 3 (cubes, OEIS A030100), n < 10^15: all 233 b-file terms below 10^45, with matching
  per-decade counts, sum and xor.
* The block method with tiny tables (K = 2..5) and with other (K, w, H) settings gives the
  same cube results.

`-e 3` uses the same code path as `-e 5` and is validated against Resta's A030100 b-file
(563 terms < 10^57). Running cubes at the production table size is therefore the
end-to-end check of the fifth-power run.

## Usage

    make && ./a137468 --selftest
    ./a137468 -e 5 -m 1:20 -K 13 -w 5 -H 5 -t 96      # n < 10^20, n^5 < 10^100
    ./a137468 -e 5 -m 21:21 -K 13 -w 5 -H 5 -u 0:50000 # one slice of decade 21
    ./a137468 -e 3 -m 16:19 -K 13 -w 5 -H 5            # cubes vs A030100 b-file

Memory: 8·5^K bytes for the table plus 4·10^(K−w) for the index. K = 12 needs 2 GB and
K = 13 needs 10 GB. Constraints: K + H <= 18, H <= K, and w bits + 2·(H bits) <= 64.
`-u a:b` searches work units [a, b) of one decade, so a long decade can be split into
resumable slices. Their stats add up exactly to the full-decade run.

Measured on the M1 Pro (one thread, K = 10, w = 4): about 30 ns per leaf plus 3 ns per
candidate. The estimate for n < 10^20 with K = 13, w = 5 is about 2–4 thread-hours.
