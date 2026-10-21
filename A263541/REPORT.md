# A263541 extension — overnight run, 2026-10-14/15

A263541: numbers k such that k divides S(k) = q(1) + ... + q(k), where q(i) = prime(prime(i)).

## New terms

The OEIS draft (pending edit by Connor Bridgeland-Knowles) ends at a(32) = 49500622350.
All 32 draft terms were reproduced. New terms:

| n | a(n) | q = prime(prime(a(n))) |
|---|---|---|
| 33 | 164421480676 | 146035538225431 |
| 34 | 554501279758 | 535787070315281 |
| 35 | 600417116280 | 583285865726539 |
| 36 | 944344125648 | 945685331459927 |
| 37 | 1092272071619 | 1104436161758473 |
| 38 | 1906783347689 | 1999731694442243 |
| 39 | 1929076131960 | 2024638012835419 |
| 40 | 2476022836634 | 2640935598130369 |
| 41 | 3011593767766 | 3252772116236299 |
| 42 | 3635990471985 | 3974605588865189 |

Final: the search was stopped at 08:19 on 2026-10-15 with every k <= 14267175085577 checked
(all primes up to 1.698e16); there are no further terms in that range, so a(43) > 1.42*10^13.
The CPU cross-check of the GPU chunks covered everything up to 7.8e15, with 0 mismatches.

## Suggested OEIS edits

The final search bound is k <= 14267175085577 (a(43) > 1.42*10^13).
Replace the name if your OEIS handle differs from _Jeff Sponaugle_.

**DATA** — leave as in the pending draft (a(1)-a(32), 247 characters). OEIS keeps DATA to
about 260 characters; adding a(33) makes 262 and all 42 terms make 393, so the new terms go in
a b-file instead:

    1, 2, 4, 6, 40, 43, 705, 789, 1148, 2140, 4276, 5512, 6672, 8754, 38434, 174501, 493578, 598249, 628064, 702774, 1368196, 4584004, 13813057, 36425906, 87964443, 447997476, 1964288296, 10009278638, 18012495166, 21600829238, 38566444466, 49500622350

**LINKS** — upload b263541.txt (in this folder: "n a(n)" for n = 1..42):

    Jeff Sponaugle, <a href="/A263541/b263541.txt">Table of n, a(n) for n = 1..42</a>

**COMMENTS** — two suggestions:

1. The search bound (the usual form):

       a(43) > 1.4*10^13. - _Jeff Sponaugle_, Oct 15 2026

2. Why there are about three times as many terms as in A045345. This answers Altug Alkan's
   2015 question, but it contradicts the existing heuristic comment (ratio -> 1, rate-1
   Erlang), so editors may want that comment revised rather than have both:

       Every prime(prime(i)) is odd, so the sum of the first k of them is congruent to k (mod 2) and is even for every even k, while the sum of the first k primes (A007504) is odd for even k, so A045345 has no even terms. Heuristically, k divides the sum with probability about 2/k for even k and 1/k for odd k, so there should be about (3/2)*log(x) terms up to x here and about (1/2)*log(x) in A045345, and the ratio of the counts should tend to 3. Up to 1.4*10^13 there are 42 terms here (31 of them even) and 14 in A045345. - _Jeff Sponaugle_, Oct 15 2026

   Numbers behind it: 1.5*log(1.41e13) = 45.4 predicted vs 42 found; 0.5*log(1.41e13) = 15.1
   vs 14 terms of A045345 below 1.41e13 (its 16 known terms are all odd). In the Cramér-model
   wording of the existing comment, log a(n) would be Erlang with shape n and rate 3/2, and
   log A045345(n) with rate 1/2.

**EXTENSIONS**:

    a(33)-a(42) from _Jeff Sponaugle_, Oct 15 2026

**Coordination** — Connor Bridgeland-Knowles's edit (a(28)-a(32)) is still "proposed".
Michel Marcus removed its b-file link as unnecessary at 32 terms; at 42 terms the b-file is
needed. Best to wait for that edit to be approved (or comment on its discussion) and then
submit these as a new edit.

## How it was computed

* The primes are processed in chunks (a, b]. For each chunk: pi(a) and pi(b) (primecount)
  give the prime indices; the index range pi(a)+1 .. pi(b) is sieved to know which indices
  are prime; the chunk is sieved and every prime-indexed prime collected in order; then,
  given S0 = S(K0) for K0 = pi(pi(a)), each partial sum is tested for k | S(k).
* Every chunk is checked: its prime count must equal pi(b) - pi(a) and its count of
  prime-indexed primes pi(pi(b)) - pi(pi(a)); the coordinator also checks that consecutive
  chunks agree. Any mismatch stops the run (none occurred).
* 0 .. 3.34e15: CPU workers (primesieve), 96 cores over 5 machines.
* 3.34e15 on: GPU workers — CUDA on the two DGX Sparks (GB10, ~1.1e11 numbers/s each),
  Metal on the M4 Max (~1.0e11), M5 Pro (~8e10) and M2 Ultra (~6.5e10). The CPU fleet
  meanwhile re-runs every GPU chunk with the CPU code and compares the chunk summary and the
  hits exactly (verify.py; 0 mismatches).
* Each of a(40), a(41), a(42) was additionally recomputed from its chunk's S0 on a second
  and third engine (CPU / CUDA / Metal), with identical chunk sums and the same hit.

## Notes

* The OEIS draft has another contributor's edit in "proposed" state; it is probably best
  to add these terms after that edit is approved, or to comment on it, rather than start a
  competing edit.
* Heuristically, S(k) mod k is random except that S(k) is even for even k (a sum of k odd
  primes), so about 1.5/k terms per unit k: ~1.5 ln(K2/K1) terms between K1 and K2.

## Files

chunk.cpp, driver.py (CPU); gpu/gpu_a263541.cu (CUDA); metal/mtl_a263541.mm,
metal/kernels.metal (Metal); gpu_driver.py; coord2.py (coordinator; master.log is its
state); verify.py (CPU cross-check; verify.log, vstatus.txt); status.txt (live).
