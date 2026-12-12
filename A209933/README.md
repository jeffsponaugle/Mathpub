# A209933 — numbers divisible by all digits of their divisors

OEIS [A209933](https://oeis.org/A209933) (#27, Sep 2024) lists 24 terms, 1 ... 264, with the
author's conjecture that a(25) = R19 = 1111111111111111111. Lucas A. Brown's brute-force search
showed there are no other terms below 10^11.

## Result: the whole sequence is determined

**Theorem.** k is a term if and only if

* k = 15, or k = 48, or
* k = c·R_j with c in C = {1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 24}, where R_j = (10^j − 1)/9 is
  1 (j = 1) or a prime repunit (A004022; j in A004023 = 2, 19, 23, 317, 1031, ...).

So the 24 known terms are the j = 1 and j = 2 blocks plus 15 and 48. The conjecture is true, and

| n | a(n) |
|---|---|
| 25–35 | c·R19 for c = 1, 2, ..., 9, 12, 24 (1111111111111111111 ... 26666666666666666664) |
| 36–46 | c·R23 |
| 47–57 | c·R317 (317 or 318 digits; R317 is a proven prime) |
| 58 | R1031 (1031 digits, too long for a b-file line) |

For n ≥ 25: a(n) = c_((n−25) mod 11) · A004022(⌊(n−25)/11⌋ + 2). `b209933.txt` has n = 1..57.

## Proof

1. **Digit set.** For a term k let A = {d in 1..9 : d | k} and L = lcm(A), so L | k. Every
   digit of every divisor is in A. A depends only on gcd(k, 2520), and 10 ∤ k (the divisor 10
   has a 0 digit), so A is one of 30 sets.
2. **Automaton (the computer step).** Write k = L·m. For each d | L, d·m = k/(L/d) is a
   divisor, so all digits of every d·m lie in A. Read m from its last digit. The carry vector
   (⌊d·r/10^i⌋)_(d|L), with r = m mod 10^i, is a finite state: adding a digit a on the left
   needs (c_d + d·a) mod 10 ∈ A, and at the end the leftover carries must have digits in A. Let
   v_i count the strings of length i reaching each state. Then v_(i+1) = T·v_i, so once v
   repeats, every later length is known. For all 30 sets v repeats by length 3 (most by length
   2). Listing the short lengths explicitly shows that the accepted m are:
   * the repunits, when L ∈ {1, ..., 9, 12};
   * the repunits and m = 2 (k = 48), when L = 24;
   * only m = 1 (k = 15), when L = 15;
   * nothing, for the other 18 values of L.

   So every term except 15 and 48 is c·R_j with c = L ∈ C.
3. **Which j.** Let k = c·R_j be a term with j ≥ 2. Take a divisor D of R_j. Then d·D | k for
   every d | c, so D is one of the m in step 2. D is odd, so D = R_t, and R_t | R_j means t | j.
   If j is composite, R_j/R_t (1 < t < j) = 100..0100..01 contains a 0. So j is prime and the only
   divisors of R_j are 1 and R_j, i.e. R_j is prime. Conversely, if R_j is prime, the divisors of
   c·R_j are d and d·R_j for d | c. These are repdigits, 12·R_j = 133…32 and 24·R_j = 266…64,
   and all their digits divide c.

## Verification

| check | what it shows | result |
|---|---|---|
| `a209933 theorem` | step 2 for all 30 digit sets: the count vector reaches a fixed point, all accepted strings up to that length are listed, and the all-ones path loops (`results/theorem.txt`) | verified |
| `a209933 dfs 70` | needs no fixed point: a DFS over every m < 10^70 for all 30 sets, then a full divisor check of all 772 accepted k = L·m (GMP trial division + BPSW + Pollard rho) | exactly the 46 predicted terms < 10^70, 0 undecided, 11 s |
| `a209933 brute 1e10` | the definition, applied to every n ≤ 10^10 | the 24 known terms (7 s on 8 threads) |
| `a209933 bfile` | b-file from the theorem, each term checked against the definition | 57 terms OK |
| `verify.py` | independent Python: brute force to 10^6; step 2 recomputed with big-integer products d·m (not carries) and the 30 sets found by scanning n mod 2520; b-file regenerated and compared line by line; R2, R19, R23 shown prime with deterministic Miller–Rabin; R317 strong PRP to 20 bases; the 12·R_j / 24·R_j digit patterns and the 0 digit in R_j/R_t checked for j ≤ 400 | PASSED |

`./a209933 selftest` (0.2 s) runs the theorem check, brute force to 10^7, dfs to 10^30 and the
b-file check. It compares them with each other and with the 24 OEIS terms.

## Files

* `a209933.c` — single-file C (GMP, pthreads); `make && ./a209933 selftest`.
* `verify.py` — independent cross-check (pure Python 3).
* `b209933.txt` — b-file, n = 1..57.
* `results/` — saved outputs of the runs above.
* `submission.md` — OEIS edit draft.

Everything runs in seconds on the M1 Pro. No long runs are needed.
