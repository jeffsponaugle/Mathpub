# A398436: extension to n = 2165

a(n) is the smallest composite greater than all earlier terms such that (product of the earlier terms) + a(n) is prime.

The search was stopped on 2026-12-02 at 14:49 PST, after a(2165) = 1797379601 = 37573·47837.

**Result:** all terms a(1) through a(2165) are semiprimes, so no counterexample to the semiprime conjecture was found. Between consecutive terms, 2,313,401 coprime composites were passed over, and none of them had 3 or more prime factors.

## Files

| File | Contents |
|---|---|
| `b398436.txt` | b-file for n = 1..2165: 2165 lines of `n a(n)`, 30,905 bytes, no comment or blank lines |
| `results/a398436_log.tsv` | One row per term: factors, q0, exponent, candidates, tests, size of P, time |
| `exponent.svg` | Plot of log a(n) / log q0(n) for n = 1..2165 |
| `results/pari_final_check.txt` | PARI/GP checks of steps 2047 and 2163, and of P + a(2165) |
| `seqfan_reply.txt` | Reply to seqfan, updated to n = 2165 (the same text is at the end of this file) |
| `seqfan_reply_n1626.txt` | Earlier version of the reply, at n = 1626 |
| `a398436.c` | The search program: C, GMP and pthreads, with a coordinator and workers over TCP |
| `verify.gp`, `verify_step.gp` | Independent brute-force checks in PARI/GP |
| `analyze.py`, `skip_odds.py`, `plot_exponent.py` | Semiprime analysis, the heuristic model, and the plot |

## OEIS edit

**DATA:** no change. The 40 terms already there take 255 characters, so a(41) = 200701 doesn't fit. Because DATA doesn't change, no EXTENSIONS line is needed.

**LINKS:** upload `b398436.txt` in place of the 1626-term b-file, and change the link text to n = 1..2165:

```text
_<your name>_, <a href="/A398436/b398436.txt">Table of n, a(n) for n = 1..2165</a>
```

**COMMENTS:** replace the n = 1626 sentence with:

```text
After 2165 terms, 4321 primes have been used and the smallest unused one is 16381, so any later term below 16381^3 (4395631034341) must be a semiprime.
```

Optional second comment:

```text
Every prime factor of a(n) is at least q0(n), the smallest prime that divides no earlier term, so a term with 3 or more prime factors needs log a(n)/log q0(n) >= 3. For 50 <= n <= 2165 this ratio is at most 2.270 (at n = 484), and for 1000 <= n <= 2165 it is at most 2.234.
```

**PROG:** use this only if the entry has no PARI program yet. It matches the b-file for n ≤ 80.

```text
(PARI) lista(N) = my(P=1, c=1, v=vector(N)); for(n=1, N, c++; while(isprime(c) || gcd(c, P) > 1 || !ispseudoprime(P+c), c++); v[n]=c; P*=c); v
```

## Results at n = 2165

- **Last term:** a(2165) = 1797379601 = 37573·47837.
- **Size of P:** P = a(1)···a(2164) has 17,899 digits (59,461 bits).
- **Primes used:** 4321 distinct primes, which is 2165 × 2 minus the 9 squares. The smallest unused prime is 16381, and the largest used is 100669.
- **Certificate:** a(n) < q0(n)³ for every n ≤ 2165, where q0(n) is the smallest prime that divides no earlier term. Since every prime factor of a(n) is at least q0(n), this proves that each term is a semiprime.
- **Squares:** a(n) = p² only for n = 1, 2, 3, 14, 15, 20, 24, 77 (863²) and 215 (3079²). There are none after n = 215.
- **Candidates:** 2,313,401 coprime composites were passed over, and none of them has Ω ≥ 3. The sieve removed most of them. The other 1,079,972 each needed a Fermat test.
- **Open wait at the end:** 16381 had been the smallest unused prime since n = 1852, a span of 314 terms. Over that span a(n) grew by a factor of 1.35; to reach 16381³ it would have to grow by a further factor of 2446.
- **Largest growth during any wait:** a factor of 3.1, while q0 = 163 for n = 24..35.

Exponent log a(n) / log q0(n). Every value lies between 2 and 3; a non-semiprime term would need 3 or more.

| Range | Max | Attained at | Mean |
|---|---|---|---|
| all n | 2.639 | n = 7: 871 = 13·67, q0 = 13 | 2.186 |
| n ≥ 50 | 2.270 | n = 484: 61112903 = 2689·22727, q0 = 2689 | 2.186 |
| n ≥ 1000 | 2.234 | n = 1026: 340099499 = 6581·51679, q0 = 6581 | 2.183 |
| n ≥ 2000 | 2.196 | n = 2165 | 2.189 |

## Heuristic: odds of skipping q0 all the way to q0³

The model (`skip_odds.py`) works as follows:

- Every coprime composite c above the previous term is tried in turn, and it wins with probability about B/ln P, where B = ∏_{p|P} p/(p−1).
- q0 gets used when a tried multiple q0·m wins, with m an unused prime.
- Over a stretch of terms, the expected number of hits on q0 is Λ, and P(q0 survives the stretch) ≈ e^−Λ.

The table below projects Λ from each starting n up to the point where a(n) reaches q0³, assuming q0 stays unused and extrapolating a(n) as a power of n.

| From n | q0 | a(n) would reach q0³ near n | Λ | P(skip) |
|---|---|---|---|---|
| 40 | 283 | 237 | 43.1 | e^−43 |
| 100 | 919 | 1,273 | 71.1 | e^−71 |
| 335 | 2467 | 5,017 | 116.5 | e^−116 |
| 1000 | 6581 | 21,054 | 180.1 | e^−180 |
| 2165 | 16381 | 75,781 | 277.1 | e^−277 ≈ 10^−120 |

Λ grows roughly like √q0, so a counterexample becomes less likely as n grows, even though primes get sparser.

The model agrees with the data. For each of the 44 waits that ended (counting those starting at n ≥ 10), I computed Λ accumulated before q0 was used. Under the model these values should follow an Exp(1) distribution:

| | Mean | Median |
|---|---|---|
| Observed Λ | 0.86 | 0.68 |
| Exp(1) | 1 | 0.69 |

The largest Λ among the ended waits is 2.98, for q0 = 2689 over n = 351..484. That wait ends at the n ≥ 50 exponent maximum. The wait still open at the end, for 16381, had reached Λ = 1.24.

This is a heuristic, not a proof.

## Method

**Search.** For each n, the program does the following:

1. Takes the composites c > a(n−1) that are coprime to P.
2. Drops those where P + c has a prime factor up to 2^31. That bound applies at the final size.
3. Runs a base-3 Fermat test on the rest, in increasing order of c.
4. Confirms the first c that passes with BPSW (`mpz_probab_prime_p`).

So each P + a(n) is a BPSW probable prime, not a proven prime. Every rejected candidate is proven composite, either by a small factor or by a failed Fermat test.

**Machines.** The M5 ran the coordinator with 18 threads. This laptop ran a worker with 14 threads at nice 10, connected through an ssh tunnel, and did about 44% of the tests over the final steps. Near the end a term took about 3 minutes (193 s on average over the last 50). The per-term times in the log add up to 42.2 hours.

**Checks**

- The program reproduces the 40 terms in DATA.
- A brute-force PARI/GP search (`verify.gp`) agrees for n ≤ 120. The PROG above agrees for n ≤ 80.
- Brute-force PARI/GP step checks (`verify_step.gp`) were run for n = 150, 300, 450, 600, 2047 and 2163. For each step, every coprime composite between a(n−1) and a(n) gives a composite P + c, and P + a(n) passes BPSW.
- PARI/GP confirms that P + a(2165) passes BPSW.
- b-file checks:
  - The indices run 1..2165 with no gaps, and the terms strictly increase.
  - Each term is the product of the two primes given in the log, and those primes were rechecked for primality.
  - No prime divides two different terms.

## Reply to seqfan (updated to n = 2165)

This is the same text as `seqfan_reply.txt`.

```text
Subject: Re: A398436

I have extended A398436 to n = 2165, a(2165) = 1797379601 = 37573*47837, and every term is a semiprime. The figures above check out against these terms: after 335 terms, 661 distinct primes are used and 2467 is the smallest unused one.

The same argument works at each step. Since P + a(n) is prime (P = product of the earlier terms), a(n) is coprime to P, so every prime factor of a(n) is at least q0(n), the smallest prime dividing no earlier term. So a(n) < q0(n)^3 forces a(n) to be a semiprime, and this holds for every n <= 2165. Over that range:

- The largest value of log a(n) / log q0(n) is 2.639, at n = 7 (a(7) = 871 = 13*67, q0 = 13, 13^3 = 2197). For n >= 50 it is at most 2.270 (n = 484, a(n) = 61112903, q0 = 2689), and for n >= 1000 at most 2.234. Typical values are around 2.2.

- After 2165 terms, 4321 primes have been used and the smallest unused one is 16381, so any later term below 16381^3 = 4395631034341 must be a semiprime. a(2165) is about 1.8e9.

- Prime squares stopped early: a(n) = p^2 only for n = 1, 2, 3, 14, 15, 20, 24, 77 (863^2) and 215 (3079^2).

So a counterexample needs some prime p to stay unused while the terms grow from about p^2.2 past p^3. At the current size that means a(n) growing by a factor of about 2400 while 16381 is skipped. The largest growth seen while a single prime was the smallest unused one is a factor of 3.1 (163, for n = 24..35, until a(35) = 92747 = 163*569).

A heuristic suggests this gets less likely as n grows, even though P + c is prime less and less often. Every coprime composite c above the previous term is tried in turn, and P + c is prime with probability about B/log P, where B = prod_{p | P} p/(p-1) accounts for P + c being coprime to P. For a(n) to pass q0^3 with q0 still unused, every multiple q0*m that gets tried (m an unused prime, up to about q0^2) has to fail. There are about pi(q0^2) of those, while log P only grows like n log a(n), so the expected number of times q0 would be picked on the way up grows, roughly like sqrt(q0), and the chance of skipping it is about exp(-expected count). Extrapolating a(n) as a power of n, the expected count is about 43 from n = 40 (q0 = 283), 116 from n = 335 (q0 = 2467), 180 from n = 1000 (q0 = 6581) and 277 from n = 2165 (q0 = 16381). So the chance that 16381 is skipped all the way to 16381^3 is of order e^-277, roughly 10^-120.

The same model fits the waits seen so far. For the 44 waits that have ended (starting from n >= 10), the expected count accumulated before q0 was used has mean 0.86 and median 0.68, against 1 and 0.69 for the exponential distribution it should follow. The longest wait relative to the model is q0 = 2689 for n = 351..484 (expected count 2.98), which ends at the n >= 50 maximum above. The wait still open at the end, for 16381 since n = 1852, had reached 1.24.

This is only a heuristic: it treats each P + c as a random number of its size. I don't see a way to prove that a non-semiprime never appears; that seems to need control over primes of the form P + c in short ranges.

Method: a multithreaded C/GMP program. For each n it takes the composites c > a(n-1) coprime to P, discards those where P + c has a small prime factor (up to 2^31 at the final size), and runs a base-3 Fermat test on the rest in increasing order of c. The first c that passes is confirmed with BPSW (GMP's mpz_probab_prime_p). So each P + a(n) is a BPSW probable prime, not a proven prime, while every rejected candidate is proven composite (a small factor or a failed Fermat test).

Checks: the program reproduces the 40 terms in the entry; a separate brute-force PARI/GP script agrees for n <= 120; and independent PARI/GP checks of the steps n = 150, 300, 450, 600, 2047 and 2163 confirm that every coprime composite between a(n-1) and a(n) gives a composite P + c and that P + a(n) passes BPSW.

I stopped the computation at n = 2165, where P has about 17900 digits and a new term took about three minutes on two machines. I'm updating the entry with a b-file for n = 1..2165.
```
