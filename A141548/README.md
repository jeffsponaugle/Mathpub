# A141548: numbers with deficiency 6

**Result (Oct 12 2026):** an exhaustive search of every n ≤ 10^28 shows that the solutions of
σ(n) = 2n − 6 are exactly

    7, 15, 52, 315, 592, 1155, 2102272, 815634435, 9903520314283394042913882112

so **a(9) = 9903520314283394042913882112 = 2^46·(2^47+5)** and **a(10) > 10^28**.
Before this, OEIS [A141548](https://oeis.org/A141548) listed eight terms with a(9) > 10^20.

---

## 1. The problem

The *deficiency* of n is 2n − σ(n), where σ(n) is the sum of all divisors of n. Perfect numbers have
deficiency 0. A141548 lists the numbers with deficiency exactly 6:

    σ(n) = 2n − 6.

Known before this work:

| | |
|---|---|
| terms | 7, 15, 52, 315, 592, 1155, 2102272, 815634435 |
| search bounds for a(9) | > 10^12 (D. Johnson 2011), > 10^13 (G. Resta 2013), > 10^18 (H. Yamanouchi 2018), > 10^20 (M. Alekseyev, Jan 2026) |
| odd terms (A087485) | a(6) > 10^24 (A. Violette / A077374, Jan 2026) |
| a known larger term | 2^46·(2^47+5) ≈ 9.9·10^27 (M. F. Hasler 2015), position unknown |

The larger term comes from a family. Whenever p = 2^k + 5 is prime (k in
[A059242](https://oeis.org/A059242)),

    σ(2^(k−1)·p) = (2^k − 1)(2^k + 6) = 2·2^(k−1)·p − 6,

so 2^(k−1)(2^k+5) is a term. k = 1, 3, 5, 11 give 7, 52, 592, 2102272, and k = 47 gives the term
above. Establishing a(9) therefore meant ruling out **every** other n below 9.9·10^27. A direct scan
of 10^28 numbers is impossible.

Why deficiency 6 is hard: σ(n) = 2n − 6 forces gcd(n, σ(n)) | 6. So the prime 3 can divide both n and
σ(n), and 3 occurs in almost every odd number with abundancy near 2. That weakens the strongest
pruning rule compared with most other small deficiencies. Alekseyev's paper reports 1720 core-hours
(SageMath) to reach only 1.5·10^23 for the mirror equation σ(n) = 2n + 6.

## 2. The technique

The search implements the tree method of M. A. Alekseyev,
[*Computing bounded solutions to linear Diophantine equations with the sum of divisors*](https://arxiv.org/abs/2601.17832)
(arXiv:2601.17832, 2026), for a·σ(n) = b·n + c. This program is an independent C++ implementation
written for this search. The reference implementation is SageMath:
[maxale/multiplicative_functions](https://github.com/maxale/multiplicative_functions).

**Tree.** Every n ≤ U is a node. Its parent is n with its largest prime power removed. A node M is
extended only by powers of primes larger than all primes of M, so each n is reached exactly once,
built from its smallest prime upwards.

**Node equation.** For n = M·n′ with gcd(M, n′) = 1, σ is multiplicative, so

    a σ(n) = b n + c   ⟺   (a σ(M)) σ(n′) = (b M) n′ + c.

After cancelling common factors, node M carries a reduced equation a′σ(n′) = b′n′ + c′ for its
unknown cofactor n′ ≤ U/M.

**Shortcuts (closed-form leaves).** At every node, cofactors with one or two primes are solved
directly, so they never need tree nodes of their own:

* n′ = p^k. For k = 1, p = (a′ − c′)/(b′ − a′) is a single division. For k ≥ 2, F(p) =
  a′σ(p^k) − b′p^k − c′ changes sign exactly once (when c′ ≤ 0), so the root is found by a short
  monotone search near p ≈ a′/(b′ − a′).
* n′ = p·q. Completing the rectangle gives (Ap − a′)(Aq − a′) = C, with A = b′ − a′ and
  C = a′(b′+c′) − b′c′. The admissible p lie in a bounded interval:
  a′/A < p < (√C + a′)/A, p ≤ √(U/M), and pq ≤ U/M. Either every prime p in that interval is
  tested, or C is factored with PARI/GP and its divisors enumerated, whichever a cost model predicts
  is faster.

**Pruning (the prime wheel).** What remains are cofactors with at least two distinct primes and at
least three prime factors. Because σ(m)/m < ∏_{p|m} p/(p−1), a cofactor whose smallest prime is P0
and which has w distinct primes can reach abundancy at most ∏ p/(p−1) over the w consecutive primes
starting at P0. It must also be at least the product of those primes. A sliding window ("wheel") of
consecutive primes uses both facts to list exactly the primes that can still be the smallest prime of
a valid cofactor. Only their powers become children. The wheel provably never skips a feasible prime
(Theorem 3.2 of the paper).

**Exact divisibility pruning.** A child M·q must satisfy gcd(a′σ(q), b′q) | c′. For deficiency 6 this
says no prime ≥ 5 divides both n and σ(n), which eliminates about 64% of candidate children. The
reference code checks the same condition as gcd(a′, b′) = 1. Here it is evaluated prime by prime from
the stored primes of M, because a 128-bit gcd per candidate was the original bottleneck.

**Search split.** The even branch is tiny. Write n = 2^k·m with m odd. Odd k is impossible: then
3 | 2^(k+1) − 1 forces 3 | m, and a multiple of 6 is abundant. For even k ≥ 2, m must satisfy
σ(m)/m = 1 + (1 − 6/m)/(2^(k+1) − 1), just below 1 + 1/(2^(k+1) − 1). So m has few, large primes,
and reaching 10^28 takes 3.4 s. The odd branch carries essentially all the work.

### Implementation choices

| Choice | Reason |
|---|---|
| C++, 128-bit integers (`__int128`), GMP, PARI/GP | U ≤ 10^28 < 2^95, so node values and all exact products fit in 128 bits; only C in the p·q shortcut can exceed 2^128 and is handled by PARI. |
| Floating-point pruning with a 10^−10 safety margin | Bounds are evaluated in a cancellation-free "excess" form (a(Π−1) vs. (b−a) + c/X). Rounding error is < 10^−14, so borderline cases are always kept, never cut. |
| `divides_u128`: exact divisibility via a double quotient estimate plus one exact correction | 128-bit `%` was 65% of the run time at 10^28; this gave a 2.5× overall speedup. Checked exact on 4.2·10^7 boundary cases. |
| Odd-only sieve bitset of primes < 2^32 (256 MB); deterministic Miller–Rabin < 2^64; BPSW above | Fast prime iteration for the wheel and the p·q scan. A true prime is never rejected. |
| Every reported solution re-verified with PARI (σ from the factorization) | The output list does not depend on any probabilistic step. |
| Fork-based parallelism over 18.3M tasks, sorted largest-first, dynamic claiming from a shared counter | ~97% parallel efficiency on 24 cores; no thread-safety concerns with PARI. |
| Checkpoint files `done.*.txt` with resume | The run survived a mid-run binary upgrade; any interruption costs at most ~30 s of work. |
| CPU only (no Metal GPU) | Irregular branchy tree search with 128-bit integer arithmetic and occasional factorizations is a poor fit for GPUs. |

Every function in [sigsearch.cpp](sigsearch.cpp) has a header comment covering its purpose, inputs,
outputs, method, and failure modes/limits. The file header describes global invariants (numeric
ranges, U < 2^95, |a|, |b| < 2^27), failure modes, options, output format and exit codes.

## 3. Solutions found

All n ≤ 10^28 with σ(n) = 2n − 6:

| index | n | factorization | branch |
|---|---|---|---|
| a(1) | 7 | 7 | odd |
| a(2) | 15 | 3·5 | odd |
| a(3) | 52 | 2^2·13 | even (k = 3) |
| a(4) | 315 | 3^2·5·7 | odd |
| a(5) | 592 | 2^4·37 | even (k = 5) |
| a(6) | 1155 | 3·5·7·11 | odd |
| a(7) | 2102272 | 2^10·2053 | even (k = 11) |
| a(8) | 815634435 | 3·5·7·11·547·1291 | odd |
| **a(9)** | **9903520314283394042913882112** | **2^46·140737488355333** | even (k = 47) |

a(9) in detail:

* 2^47 + 5 = 140737488355333 is prime (proven, PARI `isprime(·, 2)`).
* σ(a(9)) = (2^47 − 1)(2^47 + 6) = 19807040628566788085827764218 = 2·a(9) − 6.

Consequences:

* **a(10) > 10^28.** The next member of the 2^(k−1)(2^k+5) family is 2^52·(2^53+5) ≈ 4.06·10^31.
* **The odd terms below 10^28 are only 7, 15, 315, 1155, 815634435**, so in A087485 a(6) > 10^28
  (previously 10^24).
* **Every even term below 10^28 belongs to the 2^(k−1)(2^k+5) family.**

Run statistics (studio: Apple M2 Ultra, 24 workers):

| pass | bound | wall time | tree nodes | tasks |
|---|---|---|---|---|
| even n | 10^28 | 3.4 s | 1.5·10^7 | 959,241 |
| odd n | 10^28 | ≈ 2.8 h | ≈ 3.8·10^11 | 18,274,007 (all completed) |

Logs are in `runs/`. `runs/odd_1e28/log.txt` covers the first 7 minutes; the run was then resumed
with the faster build, see `log2.txt`.

## 4. Validation

* **Brute force.** A σ-sieve to 2·10^7 against the tree search, for 148 equations: σ(n) = 2n + c for
  all c ∈ [−64, 64] \ {0}, k-hyperperfect numbers for k = 2, 4, 6, 12, 18, and others. Identical
  solution sets in serial and parallel mode (`tests/`).
* **A141548 to 10^22:** exactly the 8 known terms (independently confirms a(9) > 10^20).
* **A077374** (odd n, |σ(n) − 2n| ≤ 10), abundances −10…+5, to 10^24: exactly the known terms.
* **A125246** (deficiency 4): all 19 known terms found.
* **A028502** (2772-hyperperfect numbers) to 10^20: exactly the 5 known terms, including
  47268697363953913 = 2791·411409·41166127.
* **Binary identity.** The fully commented source compiles to a byte-identical binary (SHA-1
  `972e1689…`), so the documentation changed no behaviour.

Rigour notes: primality is deterministic below 2^64 and BPSW above, and no true prime is ever
rejected. PARI's factorization (used in the p·q shortcut) certifies factors with BPSW; no
counterexample is known. All floating-point bounds have safety margins far larger than their
rounding error.

## 5. Performance and scaling

Odd branch on studio (24 workers):

| bound | 10^22 | 10^23 | 10^24 | 10^28 |
|---|---|---|---|---|
| wall time | 5.4 s | 18 s | 66 s | ≈ 2.8 h |

Cost grows ≈ 3.5–4.5× per decade.

Profiling drove two key optimizations:

1. Testing feasibility before any gcd work, and replacing the per-child 128-bit gcd with per-prime
   checks.
2. Replacing 128-bit division in the p·q scan with `divides_u128`.

Extending to a(10) ≤ 2^52·(2^53+5) ≈ 4.06·10^31 would cost an estimated 100–300× this run, and needs
the code extended beyond U < 2^95.

## 6. Reproducing

Requirements: a C++17 compiler, GMP, and PARI/GP (e.g. Homebrew `gmp`, `pari`). The 10^28 odd pass
needs ≈ 20 GB RAM.

```
make
./sigsearch 1 2 -6 1e20 all                                  # ~10 s: the 8 known terms
./sigsearch 1 2 -6 1e28 even -j 24 -d runs/even_1e28         # seconds
./sigsearch 1 2 -6 1e28 odd  -j 24 -d runs/odd_1e28 -L       # ~3 h on 24 cores
```

* `-d DIR` writes `params.txt` (the run's identity), `done.<worker>.<pid>.txt` checkpoints, and
  `solutions.txt`. Re-running the same command resumes.
* Other options: `-S` task split, `-s` sieve limit, `-L` report solutions > U found incidentally,
  `-T` dump the task list, `-v` verbose. Run `./sigsearch` without arguments for usage.
* Output lines: `SOLUTION n = factorization [shortcut]`, `# progress ...` every 60 s,
  `# done ...`, `# solutions: ...`.

Brute-force test: `tests/brute.cpp`, `tests/cases.txt`, `tests/compare.py`.

## 7. Files

| file | contents |
|---|---|
| [sigsearch.cpp](sigsearch.cpp) | the solver (fully commented) |
| [Makefile](Makefile) | build (`PREFIX` defaults to /opt/homebrew) |
| `compile_flags.txt` | include path for clangd/editor tooling |
| `tests/` | brute-force cross-check: `brute.cpp`, `cases.txt`, `compare.py` |
| `runs/` | logs, parameters and solution files of the 10^28 runs |
| [submission.md](submission.md) | OEIS submission notes and field-by-field edit suggestions |

## 8. OEIS status (checked Oct 12 2026)

* **A141548:** draft edits #48–#51 by Jeff Sponaugle (Oct 12 2026) have status **proposed**, awaiting
  editor review. The draft adds a(9) to the data, a comment on the even/odd structure below 10^28
  ending "a(10) > 10^28.", and the extension "a(9) from _M. F. Hasler_ confirmed and added by
  _Jeff Sponaugle_". The published entry is still revision #47 (Jan 11 2026).
* **A087485:** no edits yet (published revision #63, Aug 10 2026). The suggested "a(6) > 10^28."
  comment is in [submission.md](submission.md).

## References

* M. A. Alekseyev, Computing bounded solutions to linear Diophantine equations with the sum of
  divisors, [arXiv:2601.17832](https://arxiv.org/abs/2601.17832), 2026.
* OEIS: [A141548](https://oeis.org/A141548) (deficiency 6), [A087485](https://oeis.org/A087485) (odd
  terms), [A059242](https://oeis.org/A059242) (2^k+5 prime), [A077374](https://oeis.org/A077374),
  [A087167](https://oeis.org/A087167) (abundance 6).
* G. Amato, M. Hasler, G. Melfi, M. Parton, Primitive weird numbers having more than three distinct
  prime factors, Riv. Mat. Univ. Parma 7 (2016), [arXiv:1803.00324](https://arxiv.org/abs/1803.00324).
