# OEIS submission notes: A141548, a(9) = 2^46·(2^47+5)

Prepared Oct 12 2026 from the current OEIS text of A141548 (revision #47, Jan 11 2026) and
A087485 (revision #63, Aug 10 2026). Everything below is a proposal for **you** to check and submit
under your own OEIS account (see section 8 on the OEIS AI policy before submitting).

---

## 1. The find

**a(9) = 9903520314283394042913882112**, and **a(10) > 10^28**.

The term itself was known before; its position was not:

* M. F. Hasler (Apr 23 2015, comment in A141548) noted that 2^(k-1)·(2^k+5) is a term whenever
  2^k+5 is prime (k in A059242), giving 2^46·(2^47+5) as a "further term" without its index.
* The best published bound before this work was a(9) > 10^20 (Max Alekseyev, Jan 11 2026).
* New: an exhaustive search of **all n ≤ 10^28** shows that the only solutions of σ(n) = 2n − 6
  are the eight known terms and 2^46·(2^47+5). So 2^46·(2^47+5) is a(9), and the next term
  exceeds 10^28.

Complete list of solutions n ≤ 10^28:

| n | factorization | parity |
|---|---|---|
| 7 | 7 | odd |
| 15 | 3·5 | odd |
| 52 | 2^2·13 | even |
| 315 | 3^2·5·7 | odd |
| 592 | 2^4·37 | even |
| 1155 | 3·5·7·11 | odd |
| 2102272 | 2^10·2053 | even |
| 815634435 | 3·5·7·11·547·1291 | odd |
| **9903520314283394042913882112** | **2^46·140737488355333** | even |

Side results of the same search:

* the odd terms below 10^28 are exactly 7, 15, 315, 1155, 815634435, so in **A087485 a(6) > 10^28**
  (previous bound 10^24);
* every even term below 10^28 has the form 2^(k-1)·(2^k+5) with 2^k+5 prime (k = 3, 5, 11, 47).

## 2. The term, exactly

* n = 9903520314283394042913882112 (28 digits, ≈ 9.9035·10^27) = 2^46·(2^47+5) = 2^93 + 5·2^46
* 2^47 + 5 = 140737488355333 is prime (proven: PARI `isprime(2^47+5, 2)` = 1, APR-CL)
* σ(n) = σ(2^46)·σ(2^47+5) = (2^47 − 1)·(2^47 + 6) = 19807040628566788085827764218
* 2n − 6 = 19807040628566788085827764218 = σ(n), so the deficiency 2n − σ(n) is 6.

General identity: for p = 2^k + 5 prime, σ(2^(k-1)·p) = (2^k − 1)(2^k + 6) = 2^(2k) + 5·2^k − 6
= 2·2^(k-1)·p − 6.

Check it yourself in PARI/GP:

```
n = 2^46*(2^47+5); [n, isprime(2^47+5, 2), 2*n - sigma(n)]
\\ expected: [9903520314283394042913882112, 1, 6]
```

## 3. How it was established

**Method.** The algorithm is from M. A. Alekseyev, *Computing bounded solutions to linear
Diophantine equations with the sum of divisors*, arXiv:2601.17832 (Jan 2026). It solves
a·σ(n) = b·n + c for all n ≤ U by a depth-first walk of the tree in which the parent of n is
n / lpf(n)^v, with:

* exact closed-form "shortcuts" for cofactors n′ = p^k and n′ = p·q;
* pruning of every other branch by the abundancy bound σ(m)/m < ∏ p/(p−1).

Here (a, b, c) = (1, 2, −6) and U = 10^28. Branches are also cut by an exact rule: since
σ(n) = 2n − 6 forces gcd(n, σ(n)) | 6, a prime ≥ 5 cannot divide both n and σ(n). Alekseyev's
reference code enforces the same condition through its gcd(a′, b′) = 1 test.

**Implementation.** An independent C++ implementation (`sigsearch.cpp` in this folder). It uses
GMP and, for occasional large factorizations, PARI/GP 2.19. Every solution it reports is
re-verified exactly with PARI (σ computed from the factorization).

**Run** (Oct 12 2026, Apple M2 Ultra, 24 cores, separate passes for even and odd n):

| pass | bound | wall time | tree nodes | tasks |
|---|---|---|---|---|
| even n | 10^28 | 3.4 s | 1.5·10^7 | 959,241 |
| odd n | 10^28 | ≈ 2.8 h | ≈ 3.8·10^11 | 18,274,007 |

* All 18,274,007 tasks of the odd pass completed; the checkpoint logs hold exactly 18,274,007
  distinct task ids.
* The odd pass was resumed once from its checkpoint, to swap in a faster build. The search logic
  was unchanged; only the divisibility test in the p·q shortcut was faster. Both builds pass the
  brute-force suite of section 4 and give identical node counts (e.g. 21,213,939 nodes for odd
  n ≤ 10^20).
* Logs: `runs/odd_1e28/`, `runs/even_1e28/`.

**Why it was feasible.** The odd numbers carry essentially all the cost: ≈ 66 s to 10^24,
growing ≈ 3.5–4× per decade. Deficiency 6 is one of the harder small cases, because 3 may divide
both n and σ(n), which weakens pruning. For comparison, Alekseyev's paper reports 1720 core-hours
in SageMath to reach 1.5·10^23 for the mirror equation σ(n) = 2n + 6 (A087167).

**Rigour notes** (worth stating if editors ask):

* Primality tests: deterministic Miller–Rabin below 2^64, BPSW (GMP) above. Neither can reject a
  true prime, so no solution can be lost to a primality test.
* PARI's factorization, used in the p·q shortcut, certifies its prime factors with BPSW. This is
  standard practice (Alekseyev's code does the same); no BPSW counterexample is known.
* Floating-point pruning bounds carry a 10^−10 relative safety margin. The analysed rounding error
  is below 10^−14, so the margin can only cause extra work, never a skipped branch.

## 4. Validation of the program

Done before the main run:

* Brute force (σ sieve to 2·10^7) vs. the search for 148 equations: σ(n) = 2n + c for every
  c ∈ [−64, 64] \ {0}, k-hyperperfect k = 2, 4, 6, 12, 18, and others. The solution sets are
  identical, in serial and parallel mode.
* A141548 to 10^22: exactly the 8 known terms (independently confirms a(9) > 10^20).
* Odd n with |σ(n) − 2n| ≤ 10 (A077374), abundance −10…+5, to 10^24: exactly the known terms.
* Deficiency 4 (A125246): all 19 known terms found.
* 2772-hyperperfect numbers (A028502) to 10^20: exactly the 5 known terms, including
  47268697363953913 = 2791·411409·41166127.

---

## 5. Proposed edits: A141548

Edit form: https://oeis.org/edit?seq=A141548 (requires an OEIS account).
Replace `_Jeff Sponaugle_` with your name exactly as registered at OEIS.

Legend:

* **Ready**: a formulaic or factual entry; verify it, then it can be used as is.
* **Draft**: suggested prose. Per OEIS policy, edit it into your own words before submitting.
* **Unchanged**: leave as is.

### DATA (%S): ready
Current:
```
7,15,52,315,592,1155,2102272,815634435
```
Proposed:
```
7,15,52,315,592,1155,2102272,815634435,9903520314283394042913882112
```

### NAME (%N): unchanged
```
Numbers k whose deficiency is 6.
```

### COMMENTS (%C)
1. **Delete** the four obsolete bounds on a(9) (editors may prefer to keep them as history):
   ```
   a(9) > 10^12. - _Donovan Johnson_, Dec 08 2011
   a(9) > 10^13. - _Giovanni Resta_, Mar 29 2013
   a(9) > 10^18. - _Hiroaki Yamanouchi_, Aug 21 2018
   a(9) > 10^20. - _Max Alekseyev_, Jan 11 2026
   ```
2. **Add** at the top, in place of those (ready):
   ```
   a(10) > 10^28. - _Jeff Sponaugle_, Oct 12 2026
   ```
3. Hasler's comment of Apr 23 2015 ("For all k in A059242 ... This yields further terms
   2^46*(2^47+5), ..."): unchanged. It is signed by someone else and remains correct; editors may
   choose to note there that the first of these "further terms" is a(9).
4. Optional new comment. **Draft, edit before use:**
   ```
   All even terms below 10^28 are of the form 2^(k-1)*(2^k+5) with 2^k+5 prime (k = 3, 5, 11, 47), and the only odd terms below 10^28 are a(1), a(2), a(4), a(6) and a(8). - _Jeff Sponaugle_, Oct 12 2026
   ```
   Facts behind it:
   * even terms: 52 = a(3) (k = 3), 592 = a(5) (k = 5), 2102272 = a(7) (k = 11), a(9) (k = 47);
   * odd terms: 7, 15, 315, 1155, 815634435;
   * the next value of the form, k = 53, is 2^52·(2^53+5) ≈ 4.06·10^31, beyond the search bound.
5. Hasler's Jul 19 2016 comment (weird numbers) and Tiffin's Sep 13 2016 comment (amicable
   condition): unchanged.

### REFERENCES (%D): unchanged (none)

### LINKS (%H)
* Keep the existing Amato–Hasler–Melfi–Parton link.
* **Add** (ready; the same link already appears in A191363 and A087167):
  ```
  Max A. Alekseyev, <a href="https://arxiv.org/abs/2601.17832">Computing bounded solutions to linear Diophantine equations with the sum of divisors</a>, arXiv:2601.17832 [math.NT], 2026.
  ```
* Optional: a link to the search program, uploaded as an OEIS file, e.g.
  `<a href="/A141548/a141548.cpp.txt">C++ program</a>`. Only add this if you have read it and can
  explain how it works and its limits (OEIS policy, section 8). The program only supports bounds
  U < 2^95.

### FORMULA (%F): unchanged (none)

### EXAMPLE (%e)
* Keep the existing example for a(1).
* Optional addition (ready; verify with the GP line in section 2):
  ```
  a(9) = 2^46*(2^47+5) = 9903520314283394042913882112 with 2^47+5 = 140737488355333 prime: sigma(a(9)) = (2^47-1)*(2^47+6) = 19807040628566788085827764218 = 2*a(9) - 6.
  ```

### MAPLE (%p): unchanged (none)

### MATHEMATICA (%t): unchanged
Both programs search small ranges only and remain correct for the terms they produce.

### PROGRAM (%o): unchanged
The existing `(PARI) is(n)=sigma(n)==2*n-6` already verifies a(9) instantly.

### CROSSREFS (%Y)
A059242 is used in the comments but is missing from the cross-references. Proposed first line
(ready):
```
Cf. A087485 (odd terms), A059242.
```
The other two %Y lines are unchanged.

### KEYWORDS (%K): unchanged
```
nonn,more,hard
```
`more` still applies: further terms exist (e.g. 2^52·(2^53+5)) but are not proven to be a(10).

### OFFSET (%O): unchanged
```
1,1
```

### AUTHOR (%A): unchanged
```
_Vladimir Joseph Stephan Orlovsky_, Aug 16 2008
```

### EXTENSIONS (%E)
* Keep `a(8) from _Donovan Johnson_, Dec 08 2011`.
* **Add** (ready; same wording editors used for the analogous case in A141550):
  ```
  a(9) from _M. F. Hasler_ confirmed and added by _Jeff Sponaugle_, Oct 12 2026
  ```

---

## 6. Proposed edits: A087485 (odd terms)

Edit form: https://oeis.org/edit?seq=A087485

* **DATA**: unchanged (`7,15,315,1155,815634435`): no new odd term exists below 10^28.
* **COMMENTS**: keep all, including Violette's block ending "a(6) > 10^24 per A077374". **Add**
  (ready):
  ```
  a(6) > 10^28. - _Jeff Sponaugle_, Oct 12 2026
  ```
* **LINKS**: optional, add the same Alekseyev arXiv link as above.
* **NAME, FORMULA, EXAMPLE, MATHEMATICA, PROGRAM, CROSSREFS, KEYWORDS (`nonn,hard,more`),
  OFFSET, AUTHOR, EXTENSIONS**: unchanged.

## 7. Not proposed

* A059242: no change needed. Its comment already points to A141548.
* A077374: no change. This search covered only deficiency 6, not all |abundance| ≤ 10, beyond
  10^24.

---

## 8. OEIS AI policy: what you must do yourself

OEIS wiki, "Use of AI for OEIS Submissions" (approved Aug 29 2026):
https://oeis.org/wiki/Use_of_AI_for_OEIS_Submissions

The search program and these notes were produced with an AI assistant (Claude). The policy
requires:

* **A human author** who is responsible for the correctness of everything submitted, and who has
  verified the name, the terms, any formulas, any programs and the comments.
* **No AI authorship.** Do not list the AI tool as author or co-author.
* **No AI-written comment text.** The drafts in this file are starting points only; edit them into
  your own words before submitting. The short "ready" bound lines are formulaic.
* **No AI-written text in the pink-box editor discussion.** Answer editors' questions yourself.
* **No AI-written program you don't understand.** Only link `sigsearch.cpp` if you have read it
  and can explain it; `README.md` and section 3 describe the method.

Suggested checklist before submitting:

- [ ] Run the GP check in section 2.
- [ ] Read section 3 and `README.md` well enough to explain the search to an editor.
- [ ] Optionally re-run the search yourself (section 9).
- [ ] Decide whether to include the optional comment, example and program link.
- [ ] Edit the draft "reason for change" / editor note below into your own words. Answer any
  later editor questions in the pink boxes yourself.

**Draft editor note, A141548 (edit before use):**

> a(9) = 2^46*(2^47+5) = 9903520314283394042913882112 was noted as a term by M. F. Hasler in 2015,
> but its index was not known (previous bound a(9) > 10^20). I confirmed it is a(9) by an
> exhaustive search of all n <= 10^28 with sigma(n) = 2n - 6. The search uses the algorithm of
> M. A. Alekseyev (arXiv:2601.17832), implemented in C++ with GMP and PARI/GP. Even and odd n were
> searched separately; the only solutions are the eight known terms and 2^46*(2^47+5), so
> a(10) > 10^28. The odd pass took about 2.8 hours on 24 cores (Apple M2 Ultra). Every reported
> solution was re-verified with PARI.
>
> The program was checked against brute force for 148 equations sigma(n) = 2n + c and others up to
> 2*10^7. It also reproduces the known terms of A077374 (to 10^24), A125246 and A028502 (to 10^20).
> The same search shows A087485 has no further terms below 10^28 (separate edit).

**Draft editor note, A087485 (edit before use):**

> Exhaustive search of all odd n <= 10^28 with sigma(n) = 2n - 6 (same computation as the A141548
> edit adding a(9)): the only solutions are 7, 15, 315, 1155, 815634435.

## 9. Reproducing the computation

Requirements: GMP and PARI/GP (Homebrew `gmp`, `pari`); about 20 GB of RAM for the 10^28 odd pass.

```
make
./sigsearch 1 2 -6 1e28 even -j 24 -d runs/even_1e28        # seconds
./sigsearch 1 2 -6 1e28 odd  -j 24 -d runs/odd_1e28 -L      # ~3 h on 24 Apple M2 Ultra cores
```

* `-d DIR` checkpoints progress; rerunning the same command resumes.
* Expected last lines: `# solutions: 52 592 2102272 9903520314283394042913882112` (even) and
  `# solutions: 7 15 315 1155 815634435` (odd).
* Quick sanity runs: `./sigsearch 1 2 -6 1e20 all` (≈ 10 s, the eight known terms); brute-force
  comparison in `tests/` (`brute.cpp`, `cases.txt`, `compare.py`).
