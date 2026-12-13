# OEIS submission candidates

Generated Nov 10 2026 by `tools/submissions.py` from the dbpal results (`results/`), the search log
(`results/search_log.jsonl`, which certifies each bound length by length) and the live OEIS entries
and revision histories. Proposed lines are in OEIS internal format (`%C` comment, `%Y` cross-reference,
`%H` link, `%K` keywords), ready to paste into the edit form; attribution uses _Jeff Sponaugle_.

**Legend:** 🟢 done (published in the OEIS) · 🔴 needed: a result of ours that is not in the OEIS yet · 🟡 not needed now: optional, or submitted and awaiting review (those say "submitted")

## Status at a glance

* 🔴 **Needed:** 5 bound comment(s) for A046479, A046480, A046481, A046482, A046484 (section 2); 5 b-files (section 3).
* 🟡 **Submitted, awaiting review:** nothing.
* 🟡 **Optional:** stronger bounds by parity for 14 sequences (section 2c, recommended); family cross-references / keyword for A046472, A046478, A046479, A046480, A046484 (section 2b); digit-count comments for 23 sequences (section 2d); 19 possible new sequences (section 4); tidying older bound comments in A046473, A046477, A046479 (ask the editors).
* 🟢 **Done (published):** new terms in A046478, A046479, A046480; 10 bound comments; your b-files: A007632, A007633, A029804, A029961, A029962, A029963, A029964, A029965, A029970, A060792, A099165, A182232, A182233, A182234, A249155, A249156, A249157, A249158, A250408, A250409, A250411, A250412, A259374, A259375, A259376, A259377, A259378, A259381, A259383, A259384, A259385, A259387, A259388, A259389, A259390.

### Prime sequences, A060792 and A393014

| Sequence | Bases | New terms | Bound comment | Family lines | Optional |
|---|---|---|---|---|---|
| A046472 | 2, 10 | — | 🟢 a(7) > 10^55<br>🟡 a(7) > 10^56 by parity | 🟡 family list, intersection, Cf. A393014, keyword more | — |
| A046473 | 3, 10 | — | 🟢 a(8) > 10^49<br>🟡 a(8) > 10^50 by parity | 🟢 complete | 🟡 "a(8) > 10^32" is superseded |
| A046474 | 4, 10 | — | 🟢 a(9) > 10^55<br>🟡 a(9) > 4^94 by parity | 🟢 complete | — |
| A046475 | 6, 10 | — | 🟢 a(10) > 10^55<br>🟡 a(10) > 6^72 by parity | 🟢 complete | — |
| A046476 | 7, 10 | — | 🟢 a(10) > 10^47<br>🟡 a(10) > 10^48 by parity | 🟢 complete | — |
| A046477 | 8, 10 | — | 🟢 a(11) > 10^55<br>🟡 a(11) > 10^56 by parity | 🟢 complete | 🟡 "a(11) > 10^34" is superseded |
| A046478 | 9, 10 | 🟢 a(9) | 🟢 a(10) > 10^51<br>🟡 a(10) > 10^52 by parity | 🟡 family list, intersection, keyword more | — |
| A046479 | 10, 11 | 🟢 a(10)-a(11) | 🔴 a(12) > 11^55 (edit your older one)<br>🟡 a(12) > 11^56 by parity | 🟡 family list, intersection | 🟡 "a(10) > 7.86174 * 10^18 using b-file at A029966" is obsolete<br>🟡 "a(10) > 10^36" is obsolete |
| A046480 | 10, 12 | 🟢 a(9) | 🔴 a(10) > 12^51 (edit your older one)<br>🟡 a(10) > 12^52 by parity | 🟡 family list, intersection, keyword more, De Geest credit | — |
| A046481 | 10, 13 | — | 🔴 a(11) > 13^49 (edit your older one)<br>🟡 a(11) > 10^56 by parity | 🟢 complete | — |
| A046482 | 10, 14 | — | 🔴 a(9) > 14^50 (edit your older one)<br>🟡 a(9) > 10^58 by parity | 🟢 complete | — |
| A046483 | 10, 15 | — | 🟢 a(8) > 15^51<br>🟡 a(8) > 10^62 by parity | 🟢 complete | — |
| A046484 | 10, 16 | — | 🔴 a(14) > 10^57 (edit your older one)<br>🟡 a(14) > 10^58 by parity | 🟡 intersection | — |
| A060792 | 2, 3 | — | 🟢 a(27) > 2^200<br>🟢 a(27) > 2^188 by parity | — | — |
| A393014 | 2, 9 | — | 🟢 a(10) > 9^55<br>🟡 a(10) > 2^178 by parity | — | — |

### b-files (numbers palindromic in two bases)

| Sequence | Bases | b-file in the OEIS | Proposed b-file |
|---|---|---|---|
| A007632 | 2, 10 | 1..213 | 🟢 1..213 |
| A007633 | 3, 10 | 1..150 | 🟢 1..150 |
| A029731 | 10, 16 | 1..202 | 🔴 1..226 (+24 terms beyond the approved 1..202) |
| A029804 | 8, 10 | 1..192 | 🟢 1..192 |
| A029961 | 4, 10 | 1..162 | 🟢 1..162 |
| A029962 | 5, 10 | 1..331 | 🟢 1..331 |
| A029963 | 6, 10 | 1..237 | 🟢 1..237 |
| A029964 | 7, 10 | 1..155 | 🟢 1..155 |
| A029965 | 9, 10 | 1..173 | 🟢 1..173 |
| A029966 | 10, 11 | 1..192 | 🔴 1..197 (+5 terms beyond the approved 1..192) |
| A029967 | 10, 12 | 1..191 | 🔴 1..201 (+10 terms beyond the approved 1..191) |
| A029968 | 10, 13 | 1..171 | 🔴 1..177 (+6 terms beyond the approved 1..171) |
| A029969 | 10, 14 | 1..193 | 🔴 1..201 (+8 terms beyond the approved 1..193) |
| A029970 | 10, 15 | 1..206 | 🟢 1..206 |
| A099165 | 10, 32 | 1..218 | 🟢 1..218 |
| A182232 | 2, 5 | 1..78 | 🟢 1..78 |
| A182233 | 2, 6 | 1..196 | 🟢 1..196 |
| A182234 | 2, 7 | 1..91 | 🟢 1..91 |
| A249155 | 6, 15 | 1..162 | 🟢 1..162 |
| A249156 | 5, 7 | 1..152 | 🟢 1..152 |
| A249157 | 11, 13 | 1..154 | 🟢 1..154 |
| A249158 | 7, 29 | 1..166 | 🟢 1..166 |
| A250408 | 10, 20 | 1..526 | 🟢 1..526 |
| A250409 | 10, 24 | 1..173 | 🟢 1..173 |
| A250411 | 10, 27 | 1..167 | 🟢 1..167 |
| A250412 | 10, 36 | 1..179 | 🟢 1..179 |
| A259374 | 3, 5 | 1..85 | 🟢 1..85 |
| A259375 | 3, 6 | 1..232 | 🟢 1..232 |
| A259376 | 4, 6 | 1..136 | 🟢 1..136 |
| A259377 | 3, 7 | 1..149 | 🟢 1..149 |
| A259378 | 4, 7 | 1..87 | 🟢 1..87 |
| A259381 | 3, 8 | 1..69 | 🟢 1..69 |
| A259383 | 5, 8 | 1..120 | 🟢 1..120 |
| A259384 | 6, 8 | 1..163 | 🟢 1..163 |
| A259385 | 2, 9 | 1..101 | 🟢 1..101 |
| A259387 | 4, 9 | 1..121 | 🟢 1..121 |
| A259388 | 5, 9 | 1..76 | 🟢 1..76 |
| A259389 | 6, 9 | 1..173 | 🟢 1..173 |
| A259390 | 7, 9 | 1..149 | 🟢 1..149 |

Re-run `python3 tools/submissions.py --refresh` after OEIS edits or more searching: it re-reads every
entry and its revision history, so the colours above always reflect the OEIS at generation time.

## Notes for every submission

* **Completeness.** Every bound below means *all* numbers under it were searched: each length
  (in the enumerated base) is logged as done only after the whole length finished. Lengths split
  across two machines count only when all parts used an identical, fingerprinted search plan.
  For a prime sequence, an even length that was not searched can still lie below its bound: an
  even-length palindrome in base b is a multiple of b+1, so it holds no prime (noted in section 2c).
* **Verification.** Every reported number was re-checked independently (GMP and a separate
  pure-Python checker: palindromic in both bases, Baillie-PSW for primality). For each sequence,
  every term already in the OEIS below the bound was re-found (none missing). The engines are
  cross-checked against brute force and against 14 full OEIS b-files (`make test`).
* **Method** (for a comment or a program link, if wanted): exhaustive meet-in-the-middle search.
  Fix the outer digits of a palindrome in one base; that fixes the leading digits in the other
  base and hence (palindrome) its trailing digits; matching middles are found by table lookup,
  ~N^(1/4) work for coprime bases. GPU (Apple Metal and NVIDIA CUDA) + CPU implementation, 'dbpal'.
* **b-files** are in `results/bfiles/` (format `n a(n)`, with `#` header lines that you may delete).

How to submit (one edit per sequence; editors review each):

1. Sign in at oeis.org, open the sequence, choose **Edit**.
2. For a b-file: upload it first (the b-file link on the edit page), then change the `%H` line.
3. Paste the lines below; put a short note in the edit summary, e.g. "exhaustive search to X with
   a GPU meet-in-the-middle program; new term(s) verified, primality proven (Pocklington)".
4. Keep each edit self-contained; several sequences of one family can be submitted the same day.
5. If you publish the program (e.g. on GitHub), a `%H` link to it can be added to A393014 and the
   entries whose terms it found, e.g. `%H A393014 Jeff Sponaugle, <a href="https://...">dbpal</a>, GPU
   search for numbers palindromic in two bases.`

## 1. New terms

🟢 Nothing left: every new term found so far is in the OEIS (published or pending review).

## 2. Bound comments (no new term)

Each line is a proposed `%C` comment; where an older bound comment exists it can be replaced.
"(yours)" marks your own earlier comment: edit it in place rather than adding a second one.
If you also take the parity step for the same entry (section 2c), submit that stronger bound instead:
it includes this one.

| | Sequence | Bases | Terms | Existing bound | Proposed comment |
|---|---|---|---|---|---|
| 🔴 | A046479 | 10, 11 | 11 | a(10) > 7.86174 * 10^18 using b-file at A029966. (now obsolete: a(10) is known); a(10) > 10^36 if it exists. (now obsolete: a(10) is known); a(12) > 11^50 (about 1.17*10^52), if it exists. (yours) | `a(12) > 11^55 (about 1.89*10^57), if it exists. - _Jeff Sponaugle_, Nov 10 2026` |
| 🔴 | A046480 | 10, 12 | 9 | a(10) > 12^49 (about 7.58*10^52), if it exists. (yours) | `a(10) > 12^51 (about 1.09*10^55), if it exists. - _Jeff Sponaugle_, Nov 10 2026` |
| 🔴 | A046481 | 10, 13 | 10 | a(11) > 13^43 (about 7.94*10^47), if it exists. (yours) | `a(11) > 13^49 (about 3.83*10^54), if it exists. - _Jeff Sponaugle_, Nov 10 2026` |
| 🔴 | A046482 | 10, 14 | 8 | a(9) > 14^46 (about 5.27*10^52), if it exists. (yours) | `a(9) > 14^50 (about 2.02*10^57), if it exists. - _Jeff Sponaugle_, Nov 10 2026` |
| 🔴 | A046484 | 10, 16 | 13 | a(14) > 10^51, if it exists. (yours) | `a(14) > 10^57, if it exists. - _Jeff Sponaugle_, Nov 10 2026` |

## 2b. Family consistency edits (optional; primes palindromic in bases 10 and b)

Most members of A046472-A046484 list the whole family in a `%Y` line, give the intersection of
A002385 (palindromic primes) with the primes palindromic in base b, carry the keyword `more`, and
credit Patrick De Geest by full name. The entries below lack some of that (checked against the
live entries). Make each block one edit together with the same entry's bound update (section 2 or 2c), so each sequence
is edited once. Existing `%Y` lines stay; a `%K` line replaces the current keywords, and a `%H` line
replaces the one that credits "P. De Geest".

### 🟡 A046472 (bases 10 and 2)

```
%Y A046472 Primes that are palindromic in bases 10 and b: A046473 (b=3), A046474 (b=4), A046475 (b=6), A046476 (b=7), A046477 (b=8), A046478 (b=9), A046479 (b=11), A046480 (b=12), A046481 (b=13), A046482 (b=14), A046483 (b=15), A046484 (b=16).
%Y A046472 Intersection of A002385 and A016041.
%Y A046472 Cf. A393014 (primes palindromic in bases 2 and 9).
%K A046472 nonn,hard,base,more
```

### 🟡 A046478 (bases 10 and 9)

```
%Y A046478 Primes that are palindromic in bases 10 and b: A046472 (b=2), A046473 (b=3), A046474 (b=4), A046475 (b=6), A046476 (b=7), A046477 (b=8), A046479 (b=11), A046480 (b=12), A046481 (b=13), A046482 (b=14), A046483 (b=15), A046484 (b=16).
%Y A046478 Intersection of A002385 and A029977.
%K A046478 nonn,hard,base,more
```

### 🟡 A046479 (bases 10 and 11)

```
%Y A046479 Primes that are palindromic in bases 10 and b: A046472 (b=2), A046473 (b=3), A046474 (b=4), A046475 (b=6), A046476 (b=7), A046477 (b=8), A046478 (b=9), A046480 (b=12), A046481 (b=13), A046482 (b=14), A046483 (b=15), A046484 (b=16).
%Y A046479 Intersection of A002385 and A029978.
```

### 🟡 A046480 (bases 10 and 12)

```
%Y A046480 Primes that are palindromic in bases 10 and b: A046472 (b=2), A046473 (b=3), A046474 (b=4), A046475 (b=6), A046476 (b=7), A046477 (b=8), A046478 (b=9), A046479 (b=11), A046481 (b=13), A046482 (b=14), A046483 (b=15), A046484 (b=16).
%Y A046480 Intersection of A002385 and A029979.
%K A046480 nonn,hard,base,more
%H A046480 Patrick De Geest, <a href="https://www.worldofnumbers.com/palpri.htm">World!Of Palindromic Primes</a>
```

### 🟡 A046484 (bases 10 and 16)

```
%Y A046484 Intersection of A002385 and A029732.
```

## 2c. Stronger bounds from parity (optional, recommended)

The searches prove more than the published comments say. An even-length palindrome in base b is a
multiple of b+1, so no prime (and, for some base pairs, no double palindrome) has an even number of
digits in either base. Skipping those lengths after the searched bound gives the bounds below.
Edit your published comment in place; the reason fits in the edit summary.

| | Sequence | Published | Proposed comment | Why |
|---|---|---|---|---|
| 🟡 | A046472 | a(7) > 10^55 | `a(7) > 10^56, if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 10^55 searched; no term has 56 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| 🟡 | A046473 | a(8) > 10^49 | `a(8) > 10^50, if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 10^49 searched; no term has 50 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| 🟡 | A046474 | a(9) > 10^55 | `a(9) > 4^94 (about 3.92*10^56), if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 10^55 searched; no term has 56 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime); no term has 94 digits in base 4 (an even-length base-4 palindrome is a multiple of 5, so not prime) |
| 🟡 | A046475 | a(10) > 10^55 | `a(10) > 6^72 (about 1.06*10^56), if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 10^55 searched; no term has 56 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime); no term has 72 digits in base 6 (an even-length base-6 palindrome is a multiple of 7, so not prime) |
| 🟡 | A046476 | a(10) > 10^47 | `a(10) > 10^48, if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 10^47 searched; no term has 48 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| 🟡 | A046477 | a(11) > 10^55 | `a(11) > 10^56, if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 10^55 searched; no term has 56 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| 🟡 | A046478 | a(10) > 10^51 | `a(10) > 10^52, if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 10^51 searched; no term has 52 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| 🟡 | A046479 | a(12) > 11^50 | `a(12) > 11^56 (about 2.08*10^58), if it exists. - _Jeff Sponaugle_, Nov 10 2026` | every base-11 length up to 55 searched except 54 (an even-length base-11 palindrome is a multiple of 12, so not prime); no term has 56 digits in base 11 (an even-length base-11 palindrome is a multiple of 12, so not prime) |
| 🟡 | A046480 | a(10) > 12^49 | `a(10) > 12^52 (about 1.31*10^56), if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 12^51 searched; no term has 52 digits in base 12 (an even-length base-12 palindrome is a multiple of 13, so not prime) |
| 🟡 | A046481 | a(11) > 13^43 | `a(11) > 10^56, if it exists. - _Jeff Sponaugle_, Nov 10 2026` | every base-13 length up to 49 searched except 48 (an even-length base-13 palindrome is a multiple of 14, so not prime); no term has 50 digits in base 13 (an even-length base-13 palindrome is a multiple of 14, so not prime); no term has 56 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| 🟡 | A046482 | a(9) > 14^46 | `a(9) > 10^58, if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 14^50 searched; no term has 58 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| 🟡 | A046483 | a(8) > 15^51 | `a(8) > 10^62, if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 15^51 searched; no term has 52 digits in base 15 (an even-length base-15 palindrome is a multiple of 16, so not prime); no term has 62 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| 🟡 | A046484 | a(14) > 10^51 | `a(14) > 10^58, if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 10^57 searched; no term has 58 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| 🟡 | A393014 | a(10) > 9^55 | `a(10) > 2^178 (about 3.83*10^53), if it exists. - _Jeff Sponaugle_, Nov 10 2026` | all numbers below 9^55 searched; no term has 56 digits in base 9 (an even-length base-9 palindrome is a multiple of 10, so not prime); no term has 178 digits in base 2 (an even-length base-2 palindrome is a multiple of 3, so not prime) |

## 2d. Digit counts of the terms (optional comments)

The parity rule behind section 2c also says something about every term, which most of these entries do
not state. Each line below is a proposed `%C` comment (exceptions are taken from the actual terms).

| | Sequence | Bases | Proposed comment |
|---|---|---|---|
| 🟡 | A029965 | 9, 10 | `All terms have an odd number of digits in base 9, since a palindrome with an even number of digits in base 9 is a multiple of 10, so it would end in 0 in base 10. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟢 | A029966 | 10, 11 | already stated in the entry |
| 🟡 | A046472 | 2, 10 | `Except for 3 (2 digits in base 2), all terms have an odd number of digits in both base 2 and base 10, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046473 | 3, 10 | `All terms have an odd number of digits in both base 3 and base 10, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046474 | 4, 10 | `Except for 5 (2 digits in base 4), all terms have an odd number of digits in both base 4 and base 10, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046475 | 6, 10 | `Except for 7 (2 digits in base 6), all terms have an odd number of digits in both base 6 and base 10, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046476 | 7, 10 | `All terms have an odd number of digits in both base 7 and base 10, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046477 | 8, 10 | `All terms have an odd number of digits in both base 8 and base 10, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046478 | 9, 10 | `All terms have an odd number of digits in both base 9 and base 10, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046479 | 10, 11 | `All terms have an odd number of digits in both base 10 and base 11, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046480 | 10, 12 | `Except for 11 (2 digits in base 10), all terms have an odd number of digits in both base 10 and base 12, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046481 | 10, 13 | `Except for 11 (2 digits in base 10), all terms have an odd number of digits in both base 10 and base 13, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046482 | 10, 14 | `Except for 11 (2 digits in base 10), all terms have an odd number of digits in both base 10 and base 14, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046483 | 10, 15 | `Except for 11 (2 digits in base 10), all terms have an odd number of digits in both base 10 and base 15, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A046484 | 10, 16 | `Except for 11 (2 digits in base 10), all terms have an odd number of digits in both base 10 and base 16, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A060792 | 2, 3 | `All terms have an odd number of digits in both base 2 and base 3, since a palindrome with an even number of digits in base 2 is a multiple of 3, so it would end in 0 in base 3; a palindrome with an even number of digits in base 3 is a multiple of 4, so it would end in 0 in base 2. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A182232 | 2, 5 | `All terms have an odd number of digits in base 5, since a palindrome with an even number of digits in base 5 is a multiple of 6, so it would end in 0 in base 2. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A182234 | 2, 7 | `All terms have an odd number of digits in base 7, since a palindrome with an even number of digits in base 7 is a multiple of 8, so it would end in 0 in base 2. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A259374 | 3, 5 | `All terms have an odd number of digits in base 5, since a palindrome with an even number of digits in base 5 is a multiple of 6, so it would end in 0 in base 3. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A259378 | 4, 7 | `All terms have an odd number of digits in base 7, since a palindrome with an even number of digits in base 7 is a multiple of 8, so it would end in 0 in base 4. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A259381 | 3, 8 | `All terms have an odd number of digits in base 8, since a palindrome with an even number of digits in base 8 is a multiple of 9, so it would end in 0 in base 3. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A259385 | 2, 9 | `All terms have an odd number of digits in base 9, since a palindrome with an even number of digits in base 9 is a multiple of 10, so it would end in 0 in base 2. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A259388 | 5, 9 | `All terms have an odd number of digits in base 9, since a palindrome with an even number of digits in base 9 is a multiple of 10, so it would end in 0 in base 5. - _Jeff Sponaugle_, Nov 10 2026` |
| 🟡 | A393014 | 2, 9 | `Except for 3 (2 digits in base 2), all terms have an odd number of digits in both base 2 and base 9, since a palindrome with an even number of digits in base k is a multiple of k + 1. - _Jeff Sponaugle_, Nov 10 2026` |

## 3. Extended b-files (numbers palindromic in two bases)

Each b-file is complete up to the stated bound and starts with the existing terms (checked equal).
Upload the file from `results/bfiles/` and replace the `%H` b-file line with the one given.

| | Sequence | Bases | Existing b-file | New b-file | New terms |
|---|---|---|---|---|---|
| 🔴 | A029731 | 10, 16 | 1..202 | 1..226 (all terms < 10^57) | 24 |
| 🔴 | A029966 | 10, 11 | 1..192 | 1..197 (all terms < 11^53) | 5 |
| 🔴 | A029967 | 10, 12 | 1..191 | 1..201 (all terms < 12^51) | 10 |
| 🔴 | A029968 | 10, 13 | 1..171 | 1..177 (all terms < 13^47) | 6 |
| 🔴 | A029969 | 10, 14 | 1..193 | 1..201 (all terms < 14^50) | 8 |

Proposed `%H` lines (the 🔴 ones):

```
%H A029731 Jeff Sponaugle, <a href="/A029731/b029731.txt">Table of n, a(n) for n = 1..226</a> (terms 1..81 from Robert G. Wilson v; all terms < 10^57)
%H A029966 Jeff Sponaugle, <a href="/A029966/b029966.txt">Table of n, a(n) for n = 1..197</a> (terms 1..79 from Ray Chandler and Robert G. Wilson v, terms 80..95 from Max Alekseyev; all terms < 11^53)
%H A029967 Jeff Sponaugle, <a href="/A029967/b029967.txt">Table of n, a(n) for n = 1..201</a> (terms 1..57 from Robert G. Wilson v; all terms < 12^51)
%H A029968 Jeff Sponaugle, <a href="/A029968/b029968.txt">Table of n, a(n) for n = 1..177</a> (terms 1..76 from Robert G. Wilson v; all terms < 13^47)
%H A029969 Jeff Sponaugle, <a href="/A029969/b029969.txt">Table of n, a(n) for n = 1..201</a> (terms 1..63 from Ray Chandler, terms 64..70 from Robert G. Wilson v; all terms < 14^50)
```

Where the data section is short of the limit, a few more terms could also be appended to `%S`;
usually the b-file is enough.

Searched, nothing beyond the OEIS data: A029970 (10,15; all terms < 15^51 confirmed), A250408 (10,20; all terms < 20^31 confirmed), A250409 (10,24; all terms < 24^29 confirmed), A250411 (10,27; all terms < 27^28 confirmed), A099165 (10,32; all terms < 10^40 confirmed), A250412 (10,36; all terms < 36^26 confirmed), A249157 (11,13; all terms < 13^36 confirmed), A007632 (2,10; all terms < 10^55 confirmed), A060792 (2,3; all terms < 3^117 confirmed), A182232 (2,5; all terms < 5^58 confirmed), A182233 (2,6; all terms < 6^65 confirmed), A182234 (2,7; all terms < 7^48 confirmed), A259385 (2,9; all terms < 9^55 confirmed), A007633 (3,10; all terms < 10^49 confirmed), A259374 (3,5; all terms < 5^58 confirmed), A259375 (3,6; all terms < 6^70 confirmed), A259377 (3,7; all terms < 7^48 confirmed), A259381 (3,8; all terms < 3^84 confirmed), A029961 (4,10; all terms < 10^55 confirmed), A259376 (4,6; all terms < 6^65 confirmed), A259378 (4,7; all terms < 7^48 confirmed), A259387 (4,9; all terms < 9^42 confirmed), A029962 (5,10; all terms < 10^54 confirmed), A249156 (5,7; all terms < 7^48 confirmed), A259383 (5,8; all terms < 5^58 confirmed), A259388 (5,9; all terms < 9^42 confirmed), A029963 (6,10; all terms < 10^55 confirmed), A249155 (6,15; all terms < 15^43 confirmed), A259384 (6,8; all terms < 6^65 confirmed), A259389 (6,9; all terms < 9^57 confirmed), A029964 (7,10; all terms < 10^47 confirmed), A249158 (7,29; all terms < 29^28 confirmed), A259390 (7,9; all terms < 9^42 confirmed), A029804 (8,10; all terms < 10^55 confirmed), A029965 (9,10; all terms < 10^51 confirmed).

## 4. Possible new sequences (optional)

Primes that are palindromic in two bases where the OEIS has no such sequence. An OEIS search for
the first terms of each list returned no match (last checked Oct 31 2026). The (10, b) ones would continue the
family A046472-A046484 (which stops at b = 16); the others are the primes in an existing
"palindromic in bases b1 and b2" sequence (cross-reference it). Editors may consider some of these
too sparse or too arbitrary; submit only the ones you find worthwhile.

* 🟡 **Primes that are palindromic in bases 10 and 20** (primes in A250408); complete below 20^31 (about 2.15*10^40): 2, 3, 5, 7, 11, 1917191, 145813396492606294693318541, 12345009773704925152940737790054321
* 🟡 **Primes that are palindromic in bases 10 and 24** (primes in A250409); complete below 24^29 (about 1.06*10^40): 2, 3, 5, 7, 11, 1851581, 3673763, 7865687, 726674454476627, 37872782328727873, 95528099096969099082559
* 🟡 **Primes that are palindromic in bases 10 and 27** (primes in A250411); complete below 27^28 (about 1.20*10^40): 2, 3, 5, 7, 11, 757, 919, 10301, 1975783979793875791, 92723610384148301632729
* 🟡 **Primes that are palindromic in bases 10 and 32** (primes in A099165); complete below 10^40: 2, 3, 5, 7, 11, 19891, 10894711311749801, 13150353235305131, 17624701910742671, 16883812041873367076337814021838861
* 🟡 **Primes that are palindromic in bases 10 and 36** (primes in A250412); complete below 36^26 (about 2.91*10^40): 2, 3, 5, 7, 11, 30803, 3315133, 111471214393412174111, 33567980330440491719404403308976533
* 🟡 **Primes that are palindromic in bases 2 and 6** (primes in A182233); complete below 6^65 (about 3.80*10^50): 3, 5, 7, 85093, 129956651976247, 9027418797989294431, 34579344526412674075223, 540770568795997877440747003, 493729853550986902109639562979, 133957498046208178608172058508570751379
* 🟡 **Primes that are palindromic in bases 2 and 7** (primes in A182234); complete below 7^48 (about 3.67*10^40): 3, 5, 107, 257, 1566399158893, 2059577471782805986901831467
* 🟡 **Primes that are palindromic in bases 3 and 5** (primes in A259374); complete below 5^58 (about 3.47*10^40): 2, 1667, 635730140688854381713947926325539
* 🟡 **Primes that are palindromic in bases 3 and 6** (primes in A259375); complete below 6^70 (about 2.96*10^54): 2, 78526951, 189403700304176275112370190723561706238418229
* 🟡 **Primes that are palindromic in bases 3 and 8** (primes in A259381); complete below 3^84 (about 1.20*10^40): 2, 1554173, 9154421879941826706077226079
* 🟡 **Primes that are palindromic in bases 4 and 6** (primes in A259376); complete below 6^65 (about 3.80*10^50): 2, 3, 5, 7517, 69313, 322509617, 6372205983137069544853
* 🟡 **Primes that are palindromic in bases 4 and 7** (primes in A259378); complete below 7^48 (about 3.67*10^40): 2, 3, 5, 257, 424623193
* 🟡 **Primes that are palindromic in bases 4 and 9** (primes in A259387); complete below 9^42 (about 1.20*10^40): 2, 3, 5, 373, 16319, 1181729, 22346657910193902193
* 🟡 **Primes that are palindromic in bases 5 and 7** (primes in A249156); complete below 7^48 (about 3.67*10^40): 2, 3, 34853363, 4359505255951
* 🟡 **Primes that are palindromic in bases 5 and 9** (primes in A259388); complete below 9^42 (about 1.20*10^40): 2, 3, 109, 701, 47653
* 🟡 **Primes that are palindromic in bases 6 and 15** (primes in A249155); complete below 15^43 (about 3.73*10^50): 2, 3, 5, 7, 1627, 1777, 52201, 89731777, 4597931032867, 6953069365619265023329, 11397145769735915135407, 340081611711521780932476199, 355971209534794822452639919
* 🟡 **Primes that are palindromic in bases 6 and 8** (primes in A259384); complete below 6^65 (about 3.80*10^50): 2, 3, 5, 7, 116755331881, 15813860880803, 6561870189686046211609, 36808172245371104292023
* 🟡 **Primes that are palindromic in bases 6 and 9** (primes in A259389); complete below 9^57 (about 2.47*10^54): 2, 3, 5, 7, 191, 2295481, 61281793, 25237844535689857919, 7437875238052201437091, 70185808353033086807480636273678342496252011303749
* 🟡 **Primes that are palindromic in bases 7 and 29** (primes in A249158); complete below 29^28 (about 8.85*10^40): 2, 3, 5, 13907, 1657740313, 2181959871705099791966033339

## 5. Your edits in the OEIS revision histories

From the latest page of each revision history (fetched Nov 10 2026 10:06);
older edits drop off that page, so the status tables above read the published entries instead.

| Sequence | Your edits | OEIS status |
|---|---|---|
| A007632 | b-file 1..213 (Oct 31 2026)<br>b-file 1..213 (Oct 31 2026)<br>b-file 1..213 (Oct 31 2026) | 🟢 published Nov 01 2026 (#105) |
| A007633 | b-file 1..150 (Oct 31 2026) | 🟢 published Nov 01 2026 (#95) |
| A029731 | b-file 1..81 (Oct 31 2026)<br>b-file 1..202 (Oct 31 2026)<br>b-file 1..202 (Oct 31 2026) | 🟢 published Nov 01 2026 (#48) |
| A029804 | b-file 1..75 (Oct 31 2026)<br>b-file 1..192 (Oct 31 2026)<br>b-file 1..192 (Oct 31 2026) | 🟢 published Nov 01 2026 (#55) |
| A029961 | b-file 1..162 (Oct 31 2026)<br>b-file 1..162 (Oct 31 2026)<br>b-file 1..162 (Oct 31 2026) | 🟢 published Nov 01 2026 (#33) |
| A029962 | b-file 1..79 (Oct 31 2026)<br>b-file 1..331 (Oct 31 2026)<br>b-file 1..331 (Oct 31 2026) | 🟢 published Nov 01 2026 (#32) |
| A029963 | b-file 1..237 (Oct 31 2026)<br>b-file 1..237 (Oct 31 2026) | 🟢 published Nov 01 2026 (#29) |
| A029965 | b-file 1..173 (Nov 02 2026) | 🟢 published Nov 02 2026 (#35) |
| A029966 | b-file 1..192 (Nov 02 2026) | 🟢 published Nov 02 2026 (#61) |
| A029967 | b-file 1..191 (Nov 02 2026)<br>link (Nov 02 2026) | 🟢 published Nov 02 2026 (#37) |
| A029968 | b-file 1..171 (Nov 02 2026) | 🟢 published Nov 02 2026 (#34) |
| A029969 | b-file 1..193 (Nov 02 2026) | 🟢 published Nov 08 2026 (#45) |
| A029970 | b-file 1..206 (Nov 02 2026)<br>b-file 1..206 (Nov 02 2026) | 🟢 published Nov 02 2026 (#42) |
| A046472 | comment `a(7) > 10^55, if it exists.` (Oct 11 2026)<br>link (Oct 11 2026) | 🟢 published Oct 11 2026 (#34) |
| A046473 | comment `a(8) > 10^49, if it exists.` (Oct 11 2026) | 🟢 published Oct 11 2026 (#36) |
| A046474 | comment `a(9) > 10^55, if it exists.` (Oct 11 2026) | 🟢 published Oct 11 2026 (#23) |
| A046475 | comment `a(10) > 10^55, if it exists.` (Oct 11 2026) | 🟢 published Oct 11 2026 (#28) |
| A046476 | comment `a(10) > 10^47, if it exists.` (Oct 11 2026) | 🟢 published Oct 11 2026 (#36) |
| A046477 | comment `a(11) > 10^55, if it exists.` (Oct 11 2026) | 🟢 published Oct 12 2026 (#54) |
| A046478 | a(9); comment `a(10) > 10^49, if it exists.` (Oct 06 2026)<br>comment `a(10) > 10^51, if it exists.` (Oct 11 2026) | 🟢 published Oct 12 2026 (#23) |
| A046479 | a(10)-a(11); comment `a(12) > 11^45 (about 7.29*10^46), if it exists.` (Oct 03 2026)<br>comment `a(12) > 11^50 (about 1.17*10^52), if it exists.` (Oct 11 2026) | 🟢 published Oct 12 2026 (#29) |
| A046480 | a(9); comment `a(10) > 12^49 (about 7.58*10^52), if it exists.` (Oct 03 2026) | 🟢 published Oct 03 2026 (#20) |
| A046481 | comment `a(11) > 13^43 (about 7.94*10^47), if it exists.` (Oct 11 2026) | 🟢 published Oct 11 2026 (#27) |
| A046482 | comment `a(9) > 14^46 (about 5.27*10^52), if it exists. -Jeff Sponaugle, Oct 13 2026` (Oct 13 2026)<br>comment `a(9) > 14^46 (about 5.27*10^52), if it exists.` (Oct 13 2026) | 🟢 published Oct 14 2026 (#31) |
| A046483 | comment `a(8) > 15^51 (about 9.56*10^59), if it exists.` (Oct 13 2026) | 🟢 published Oct 14 2026 (#23) |
| A046484 | comment `a(14) > 10^51, if it exists.` (Oct 13 2026) | 🟢 published Oct 14 2026 (#39) |
| A060792 | b-file 1..25 (Oct 21 2026)<br>b-file 1..25 (Oct 21 2026)<br>b-file 1..26 (Oct 22 2026)<br>link (Oct 22 2026) | 🟢 published Nov 04 2026 (#135) |
| A099165 | b-file 1..218 (Nov 02 2026)<br>link (Nov 02 2026) | 🟢 published Nov 02 2026 (#37) |
| A182232 | b-file 1..78 (Nov 02 2026) | 🟢 published Nov 02 2026 (#31) |
| A182233 | b-file 1..196 (Nov 02 2026) | 🟢 published Nov 02 2026 (#32) |
| A182234 | b-file 1..91 (Nov 02 2026) | 🟢 published Nov 02 2026 (#36) |
| A249155 | b-file 1..162 (Nov 02 2026) | 🟢 published Nov 02 2026 (#27) |
| A249156 | b-file 1..152 (Nov 02 2026) | 🟢 published Nov 02 2026 (#42) |
| A249157 | b-file 1..154 (Nov 02 2026) | 🟢 published Nov 02 2026 (#29) |
| A249158 | b-file 1..166 (Nov 02 2026) | 🟢 published Nov 02 2026 (#25) |
| A250408 | b-file 1..526 (Nov 02 2026) | 🟢 published Nov 02 2026 (#27) |
| A250409 | b-file 1..173 (Nov 02 2026) | 🟢 published Nov 02 2026 (#20) |
| A250411 | b-file 1..167 (Nov 02 2026) | 🟢 published Nov 02 2026 (#16) |
| A250412 | b-file 1..179 (Nov 02 2026) | 🟢 published Nov 02 2026 (#19) |
| A259374 | b-file 1..85 (Nov 02 2026) | 🟢 published Nov 02 2026 (#37) |
| A259375 | b-file 1..232 (Nov 02 2026) | 🟢 published Nov 02 2026 (#28) |
| A259376 | b-file 1..136 (Nov 02 2026) | 🟢 published Nov 03 2026 (#16) |
| A259377 | b-file 1..149 (Nov 02 2026) | 🟢 published Nov 03 2026 (#27) |
| A259378 | b-file 1..87 (Nov 02 2026) | 🟢 published Nov 03 2026 (#21) |
| A259381 | b-file 1..69 (Nov 02 2026) | 🟢 published Nov 03 2026 (#19) |
| A259383 | b-file 1..120 (Nov 02 2026) | 🟢 published Nov 03 2026 (#21) |
| A259384 | b-file 1..163 (Nov 02 2026) | 🟢 published Nov 03 2026 (#21) |
| A259385 | b-file 1..101 (Nov 02 2026) | 🟢 published Nov 03 2026 (#36) |
| A259387 | b-file 1..121 (Nov 03 2026) | 🟢 published Nov 03 2026 (#15) |
| A259388 | b-file 1..76 (Nov 03 2026) | 🟢 published Nov 03 2026 (#16) |
| A259389 | b-file 1..173 (Nov 03 2026) | 🟢 published Nov 03 2026 (#17) |
| A259390 | b-file 1..149 (Nov 03 2026) | 🟢 published Nov 03 2026 (#12) |
| A393014 | comment `a(10) > 9^55 (about 3.04*10^52), if it exists.` (Oct 13 2026) | 🟢 published Oct 14 2026 (#64) |

Editor notes:

* A029966, OEIS Server (Nov 02 2026): Installed new b-file as b029966.txt. Old b-file is now b029966_4.txt.
* A029967, OEIS Server (Nov 02 2026): Installed new b-file as b029967.txt. Old b-file is now b029967_2.txt.
* A029968, OEIS Server (Nov 02 2026): Installed new b-file as b029968.txt. Old b-file is now b029968_2.txt.
* A029969, OEIS Server (Nov 02 2026): Installed new b-file as b029969.txt. Old b-file is now b029969_2.txt.
* A029970, OEIS Server (Nov 02 2026): Installed new b-file as b029970.txt. Old b-file is now b029970_2.txt.
* A029731, OEIS Server (Nov 01 2026): Installed new b-file as b029731.txt. Old b-file is now b029731_3.txt.
* A250408, OEIS Server (Nov 02 2026): Installed new b-file as b250408.txt. Old b-file is now b250408_1.txt.
* A250409, OEIS Server (Nov 02 2026): Installed new b-file as b250409.txt. Old b-file is now b250409_1.txt.
* A250411, OEIS Server (Nov 02 2026): Installed new b-file as b250411.txt. Old b-file is now b250411_1.txt.
* A099165, OEIS Server (Nov 02 2026): Installed new b-file as b099165.txt. Old b-file is now b099165_3.txt.
* A250412, OEIS Server (Nov 02 2026): Installed new b-file as b250412.txt. Old b-file is now b250412_1.txt.
* A249157, OEIS Server (Nov 02 2026): Installed new b-file as b249157.txt. Old b-file is now b249157_1.txt.
* A007632, OEIS Server (Nov 01 2026): Installed new b-file as b007632.txt. Old b-file is now b007632_5.txt.
* A060792, OEIS Server (Nov 04 2026): Installed new b-file as b060792.txt. Old b-file is now b060792_5.txt.
* A060792, Alper Ferudun (Oct 22 2026): Checked b060792_5.txt: all 26 terms are palindromes in bases 2 and 3, strictly increasing, and a(26) is the T=123 term confirmed above.
* A060792, Alper Ferudun (Oct 21 2026): Checked b060792_4.txt: all 25 terms are palindromes in bases 2 and 3, strictly increasing, and a(25) is the T=121 term confirmed above.
* A182232, OEIS Server (Nov 02 2026): Installed new b-file as b182232.txt. Old b-file is now b182232_2.txt.
* A182233, OEIS Server (Nov 02 2026): Installed new b-file as b182233.txt. Old b-file is now b182233_1.txt.
* A182234, OEIS Server (Nov 02 2026): Installed new b-file as b182234.txt. Old b-file is now b182234_1.txt.
* A259385, OEIS Server (Nov 03 2026): Installed new b-file as b259385.txt. Old b-file is now b259385_2.txt.
* A007633, OEIS Server (Nov 01 2026): Installed new b-file as b007633.txt. Old b-file is now b007633_6.txt.
* A007633, Andrew Howroyd (Oct 31 2026): I think it would be clearer in these cases to put the all terms < 10^49 first?
* A259374, OEIS Server (Nov 02 2026): Installed new b-file as b259374.txt. Old b-file is now b259374_1.txt.
* A259375, OEIS Server (Nov 02 2026): Installed new b-file as b259375.txt. Old b-file is now b259375_1.txt.
* A259377, OEIS Server (Nov 03 2026): Installed new b-file as b259377.txt. Old b-file is now b259377_1.txt.
* A259381, OEIS Server (Nov 03 2026): Installed new b-file as b259381.txt. Old b-file is now b259381_1.txt.
* A029961, OEIS Server (Nov 01 2026): Installed new b-file as b029961.txt. Old b-file is now b029961_3.txt.
* A259376, OEIS Server (Nov 03 2026): Installed new b-file as b259376.txt. Old b-file is now b259376_1.txt.
* A259378, OEIS Server (Nov 03 2026): Installed new b-file as b259378.txt. Old b-file is now b259378_1.txt.
* A259387, OEIS Server (Nov 03 2026): Installed new b-file as b259387.txt. Old b-file is now b259387_1.txt.
* A029962, OEIS Server (Nov 01 2026): Installed new b-file as b029962.txt. Old b-file is now b029962_3.txt.
* A249156, OEIS Server (Nov 02 2026): Installed new b-file as b249156.txt. Old b-file is now b249156_2.txt.
* A259383, OEIS Server (Nov 03 2026): Installed new b-file as b259383.txt. Old b-file is now b259383_1.txt.
* A259388, OEIS Server (Nov 03 2026): Installed new b-file as b259388.txt. Old b-file is now b259388_1.txt.
* A029963, OEIS Server (Nov 01 2026): Installed new b-file as b029963.txt. Old b-file is now b029963_2.txt.
* A249155, OEIS Server (Nov 02 2026): Installed new b-file as b249155.txt. Old b-file is now b249155_2.txt.
* A259384, OEIS Server (Nov 03 2026): Installed new b-file as b259384.txt. Old b-file is now b259384_1.txt.
* A259389, OEIS Server (Nov 03 2026): Installed new b-file as b259389.txt. Old b-file is now b259389_1.txt.
* A249158, OEIS Server (Nov 02 2026): Installed new b-file as b249158.txt. Old b-file is now b249158_1.txt.
* A259390, OEIS Server (Nov 03 2026): Installed new b-file as b259390.txt. Old b-file is now b259390_1.txt.
* A029804, OEIS Server (Nov 01 2026): Installed new b-file as b029804.txt. Old b-file is now b029804_3.txt.
* A029965, OEIS Server (Nov 02 2026): Installed new b-file as b029965.txt. Old b-file is now b029965_2.txt.

## Appendix A. Certified bounds per base pair

"Searched below" is the bound for all terms (every length up to it searched). "Also searched" lists the
lengths of the enumerated base searched beyond it: complete ones count for the prime sequence where the
lengths between them are even (section 2c), and partly searched ones (finished parts of a split length)
count for nothing until the rest is searched with the same plan. GPU hours cover every logged search of the pair.

| Bases | Searched below | Also searched | GPU hours logged |
|---|---|---|---|
| 2, 3 | 3^117 (about 6.66*10^55) | complete: 121, 123, 125 | 352.33 |
| 2, 5 | 5^58 (about 3.47*10^40) | — | 0.01 |
| 2, 6 | 6^65 (about 3.80*10^50) | — | 0.05 |
| 2, 7 | 7^48 (about 3.67*10^40) | — | 0.01 |
| 2, 9 | 9^55 (about 3.04*10^52) | — | 36.01 |
| 2, 10 | 10^55 (about 1.00*10^55) | — | 11.48 |
| 3, 5 | 5^58 (about 3.47*10^40) | — | 0.09 |
| 3, 6 | 6^70 (about 2.96*10^54) | — | 0.01 |
| 3, 7 | 7^48 (about 3.67*10^40) | — | 0.05 |
| 3, 8 | 3^84 (about 1.20*10^40) | — | 0.01 |
| 3, 10 | 10^49 (about 1.00*10^49) | — | 15.55 |
| 4, 6 | 6^65 (about 3.80*10^50) | — | 0.06 |
| 4, 7 | 7^48 (about 3.67*10^40) | — | 0.02 |
| 4, 9 | 9^42 (about 1.20*10^40) | — | 0.02 |
| 4, 10 | 10^55 (about 1.00*10^55) | — | 13.29 |
| 5, 7 | 7^48 (about 3.67*10^40) | — | 0.34 |
| 5, 8 | 5^58 (about 3.47*10^40) | — | 0.04 |
| 5, 9 | 9^42 (about 1.20*10^40) | — | 0.04 |
| 5, 10 | 10^54 (about 1.00*10^54) | — | 0.00 |
| 6, 8 | 6^65 (about 3.80*10^50) | — | 0.06 |
| 6, 9 | 9^57 (about 2.47*10^54) | — | 0.01 |
| 6, 10 | 10^55 (about 1.00*10^55) | — | 16.46 |
| 6, 15 | 15^43 (about 3.73*10^50) | — | 0.08 |
| 7, 9 | 9^42 (about 1.20*10^40) | — | 0.11 |
| 7, 10 | 10^47 (about 1.00*10^47) | — | 6.00 |
| 7, 29 | 29^28 (about 8.85*10^40) | — | 0.16 |
| 8, 10 | 10^55 (about 1.00*10^55) | — | 13.92 |
| 9, 10 | 10^51 (about 1.00*10^51) | — | 23.65 |
| 10, 11 | 11^53 (about 1.56*10^55) | complete: 55 | 474.47 |
| 10, 12 | 12^51 (about 1.09*10^55) | — | 54.23 |
| 10, 13 | 13^47 (about 2.27*10^52) | complete: 49; partly: 51 (56/64 parts) | 440.22 |
| 10, 14 | 14^50 (about 2.02*10^57) | — | 206.43 |
| 10, 15 | 15^51 (about 9.56*10^59) | — | 1.05 |
| 10, 16 | 10^57 (about 1.00*10^57) | — | 81.90 |
| 10, 20 | 20^31 (about 2.15*10^40) | — | 0.00 |
| 10, 24 | 24^29 (about 1.06*10^40) | — | 0.00 |
| 10, 27 | 27^28 (about 1.20*10^40) | — | 0.10 |
| 10, 32 | 10^40 (about 1.00*10^40) | — | 0.00 |
| 10, 36 | 36^26 (about 2.91*10^40) | — | 0.00 |
| 11, 13 | 13^36 (about 1.26*10^40) | — | 0.04 |

## Appendix B. Primality certificates of the new prime terms

None needed: every new prime term found so far is published in the OEIS.

Pocklington's theorem: if N-1 = F*R with F > sqrt(N), and for every prime q dividing F some base a
satisfies a^(N-1) = 1 (mod N) and gcd(a^((N-1)/q) - 1, N) = 1, then N is prime. Here N-1 is factored
completely; prime factors above 10^12 are certified the same way (recursively), smaller ones by
trial division. Regenerate with `python3 tools/certify.py N`.

