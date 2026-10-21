# OEIS submission candidates

Generated Oct 19 2026 by `tools/submissions.py` from the dbpal results (`results/`), the search log
(`results/search_log.jsonl`, which certifies each bound length by length) and the live OEIS entries
and revision histories. Proposed lines are in OEIS internal format (`%C` comment, `%Y` cross-reference,
`%H` link, `%K` keywords), ready to paste into the edit form; attribution uses _Jeff Sponaugle_.

**Legend:** 🟢 published in the OEIS · 🟡 submitted, awaiting review · 🔴 still to do · ⚪ optional

## Status at a glance

* 🔴 **Still to do:** family cross-references / keyword for A046472, A046478, A046479, A046480, A046484 (section 2b); 39 b-files (section 3).
* 🟡 **Awaiting review:** A060792 (edit by Jason Yuen and Richard Jones; see *Edits by others awaiting review* below).
* 🟢 **Published:** new terms in A046478, A046479, A046480, A060792; 15 bound comments; your b-files: A060792.
* ⚪ **Optional:** stronger bounds by parity for 12 sequences (section 2c, recommended); 19 possible new sequences (section 4); tidying older bound comments in A046473, A046477, A046479, A060792 (ask the editors).

### Prime sequences, A060792 and A393014

| Sequence | Bases | New terms | Bound comment | Family lines | Optional |
|---|---|---|---|---|---|
| A046472 | 2, 10 | — | 🟢 a(7) > 10^55<br>⚪ a(7) > 10^56 by parity | 🔴 family list, intersection, Cf. A393014, keyword more | — |
| A046473 | 3, 10 | — | 🟢 a(8) > 10^49<br>⚪ a(8) > 10^50 by parity | 🟢 complete | ⚪ "a(8) > 10^32" is superseded |
| A046474 | 4, 10 | — | 🟢 a(9) > 10^55<br>⚪ a(9) > 4^94 by parity | 🟢 complete | — |
| A046475 | 6, 10 | — | 🟢 a(10) > 10^55<br>⚪ a(10) > 6^72 by parity | 🟢 complete | — |
| A046476 | 7, 10 | — | 🟢 a(10) > 10^47<br>⚪ a(10) > 10^48 by parity | 🟢 complete | — |
| A046477 | 8, 10 | — | 🟢 a(11) > 10^55<br>⚪ a(11) > 10^56 by parity | 🟢 complete | ⚪ "a(11) > 10^34" is superseded |
| A046478 | 9, 10 | 🟢 a(9) | 🟢 a(10) > 10^51<br>⚪ a(10) > 10^52 by parity | 🔴 family list, intersection, keyword more | — |
| A046479 | 10, 11 | 🟢 a(10)-a(11) | 🟢 a(12) > 11^50 | 🔴 family list, intersection | ⚪ "a(10) > 7.86174 * 10^18 using b-file at A029966" is obsolete<br>⚪ "a(10) > 10^36" is obsolete |
| A046480 | 10, 12 | 🟢 a(9) | 🟢 a(10) > 12^49<br>⚪ a(10) > 10^54 by parity | 🔴 family list, intersection, keyword more, De Geest credit | — |
| A046481 | 10, 13 | — | 🟢 a(11) > 13^43<br>⚪ a(11) > 10^50 by parity | 🟢 complete | — |
| A046482 | 10, 14 | — | 🟢 a(9) > 14^46 | 🟢 complete | — |
| A046483 | 10, 15 | — | 🟢 a(8) > 15^51<br>⚪ a(8) > 10^62 by parity | 🟢 complete | — |
| A046484 | 10, 16 | — | 🟢 a(14) > 10^51<br>⚪ a(14) > 16^44 by parity | 🔴 intersection | — |
| A060792 | 2, 3 | 🟢 a(18)-a(21) in the b-file | 🟢 a(22) > 3^117<br>🟡 a(22) > 2^188 by parity (in a pending edit by others) | — | ⚪ "a(18) (if it exists) is greater than 3^93" is obsolete |
| A393014 | 2, 9 | — | 🟢 a(10) > 9^55<br>⚪ a(10) > 2^178 by parity | — | — |

### b-files (numbers palindromic in two bases)

| Sequence | Bases | b-file in the OEIS | Proposed b-file |
|---|---|---|---|
| A007632 | 2, 10 | 1..175 | 🔴 1..183 (+8 terms) |
| A007633 | 3, 10 | 1..99 | 🔴 1..150 (+51 terms) |
| A029731 | 10, 16 | 1..81 | 🔴 1..202 (+121 terms) |
| A029804 | 8, 10 | 1..75 | 🔴 1..192 (+117 terms) |
| A029961 | 4, 10 | 1..56 | 🔴 1..162 (+106 terms) |
| A029962 | 5, 10 | 1..79 | 🔴 1..200 (+121 terms) |
| A029963 | 6, 10 | 1..102 | 🔴 1..237 (+135 terms) |
| A029964 | 7, 10 | 1..65 | 🔴 1..155 (+90 terms) |
| A029965 | 9, 10 | 1..66 | 🔴 1..173 (+107 terms) |
| A029966 | 10, 11 | 1..95 | 🔴 1..185 (+90 terms) |
| A029967 | 10, 12 | 1..57 | 🔴 1..190 (+133 terms) |
| A029968 | 10, 13 | 1..76 | 🔴 1..167 (+91 terms) |
| A029969 | 10, 14 | 1..70 | 🔴 1..186 (+116 terms) |
| A029970 | 10, 15 | 1..72 | 🔴 1..206 (+134 terms) |
| A099165 | 10, 32 | 1..115 | 🔴 1..218 (+103 terms) |
| A182232 | 2, 5 | 1..25 | 🔴 1..62 (+37 terms) |
| A182233 | 2, 6 | 1..70 | 🔴 1..174 (+104 terms) |
| A182234 | 2, 7 | 1..31 | 🔴 1..72 (+41 terms) |
| A249155 | 6, 15 | 1..71 | 🔴 1..162 (+91 terms) |
| A249156 | 5, 7 | 1..72 | 🔴 1..152 (+80 terms) |
| A249157 | 11, 13 | 1..69 | 🔴 1..154 (+85 terms) |
| A249158 | 7, 29 | 1..80 | 🔴 1..166 (+86 terms) |
| A250408 | 10, 20 | 1..85 | 🔴 1..222 (+137 terms) |
| A250409 | 10, 24 | 1..99 | 🔴 1..173 (+74 terms) |
| A250411 | 10, 27 | 1..84 | 🔴 1..167 (+83 terms) |
| A250412 | 10, 36 | 1..93 | 🔴 1..179 (+86 terms) |
| A259374 | 3, 5 | 1..39 | 🔴 1..85 (+46 terms) |
| A259375 | 3, 6 | 1..64 | 🔴 1..154 (+90 terms) |
| A259376 | 4, 6 | 1..64 | 🔴 1..136 (+72 terms) |
| A259377 | 3, 7 | 1..72 | 🔴 1..149 (+77 terms) |
| A259378 | 4, 7 | 1..48 | 🔴 1..87 (+39 terms) |
| A259381 | 3, 8 | 1..43 | 🔴 1..69 (+26 terms) |
| A259383 | 5, 8 | 1..67 | 🔴 1..120 (+53 terms) |
| A259384 | 6, 8 | 1..74 | 🔴 1..163 (+89 terms) |
| A259385 | 2, 9 | 1..69 | 🔴 1..101 (+32 terms) |
| A259387 | 4, 9 | 1..57 | 🔴 1..121 (+64 terms) |
| A259388 | 5, 9 | 1..40 | 🔴 1..76 (+36 terms) |
| A259389 | 6, 9 | 1..57 | 🔴 1..173 (+116 terms) |
| A259390 | 7, 9 | 1..86 | 🔴 1..149 (+63 terms) |

### Edits by others awaiting review

**🟡 A060792** — status *proposed* (latest revision #121, Oct 19 2026):

* proposed comments: "a(21) has been on Patrick de Geest's website for a couple of months -- a(22) has a better lower bound than given here -- it is >2^188. - Richard Jones, Oct 17 2026"
* discussion, Alper Ferudun (Oct 19 2026): Your parity argument checks out: an even-length base-3 palindrome is divisible by 4 and an even-length binary one by 3, so with all 117-trit numbers searched the next term has 189 bits, i.e., is > 2^188.
* discussion, Michel Marcus (Oct 17 2026): then can you add link to Patrick de Geest's website page
* discussion, Alper Ferudun (Oct 15 2026): I obtain 2^188/3^117 approximately 5.89457, so the proposed bound would be stronger. I could not verify a(22) > 2^188; please provide a supporting reference, proof or reproducible exhaustive-search result.
* discussion, Richard Jones (Oct 15 2026): If you are finding dual palindromes in bases (X,Y) with Y >X (in this case X=2 and Y=3) -- then every even digit length in base Y cannot have a dual palindrome. Therefore only odd trit lengths T can have dual palindromes. Furthermore if Y=X+1 (which is true for (2,3)) then every even length in base X also cannot have a dual palindrome. Space doesn't permit but this is elementary number theory. I did this exhaustive search at T=117 a couple of months ago and posted the solution on Patrick de Geest's World Of Numbers website. I noticed someone a few days ago posted it on here but I don't know if they did the search or grabbed the solution from World Of Numbers. But the next solution cannot be in T=118 (even lengths don't have them) and cannot be in the bit length 188 of T=119 (because of the second criteria above) -- so any next solution must be in the bit length 189 of T=119 -- hence the lower bound for the next solution is >2^188 NOT the lesser bound of 3^117.
* discussion, Richard Jones (Oct 15 2026): Arrgh -- I pressed too soon --- I didn't fully explain rule 1) in the above post --- That rule applies only when X divides Y+1 (i.e. here 2 divides 3+1) -- also I misspoke towatds the end --- the next solution doesn't have to be in bit length 189 BUT that is the smallest bit length it could exist. Hope this clarifies the confusion the previous post would have created.
* discussion, Jason Yuen (Oct 15 2026): Your comment needs a signature. See https://oeis.org/wiki/Style_Sheet#Signing_your_name_when_you_contribute_to_an_existing_sequence

Re-run `python3 tools/submissions.py --refresh` after OEIS edits or more searching: it re-reads every
entry and its revision history, so the colours above always reflect the OEIS at generation time.

## Notes for every submission

* **Completeness.** Every bound below means *all* numbers under it were searched: each length
  (in the enumerated base) is logged as done only after the whole length finished. Lengths split
  across two machines count only when all parts used an identical, fingerprinted search plan.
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

🟢 Nothing left: every bound comment is in the OEIS (published or pending; see the status table).

## 2b. Family consistency edits (primes palindromic in bases 10 and b)

Most members of A046472-A046484 list the whole family in a `%Y` line, give the intersection of
A002385 (palindromic primes) with the primes palindromic in base b, carry the keyword `more`, and
credit Patrick De Geest by full name. The entries below lack some of that (checked against the
live entries). Make each block one edit together with the same entry's bound update (section 2c), so each sequence
is edited once. Existing `%Y` lines stay; a `%K` line replaces the current keywords, and a `%H` line
replaces the one that credits "P. De Geest".

### 🔴 A046472 (bases 10 and 2)

```
%Y A046472 Primes that are palindromic in bases 10 and b: A046473 (b=3), A046474 (b=4), A046475 (b=6), A046476 (b=7), A046477 (b=8), A046478 (b=9), A046479 (b=11), A046480 (b=12), A046481 (b=13), A046482 (b=14), A046483 (b=15), A046484 (b=16).
%Y A046472 Intersection of A002385 and A016041.
%Y A046472 Cf. A393014 (primes palindromic in bases 2 and 9).
%K A046472 nonn,hard,base,more
```

### 🔴 A046478 (bases 10 and 9)

```
%Y A046478 Primes that are palindromic in bases 10 and b: A046472 (b=2), A046473 (b=3), A046474 (b=4), A046475 (b=6), A046476 (b=7), A046477 (b=8), A046479 (b=11), A046480 (b=12), A046481 (b=13), A046482 (b=14), A046483 (b=15), A046484 (b=16).
%Y A046478 Intersection of A002385 and A029977.
%K A046478 nonn,hard,base,more
```

### 🔴 A046479 (bases 10 and 11)

```
%Y A046479 Primes that are palindromic in bases 10 and b: A046472 (b=2), A046473 (b=3), A046474 (b=4), A046475 (b=6), A046476 (b=7), A046477 (b=8), A046478 (b=9), A046480 (b=12), A046481 (b=13), A046482 (b=14), A046483 (b=15), A046484 (b=16).
%Y A046479 Intersection of A002385 and A029978.
```

### 🔴 A046480 (bases 10 and 12)

```
%Y A046480 Primes that are palindromic in bases 10 and b: A046472 (b=2), A046473 (b=3), A046474 (b=4), A046475 (b=6), A046476 (b=7), A046477 (b=8), A046478 (b=9), A046479 (b=11), A046481 (b=13), A046482 (b=14), A046483 (b=15), A046484 (b=16).
%Y A046480 Intersection of A002385 and A029979.
%K A046480 nonn,hard,base,more
%H A046480 Patrick De Geest, <a href="https://www.worldofnumbers.com/palpri.htm">World!Of Palindromic Primes</a>
```

### 🔴 A046484 (bases 10 and 16)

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
| ⚪ | A046472 | a(7) > 10^55 | `a(7) > 10^56, if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 10^55 searched; no term has 56 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| ⚪ | A046473 | a(8) > 10^49 | `a(8) > 10^50, if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 10^49 searched; no term has 50 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| ⚪ | A046474 | a(9) > 10^55 | `a(9) > 4^94 (about 3.92*10^56), if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 10^55 searched; no term has 56 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime); no term has 94 digits in base 4 (an even-length base-4 palindrome is a multiple of 5, so not prime) |
| ⚪ | A046475 | a(10) > 10^55 | `a(10) > 6^72 (about 1.06*10^56), if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 10^55 searched; no term has 56 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime); no term has 72 digits in base 6 (an even-length base-6 palindrome is a multiple of 7, so not prime) |
| ⚪ | A046476 | a(10) > 10^47 | `a(10) > 10^48, if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 10^47 searched; no term has 48 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| ⚪ | A046477 | a(11) > 10^55 | `a(11) > 10^56, if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 10^55 searched; no term has 56 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| ⚪ | A046478 | a(10) > 10^51 | `a(10) > 10^52, if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 10^51 searched; no term has 52 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| ⚪ | A046480 | a(10) > 12^49 | `a(10) > 10^54, if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 12^49 searched; no term has 50 digits in base 12 (an even-length base-12 palindrome is a multiple of 13, so not prime); no term has 54 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| ⚪ | A046481 | a(11) > 13^43 | `a(11) > 10^50, if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 13^43 searched; no term has 44 digits in base 13 (an even-length base-13 palindrome is a multiple of 14, so not prime); no term has 50 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| ⚪ | A046483 | a(8) > 15^51 | `a(8) > 10^62, if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 15^51 searched; no term has 52 digits in base 15 (an even-length base-15 palindrome is a multiple of 16, so not prime); no term has 62 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime) |
| ⚪ | A046484 | a(14) > 10^51 | `a(14) > 16^44 (about 9.58*10^52), if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 10^51 searched; no term has 52 digits in base 10 (an even-length base-10 palindrome is a multiple of 11, so not prime); no term has 44 digits in base 16 (an even-length base-16 palindrome is a multiple of 17, so not prime) |
| 🟡 | A060792 | a(22) > 3^117 | `a(22) > 2^188 (about 3.92*10^56), if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 3^117 searched; no term has 118 digits in base 3 (an even-length base-3 palindrome is a multiple of 4, so it would end in 0 in base 2); no term has 188 digits in base 2 (an even-length base-2 palindrome is a multiple of 3, so it would end in 0 in base 3) |
| ⚪ | A393014 | a(10) > 9^55 | `a(10) > 2^178 (about 3.83*10^53), if it exists. - _Jeff Sponaugle_, Oct 19 2026` | all numbers below 9^55 searched; no term has 56 digits in base 9 (an even-length base-9 palindrome is a multiple of 10, so not prime); no term has 178 digits in base 2 (an even-length base-2 palindrome is a multiple of 3, so not prime) |

🟡 rows are already in someone's pending edit: leave those entries alone until it is resolved
(the OEIS keeps one open draft per sequence).

## 3. Extended b-files (numbers palindromic in two bases)

Each b-file is complete up to the stated bound and starts with the existing terms (checked equal).
Upload the file from `results/bfiles/` and replace the `%H` b-file line with the one given.

| | Sequence | Bases | Existing b-file | New b-file | New terms |
|---|---|---|---|---|---|
| 🔴 | A007632 | 2, 10 | 1..175 | 1..183 (all terms < 10^55) | 8 |
| 🔴 | A007633 | 3, 10 | 1..99 | 1..150 (all terms < 10^49) | 51 |
| 🔴 | A029731 | 10, 16 | 1..81 | 1..202 (all terms < 10^51) | 121 |
| 🔴 | A029804 | 8, 10 | 1..75 | 1..192 (all terms < 10^55) | 117 |
| 🔴 | A029961 | 4, 10 | 1..56 | 1..162 (all terms < 10^55) | 106 |
| 🔴 | A029962 | 5, 10 | 1..79 | 1..200 (all terms < 10^54) | 121 |
| 🔴 | A029963 | 6, 10 | 1..102 | 1..237 (all terms < 10^55) | 135 |
| 🔴 | A029964 | 7, 10 | 1..65 | 1..155 (all terms < 10^47) | 90 |
| 🔴 | A029965 | 9, 10 | 1..66 | 1..173 (all terms < 10^51) | 107 |
| 🔴 | A029966 | 10, 11 | 1..95 | 1..185 (all terms < 11^50) | 90 |
| 🔴 | A029967 | 10, 12 | 1..57 | 1..190 (all terms < 12^49) | 133 |
| 🔴 | A029968 | 10, 13 | 1..76 | 1..167 (all terms < 13^43) | 91 |
| 🔴 | A029969 | 10, 14 | 1..70 | 1..186 (all terms < 14^46) | 116 |
| 🔴 | A029970 | 10, 15 | 1..72 | 1..206 (all terms < 15^51) | 134 |
| 🔴 | A099165 | 10, 32 | 1..115 | 1..218 (all terms < 10^40) | 103 |
| 🔴 | A182232 | 2, 5 | 1..25 | 1..62 (all terms < 5^58) | 37 |
| 🔴 | A182233 | 2, 6 | 1..70 | 1..174 (all terms < 6^65) | 104 |
| 🔴 | A182234 | 2, 7 | 1..31 | 1..72 (all terms < 7^48) | 41 |
| 🔴 | A249155 | 6, 15 | 1..71 | 1..162 (all terms < 15^43) | 91 |
| 🔴 | A249156 | 5, 7 | 1..72 | 1..152 (all terms < 7^48) | 80 |
| 🔴 | A249157 | 11, 13 | 1..69 | 1..154 (all terms < 13^36) | 85 |
| 🔴 | A249158 | 7, 29 | 1..80 | 1..166 (all terms < 29^28) | 86 |
| 🔴 | A250408 | 10, 20 | 1..85 | 1..222 (all terms < 20^31) | 137 |
| 🔴 | A250409 | 10, 24 | 1..99 | 1..173 (all terms < 24^29) | 74 |
| 🔴 | A250411 | 10, 27 | 1..84 | 1..167 (all terms < 27^28) | 83 |
| 🔴 | A250412 | 10, 36 | 1..93 | 1..179 (all terms < 36^26) | 86 |
| 🔴 | A259374 | 3, 5 | 1..39 | 1..85 (all terms < 5^58) | 46 |
| 🔴 | A259375 | 3, 6 | 1..64 | 1..154 (all terms < 6^70) | 90 |
| 🔴 | A259376 | 4, 6 | 1..64 | 1..136 (all terms < 6^65) | 72 |
| 🔴 | A259377 | 3, 7 | 1..72 | 1..149 (all terms < 7^48) | 77 |
| 🔴 | A259378 | 4, 7 | 1..48 | 1..87 (all terms < 7^48) | 39 |
| 🔴 | A259381 | 3, 8 | 1..43 | 1..69 (all terms < 3^84) | 26 |
| 🔴 | A259383 | 5, 8 | 1..67 | 1..120 (all terms < 5^58) | 53 |
| 🔴 | A259384 | 6, 8 | 1..74 | 1..163 (all terms < 6^65) | 89 |
| 🔴 | A259385 | 2, 9 | 1..69 | 1..101 (all terms < 9^55) | 32 |
| 🔴 | A259387 | 4, 9 | 1..57 | 1..121 (all terms < 9^42) | 64 |
| 🔴 | A259388 | 5, 9 | 1..40 | 1..76 (all terms < 9^42) | 36 |
| 🔴 | A259389 | 6, 9 | 1..57 | 1..173 (all terms < 9^57) | 116 |
| 🔴 | A259390 | 7, 9 | 1..86 | 1..149 (all terms < 9^42) | 63 |

Proposed `%H` lines (the 🔴 ones):

```
%H A007632 Jeff Sponaugle, <a href="/A007632/b007632.txt">Table of n, a(n) for n = 1..183</a> (terms 1..175 from Eshed Shaham; terms 1..147 variously by Robert G. Wilson v, Charlton Harrison, Ilya Nikulshin, Andrey Astrelin; all terms < 10^55)
%H A007633 Jeff Sponaugle, <a href="/A007633/b007633.txt">Table of n, a(n) for n = 1..150</a> (terms 1..99 from Richard Jones; terms 1..41 from Robert Israel, terms 42..63 from Robert G. Wilson v, terms 64..65 from Patrick De Geest; all terms < 10^49)
%H A029731 Jeff Sponaugle, <a href="/A029731/b029731.txt">Table of n, a(n) for n = 1..202</a> (terms 1..81 from Robert G. Wilson v; all terms < 10^51)
%H A029804 Jeff Sponaugle, <a href="/A029804/b029804.txt">Table of n, a(n) for n = 1..192</a> (terms 1..75 from Robert G. Wilson v; all terms < 10^55)
%H A029961 Jeff Sponaugle, <a href="/A029961/b029961.txt">Table of n, a(n) for n = 1..162</a> (terms 1..56 from Robert G. Wilson v; all terms < 10^55)
%H A029962 Jeff Sponaugle, <a href="/A029962/b029962.txt">Table of n, a(n) for n = 1..200</a> (terms 1..79 from Robert G. Wilson v; all terms < 10^54)
%H A029963 Jeff Sponaugle, <a href="/A029963/b029963.txt">Table of n, a(n) for n = 1..237</a> (terms 1..102 from Robert G. Wilson v; all terms < 10^55)
%H A029964 Jeff Sponaugle, <a href="/A029964/b029964.txt">Table of n, a(n) for n = 1..155</a> (terms 1..65 from Robert G. Wilson v; all terms < 10^47)
%H A029965 Jeff Sponaugle, <a href="/A029965/b029965.txt">Table of n, a(n) for n = 1..173</a> (terms 1..66 from Robert G. Wilson v and Ray Chandler; terms < 10^18, first 52 terms from Robert G. Wilson v; all terms < 10^51)
%H A029966 Jeff Sponaugle, <a href="/A029966/b029966.txt">Table of n, a(n) for n = 1..185</a> (terms 1..95 from Max Alekseyev; terms for n = 1..79 from Ray Chandler and Robert G. Wilson v; all terms < 11^50)
%H A029967 Jeff Sponaugle, <a href="/A029967/b029967.txt">Table of n, a(n) for n = 1..190</a> (terms 1..57 from Robert G. Wilson v; all terms < 12^49)
%H A029968 Jeff Sponaugle, <a href="/A029968/b029968.txt">Table of n, a(n) for n = 1..167</a> (terms 1..76 from Robert G. Wilson v; all terms < 13^43)
%H A029969 Jeff Sponaugle, <a href="/A029969/b029969.txt">Table of n, a(n) for n = 1..186</a> (terms 1..70 from Robert G. Wilson v; first 63 terms from Ray Chandler; all terms < 14^46)
%H A029970 Jeff Sponaugle, <a href="/A029970/b029970.txt">Table of n, a(n) for n = 1..206</a> (terms 1..72 from Robert G. Wilson v; first 69 terms from Ray Chandler; all terms < 15^51)
%H A099165 Jeff Sponaugle, <a href="/A099165/b099165.txt">Table of n, a(n) for n = 1..218</a> (terms 1..115 from Ray Chandler and Robert G. Wilson v; terms a(88)-a(111) from Ray Chandler; all terms < 10^40)
%H A182232 Jeff Sponaugle, <a href="/A182232/b182232.txt">Table of n, a(n) for n = 1..62</a> (terms 1..25 from Ray Chandler; all terms < 5^58)
%H A182233 Jeff Sponaugle, <a href="/A182233/b182233.txt">Table of n, a(n) for n = 1..174</a> (terms 1..70 (those < 10^18) from Ray Chandler; all terms < 6^65)
%H A182234 Jeff Sponaugle, <a href="/A182234/b182234.txt">Table of n, a(n) for n = 1..72</a> (terms 1..31 (those < 10^18) from Ray Chandler; all terms < 7^48)
%H A249155 Jeff Sponaugle, <a href="/A249155/b249155.txt">Table of n, a(n) for n = 1..162</a> (terms 1..71 (those < 6^28) from Ray Chandler and Chai Wah Wu; first 65 terms from Ray Chandler; all terms < 15^43)
%H A249156 Jeff Sponaugle, <a href="/A249156/b249156.txt">Table of n, a(n) for n = 1..152</a> (terms 1..72 from Giovanni Resta; first 60 terms from Ray Chandler; all terms < 7^48)
%H A249157 Jeff Sponaugle, <a href="/A249157/b249157.txt">Table of n, a(n) for n = 1..154</a> (terms 1..69 (those < 10^18) from Ray Chandler; all terms < 13^36)
%H A249158 Jeff Sponaugle, <a href="/A249158/b249158.txt">Table of n, a(n) for n = 1..166</a> (terms 1..80 (those < 10^18) from Ray Chandler; all terms < 29^28)
%H A250408 Jeff Sponaugle, <a href="/A250408/b250408.txt">Table of n, a(n) for n = 1..222</a> (terms 1..85 from Robert G. Wilson v; all terms < 20^31)
%H A250409 Jeff Sponaugle, <a href="/A250409/b250409.txt">Table of n, a(n) for n = 1..173</a> (terms 1..99 from Robert G. Wilson v; all terms < 24^29)
%H A250411 Jeff Sponaugle, <a href="/A250411/b250411.txt">Table of n, a(n) for n = 1..167</a> (terms 1..84 from Robert G. Wilson v; all terms < 27^28)
%H A250412 Jeff Sponaugle, <a href="/A250412/b250412.txt">Table of n, a(n) for n = 1..179</a> (terms 1..93 from Robert G. Wilson v; all terms < 36^26)
%H A259374 Jeff Sponaugle, <a href="/A259374/b259374.txt">Table of n, a(n) for n = 1..85</a> (terms 1..39 from Giovanni Resta; all terms < 5^58)
%H A259375 Jeff Sponaugle, <a href="/A259375/b259375.txt">Table of n, a(n) for n = 1..154</a> (terms 1..64 from Giovanni Resta; all terms < 6^70)
%H A259376 Jeff Sponaugle, <a href="/A259376/b259376.txt">Table of n, a(n) for n = 1..136</a> (terms 1..64 from Giovanni Resta; all terms < 6^65)
%H A259377 Jeff Sponaugle, <a href="/A259377/b259377.txt">Table of n, a(n) for n = 1..149</a> (terms 1..72 from Giovanni Resta; all terms < 7^48)
%H A259378 Jeff Sponaugle, <a href="/A259378/b259378.txt">Table of n, a(n) for n = 1..87</a> (terms 1..48 from Giovanni Resta; all terms < 7^48)
%H A259381 Jeff Sponaugle, <a href="/A259381/b259381.txt">Table of n, a(n) for n = 1..69</a> (terms 1..43 from Giovanni Resta; all terms < 3^84)
%H A259383 Jeff Sponaugle, <a href="/A259383/b259383.txt">Table of n, a(n) for n = 1..120</a> (terms 1..67 from Giovanni Resta; all terms < 5^58)
%H A259384 Jeff Sponaugle, <a href="/A259384/b259384.txt">Table of n, a(n) for n = 1..163</a> (terms 1..74 from Giovanni Resta; all terms < 6^65)
%H A259385 Jeff Sponaugle, <a href="/A259385/b259385.txt">Table of n, a(n) for n = 1..101</a> (terms 1..69 from Max Alekseyev; terms for n = 1..44 from Giovanni Resta; all terms < 9^55)
%H A259387 Jeff Sponaugle, <a href="/A259387/b259387.txt">Table of n, a(n) for n = 1..121</a> (terms 1..57 from Giovanni Resta; all terms < 9^42)
%H A259388 Jeff Sponaugle, <a href="/A259388/b259388.txt">Table of n, a(n) for n = 1..76</a> (terms 1..40 from Giovanni Resta; all terms < 9^42)
%H A259389 Jeff Sponaugle, <a href="/A259389/b259389.txt">Table of n, a(n) for n = 1..173</a> (terms 1..57 from Giovanni Resta; all terms < 9^57)
%H A259390 Jeff Sponaugle, <a href="/A259390/b259390.txt">Table of n, a(n) for n = 1..149</a> (terms 1..86 from Giovanni Resta; all terms < 9^42)
```

Where the data section is short of the limit, a few more terms could also be appended to `%S`;
usually the b-file is enough.

Searched, nothing beyond the OEIS data: A060792 (2,3; all terms < 3^117 confirmed).

## 4. Possible new sequences (optional)

Primes that are palindromic in two bases where the OEIS has no such sequence. An OEIS search for
the first terms of each list returned no match (last checked Oct 10 2026). The (10, b) ones would continue the
family A046472-A046484 (which stops at b = 16); the others are the primes in an existing
"palindromic in bases b1 and b2" sequence (cross-reference it). Editors may consider some of these
too sparse or too arbitrary; submit only the ones you find worthwhile.

* ⚪ **Primes that are palindromic in bases 10 and 20** (primes in A250408); complete below 20^31 (about 2.15*10^40): 2, 3, 5, 7, 11, 1917191, 145813396492606294693318541, 12345009773704925152940737790054321
* ⚪ **Primes that are palindromic in bases 10 and 24** (primes in A250409); complete below 24^29 (about 1.06*10^40): 2, 3, 5, 7, 11, 1851581, 3673763, 7865687, 726674454476627, 37872782328727873, 95528099096969099082559
* ⚪ **Primes that are palindromic in bases 10 and 27** (primes in A250411); complete below 27^28 (about 1.20*10^40): 2, 3, 5, 7, 11, 757, 919, 10301, 1975783979793875791, 92723610384148301632729
* ⚪ **Primes that are palindromic in bases 10 and 32** (primes in A099165); complete below 10^40: 2, 3, 5, 7, 11, 19891, 10894711311749801, 13150353235305131, 17624701910742671, 16883812041873367076337814021838861
* ⚪ **Primes that are palindromic in bases 10 and 36** (primes in A250412); complete below 36^26 (about 2.91*10^40): 2, 3, 5, 7, 11, 30803, 3315133, 111471214393412174111, 33567980330440491719404403308976533
* ⚪ **Primes that are palindromic in bases 2 and 6** (primes in A182233); complete below 6^65 (about 3.80*10^50): 3, 5, 7, 85093, 129956651976247, 9027418797989294431, 34579344526412674075223, 540770568795997877440747003, 493729853550986902109639562979, 133957498046208178608172058508570751379
* ⚪ **Primes that are palindromic in bases 2 and 7** (primes in A182234); complete below 7^48 (about 3.67*10^40): 3, 5, 107, 257, 1566399158893, 2059577471782805986901831467
* ⚪ **Primes that are palindromic in bases 3 and 5** (primes in A259374); complete below 5^58 (about 3.47*10^40): 2, 1667, 635730140688854381713947926325539
* ⚪ **Primes that are palindromic in bases 3 and 6** (primes in A259375); complete below 6^70 (about 2.96*10^54): 2, 78526951, 189403700304176275112370190723561706238418229
* ⚪ **Primes that are palindromic in bases 3 and 8** (primes in A259381); complete below 3^84 (about 1.20*10^40): 2, 1554173, 9154421879941826706077226079
* ⚪ **Primes that are palindromic in bases 4 and 6** (primes in A259376); complete below 6^65 (about 3.80*10^50): 2, 3, 5, 7517, 69313, 322509617, 6372205983137069544853
* ⚪ **Primes that are palindromic in bases 4 and 7** (primes in A259378); complete below 7^48 (about 3.67*10^40): 2, 3, 5, 257, 424623193
* ⚪ **Primes that are palindromic in bases 4 and 9** (primes in A259387); complete below 9^42 (about 1.20*10^40): 2, 3, 5, 373, 16319, 1181729, 22346657910193902193
* ⚪ **Primes that are palindromic in bases 5 and 7** (primes in A249156); complete below 7^48 (about 3.67*10^40): 2, 3, 34853363, 4359505255951
* ⚪ **Primes that are palindromic in bases 5 and 9** (primes in A259388); complete below 9^42 (about 1.20*10^40): 2, 3, 109, 701, 47653
* ⚪ **Primes that are palindromic in bases 6 and 15** (primes in A249155); complete below 15^43 (about 3.73*10^50): 2, 3, 5, 7, 1627, 1777, 52201, 89731777, 4597931032867, 6953069365619265023329, 11397145769735915135407, 340081611711521780932476199, 355971209534794822452639919
* ⚪ **Primes that are palindromic in bases 6 and 8** (primes in A259384); complete below 6^65 (about 3.80*10^50): 2, 3, 5, 7, 116755331881, 15813860880803, 6561870189686046211609, 36808172245371104292023
* ⚪ **Primes that are palindromic in bases 6 and 9** (primes in A259389); complete below 9^57 (about 2.47*10^54): 2, 3, 5, 7, 191, 2295481, 61281793, 25237844535689857919, 7437875238052201437091, 70185808353033086807480636273678342496252011303749
* ⚪ **Primes that are palindromic in bases 7 and 29** (primes in A249158); complete below 29^28 (about 8.85*10^40): 2, 3, 5, 13907, 1657740313, 2181959871705099791966033339

## 5. Your edits in the OEIS revision histories

From the latest page of each revision history (fetched Oct 19 2026 10:38);
older edits drop off that page, so the status tables above read the published entries instead.

| Sequence | Your edits | OEIS status |
|---|---|---|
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
| A393014 | comment `a(10) > 9^55 (about 3.04*10^52), if it exists.` (Oct 13 2026) | 🟢 published Oct 14 2026 (#64) |

## Appendix A. Certified bounds per base pair

| Bases | Searched below | GPU hours logged |
|---|---|---|
| 2, 3 | 3^117 (about 6.66*10^55) | 98.54 |
| 2, 5 | 5^58 (about 3.47*10^40) | 0.01 |
| 2, 6 | 6^65 (about 3.80*10^50) | 0.05 |
| 2, 7 | 7^48 (about 3.67*10^40) | 0.01 |
| 2, 9 | 9^55 (about 3.04*10^52) | 36.01 |
| 2, 10 | 10^55 (about 1.00*10^55) | 11.48 |
| 3, 5 | 5^58 (about 3.47*10^40) | 0.09 |
| 3, 6 | 6^70 (about 2.96*10^54) | 0.01 |
| 3, 7 | 7^48 (about 3.67*10^40) | 0.05 |
| 3, 8 | 3^84 (about 1.20*10^40) | 0.01 |
| 3, 10 | 10^49 (about 1.00*10^49) | 15.55 |
| 4, 6 | 6^65 (about 3.80*10^50) | 0.06 |
| 4, 7 | 7^48 (about 3.67*10^40) | 0.02 |
| 4, 9 | 9^42 (about 1.20*10^40) | 0.02 |
| 4, 10 | 10^55 (about 1.00*10^55) | 13.29 |
| 5, 7 | 7^48 (about 3.67*10^40) | 0.34 |
| 5, 8 | 5^58 (about 3.47*10^40) | 0.04 |
| 5, 9 | 9^42 (about 1.20*10^40) | 0.04 |
| 5, 10 | 10^54 (about 1.00*10^54) | 0.00 |
| 6, 8 | 6^65 (about 3.80*10^50) | 0.06 |
| 6, 9 | 9^57 (about 2.47*10^54) | 0.01 |
| 6, 10 | 10^55 (about 1.00*10^55) | 16.46 |
| 6, 15 | 15^43 (about 3.73*10^50) | 0.08 |
| 7, 9 | 9^42 (about 1.20*10^40) | 0.11 |
| 7, 10 | 10^47 (about 1.00*10^47) | 6.00 |
| 7, 29 | 29^28 (about 8.85*10^40) | 0.16 |
| 8, 10 | 10^55 (about 1.00*10^55) | 13.92 |
| 9, 10 | 10^51 (about 1.00*10^51) | 23.65 |
| 10, 11 | 11^50 (about 1.17*10^52) | 33.53 |
| 10, 12 | 12^49 (about 7.58*10^52) | 8.09 |
| 10, 13 | 13^43 (about 7.94*10^47) | 7.85 |
| 10, 14 | 14^46 (about 5.27*10^52) | 6.03 |
| 10, 15 | 15^51 (about 9.56*10^59) | 1.05 |
| 10, 16 | 10^51 (about 1.00*10^51) | 0.61 |
| 10, 20 | 20^31 (about 2.15*10^40) | 0.00 |
| 10, 24 | 24^29 (about 1.06*10^40) | 0.00 |
| 10, 27 | 27^28 (about 1.20*10^40) | 0.10 |
| 10, 32 | 10^40 (about 1.00*10^40) | 0.00 |
| 10, 36 | 36^26 (about 2.91*10^40) | 0.00 |
| 11, 13 | 13^36 (about 1.26*10^40) | 0.04 |

## Appendix B. Primality certificates of the new prime terms

None needed: every new prime term found so far is published in the OEIS.

Pocklington's theorem: if N-1 = F*R with F > sqrt(N), and for every prime q dividing F some base a
satisfies a^(N-1) = 1 (mod N) and gcd(a^((N-1)/q) - 1, N) = 1, then N is prime. Here N-1 is factored
completely; prime factors above 10^12 are certified the same way (recursively), smaller ones by
trial division. Regenerate with `python3 tools/certify.py N`.

