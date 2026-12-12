# OEIS A157250 (Wilson numbers): submission record and follow-ups

**Status, checked against oeis.org on 2026-11-09: submitted, approved and live** as revision #37
of Oct 08 2026. There are no pending edits (https://oeis.org/draft/A157250). One follow-up is
recommended: the comment that went live lost six of its seven multiplication signs (Follow-up 1).

No other OEIS entry contains any of these terms (searched for 5971, 558771, 1964215, 8121909,
26921605, 341569806, 24365727 and 2340914226), so nothing else in the OEIS needs updating.

## What happened on OEIS

From https://oeis.org/history?seq=A157250; all times Oct 08 2026, EDT.

| Rev | By | Time | Change |
|---|---|---|---|
| #32 | Jeff Sponaugle | 11:53 | Data replaced by the 30 terms; new comment (factorisation wording); Extensions line |
| #33 | Jeff Sponaugle | 12:14 | Comment reworded to the plain-language version of the draft |
| #34 | Jeff Sponaugle | 12:17 | Proposed |
| #35 | Michel Marcus | 12:18 | Reviewed |
| #36 | Alois P. Heinz | 12:19 | Removed the keyword "more" |
| #37 | Alois P. Heinz | 12:19 | Approved ("yes, thanks!") |

Jeff's note with #32: "Three terms inserted that were missed in the previous search, plus extensions
up to 30 terms. Complete search to 2^32-1, which is a good stopping point for now."

## Live entry, revision #37: the fields this submission touched

Data, identical to `b157250.txt`:

```
1, 5, 13, 563, 5971, 558771, 1964215, 8121909, 12326713, 23025711, 24365727, 26921605, 86286991, 139459265, 341569806, 399292158, 683139612, 798584316, 1024709418, 1197876474, 1366279224, 1597168632, 2049418836, 2340914226, 2395752948, 2732558448, 3074128254, 3194337264, 3623403714, 4098837672
```

Comment exactly as it appears live (the multiplication signs are missing):

```
The terms 24365727 = 38121909, 86286991 = 712326713 and 139459265 = 711964215 are below 510^8 but missing from Table 1 of Agoh, Dilcher and Skula (1998). Their Proposition 3.1 shows that if p^2m is a Wilson number then so is pm, and on that basis the 1998 search tested only squarefree n (plus the special forms 4p and 9m). The converse fails, so the multiples p*m of the squarefree Wilson numbers m found still had to be tested; these three terms are such multiples. The sequence is complete up to 2^32 - 1 = 4294967295. - _Jeff Sponaugle_, Oct 08 2026
```

Extensions:

```
a(11), a(13), a(14) inserted and a(17)-a(30) added by _Jeff Sponaugle_, Oct 08 2026
```

Keywords: `nonn` (the editor removed "more").

Unchanged from before the submission: the comments "The sequence contains all Wilson numbers <=
5 x 10^8. Heuristics suggest that #(Wilson numbers < N) is about (6/pi^2) log N, for large N." and
"Every known composite Wilson number n has at least two odd prime factors, so e(n) = -1." (both
still true; every composite term up to 2^32 has at least two odd prime factors), plus the
reference, links, formulas, example, Mathematica program, cross-references and offset 1,2.

## October draft versus what went live

| Item in the October draft | Live outcome |
|---|---|
| Data: the 30 terms | As drafted |
| Extensions line | As drafted |
| New comment explaining the three missed terms | Wording as drafted, but 6 of its 7 asterisks were lost (Follow-up 1) |
| Replace the sentence "contains all Wilson numbers <= 5 x 10^8" | Not replaced. It is still true, just superseded by the new "complete up to 2^32 - 1" |
| b-file link (n = 1..30) | Not added. All 30 terms fit in the Data field, so it is not needed |
| Keep the keyword "more" | Removed by the editor |
| Lift remark; "squarefree Wilson numbers" as a new sequence | Not submitted (optional follow-ups below) |

## Follow-up 1 (recommended): restore the multiplication signs in the comment

The live comment says "24365727 = 38121909", "below 510^8" and "if p^2m is a Wilson number then
so is pm". Cause: the text was copied from a rendered Markdown view, which treats each pair of
asterisks as italics markers and drops them. Three pairs vanished; the seventh, unpaired asterisk
survived as "p*m". Revision #32 shows the same damage ("3^213919477" for 3^2*139*19477), so it
happened before submission, not at OEIS.

Edit the comment to exactly this text. Copy it from this code block or from the raw file, keeping
the original signature and date:

```
The terms 24365727 = 3*8121909, 86286991 = 7*12326713 and 139459265 = 71*1964215 are below 5*10^8 but missing from Table 1 of Agoh, Dilcher and Skula (1998). Their Proposition 3.1 shows that if p^2*m is a Wilson number then so is p*m, and on that basis the 1998 search tested only squarefree n (plus the special forms 4p and 9m). The converse fails, so the multiples p*m of the squarefree Wilson numbers m found still had to be tested; these three terms are such multiples. The sequence is complete up to 2^32 - 1 = 4294967295. - _Jeff Sponaugle_, Oct 08 2026
```

Suggested note to the editors:

```
Restored the multiplication signs that were lost when this comment was pasted (it read "24365727 = 38121909").
```

Checked 2026-11-09: the live text is exactly this text with its first six asterisks removed, and
3*8121909 = 24365727, 7*12326713 = 86286991, 71*1964215 = 139459265.

## Optional follow-ups (Jeff's call)

**2. Structure of the terms, and the heuristic.** True for all 30 terms (checked 2026-11-09). Up to
2^32 the entry's heuristic (6/pi^2) log N gives 13.5, close to the 15 squarefree terms, while the
total is 30; every other term is a prime multiple of a smaller term. Possible comment (update the
date if it is submitted later):

```
Of the 30 terms below 2^32, the 15 squarefree terms are close to the heuristic count (6/Pi^2)*log(2^32) = 13.5. Each of the other 15 terms is p*W for a smaller term W divisible by p, e.g., 24365727 = 3*8121909, 683139612 = 2*341569806 and 3074128254 = 3*1024709418. - _Jeff Sponaugle_, Nov 09 2026
```

All 15 non-squarefree terms and their parents W (p*W, p | W):

| n | factorisation | p*W |
|---|---|---|
| 24365727 | 3^2*139*19477 | 3*8121909 |
| 86286991 | 7^2*1760959 | 7*12326713 |
| 139459265 | 5*11*71^2*503 | 71*1964215 |
| 683139612 | 2^2*3*181*409*769 | 2*341569806 |
| 798584316 | 2^2*3*17*97*40357 | 2*399292158 |
| 1024709418 | 2*3^2*181*409*769 | 3*341569806 |
| 1197876474 | 2*3^2*17*97*40357 | 3*399292158 |
| 1366279224 | 2^3*3*181*409*769 | 2*683139612 |
| 1597168632 | 2^3*3*17*97*40357 | 2*798584316 |
| 2049418836 | 2^2*3^2*181*409*769 | 2*1024709418 = 3*683139612 |
| 2395752948 | 2^2*3^2*17*97*40357 | 2*1197876474 = 3*798584316 |
| 2732558448 | 2^4*3*181*409*769 | 2*1366279224 |
| 3074128254 | 2*3^3*181*409*769 | 3*1024709418 |
| 3194337264 | 2^4*3*17*97*40357 | 2*1597168632 |
| 4098837672 | 2^3*3^2*181*409*769 | 2*2049418836 = 3*1366279224 |

**3. New sequence "squarefree Wilson numbers".** No such entry exists. Complete to 2^32 - 1:

```
1, 5, 13, 563, 5971, 558771, 1964215, 8121909, 12326713, 23025711, 26921605, 341569806, 399292158, 2340914226, 3623403714
```

**4. Program link.** The entry has no program. The documented source is public at
https://github.com/jeffsponaugle/Mathpub/blob/main/A007540/tools/wilsonnum.c (the repository was
renamed from "Mathpub-"; the old URL redirects). OEIS prefers programs uploaded as a-files over
external links, which can move. A possible link line:

```
Jeff Sponaugle, <a href="https://github.com/jeffsponaugle/Mathpub/blob/main/A007540/tools/wilsonnum.c">C program (wilsonnum.c)</a>, 2026.
```

**5. b-file.** Only worth adding if the search is extended beyond 2^32 - 1.

**6. Outside the OEIS.** Wikipedia's "Wilson prime" article still lists the 13 terms of 1998 and
says there are 13 Wilson numbers up to 5x10^8; there are 16.

## Method (unchanged from the October draft)

n is a Wilson number iff for every prime power p^k || n, with m = n/p^k, G_k = Product_{j<p^k, p∤j} j
= eps + p^k*w, q(x) = (x^phi(p^k) - 1)/p^k mod p^k:
  eps^phi(m) * (1 + p^k*(eps*phi(m)*w - Sum_{l|m} (phi(m)/(l-1))*q(l))) == -e(n) (mod p^(2k))
(for 2^1: P(2m) == A(m)*(-1)^(phi(m)/2) (mod 4)). Needs the Wilson quotients w_p mod p for all
primes p <= N/2, computed with the Costa-Gerbicz-Harvey algorithm (Gerbicz's pw13), and w(p^k) for
k >= 2 from Gauss factorials. Every n <= N is tested once at its largest prime power; survivors are
fully tested; hits are re-verified by direct computation of Product_{gcd(a,n)=1} a mod n^2 in two
independent programs (C and Python).

Program and data: ~/src/math/A007540 (tools/wilsonnum.c, tools/wilsonnum_brute.c,
tools/wilson_verify.py; logs in runs/), also on GitHub (follow-up 4).

## Verification record (for the editors, if asked)

| n | factorisation | direct C (`wilsonnum_brute`) | Python (`wilson_verify.py`) | formula components (`wilsonnum -n`) |
|---|---|---|---|---|
| 24365727 | 3²·139·19477 | P ≡ 1, e = −1 | same | 3², 139, 19477 all pass |
| 86286991 | 7²·1760959 | P ≡ 1, e = −1 | same | pass |
| 139459265 | 5·11·71²·503 | P ≡ 1, e = −1 | same | pass |

All 14 terms above 5·10⁸ were also confirmed by `wilsonnum_brute` (P ≡ 1 mod n², e = −1), the
four above 3.04·10⁹ again with the overflow-fixed checker on 2026-10-12.

Self-test: the same program run to 5·10⁸ returns exactly the 13 published numbers plus these three;
3000 random n ≤ 3·10⁷ agree with the direct definition; all n ≤ 200000 agree with a direct scan.
