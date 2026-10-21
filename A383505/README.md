# A383505: least k with binomial(k·n, k+1) ≡ −1 (mod n)

This folder extends OEIS [A383505](https://oeis.org/A383505). It has the programs, the results for
n ≤ 1000, the evidence on the open term a(30), and the checks behind every claim.

**Contents:**
1. The problem
2. The mathematics
3. The search technique
4. Results
5. Verification
6. How likely is a(30) = −1?
7. OEIS status and possible next edits
8. Reproducing the results
9. Files

---

## 1. The problem

> **A383505(n)** = least integer k ≥ 0 such that binomial(k·n, k+1) ≡ −1 (mod n), or −1 if no such
> k exists. Offset 1.

Example: a(6) = 341 because binomial(2046, 342) ≡ 5 (mod 6), and no smaller k works.

What was known before this project:

* **Data:** a(1)..a(29) = 0, 1, 2, 3, 4, 341, 6, 79, 8, 19599, 10, 3937027727, 12, 2841, 22679, 47,
  16, 18459448019, 18, 179, 146, 4003647, 22, 77934182399, 24, 299519, 80, 29952579, 28.
* **Primes and prime squares:** a(p) = p − 1 for primes p (Lucas' theorem), and a(n) = n − 1 for
  n in A000430 (primes and squares of primes).
* **a(30):** if it exists, a(30) > 10^13 (Max Alekseyev, 2025, by brute force). This is why the
  data line stopped at a(29).
* **Comments:** values a(32), a(34), a(38), a(40), a(46), a(48), a(52), a(56), a(58), a(62), a(64).
* **Jason Bard's observation:** every solution satisfies a(n) ≡ −1 (mod n).

## 2. The mathematics

### 2.1 Every solution has k ≡ −1 (mod n)

The absorption identity C(m, r) = (m/r)·C(m−1, r−1) with m = kn, r = k+1 gives

    (k+1) · C(kn, k+1) = kn · C(kn−1, k) ≡ 0 (mod n).

If C(kn, k+1) ≡ −1, it is a unit mod n, so n | k+1. For n ≥ 2 we therefore write

    k = j·n − 1  (j ≥ 1),   r = k+1 = j·n,   m = k·n.

(k = 0 gives C(0, 1) = 0, which is −1 mod n only for n = 1, so a(1) = 0.)

### 2.2 Kummer's theorem: no carries in any base p dividing n

Kummer's theorem says that the exponent of a prime p in C(m, r) equals the number of carries when
r and m − r are added in base p. Since −1 is a unit modulo every prime power p^e ‖ n, a solution
needs **no carries in base p for every p | n**.

Both r = jn and m − r = n(j(n−1) − 1) are multiples of p^e, so their last e base-p digits are 0
and can be dropped. With q = n / p^e, define

    A(j) = q · j            (= r / p^e)
    S(j) = q · (n·j − 1)    (= m / p^e)

"No carries in base p" is the same as: **every base-p digit of A is ≤ the digit of S in the same
position**. A j with this property for every p | n is called *carry-free*. In code this is one
line for p = 2 (A AND NOT S = 0) and a digit loop otherwise.

### 2.3 The residue condition

For a carry-free j, C(m, r) mod p^e is a unit and must equal p^e − 1 for every p^e ‖ n (then
C ≡ −1 mod n by the Chinese remainder theorem). For e = 1 this is Lucas' theorem: the product of
the digit binomials. In general the search programs use the factorial method:

    C(m, r) ≡ (m!)_p / ((r!)_p · ((m−r)!)_p)  (mod p^e),

where (N!)_p is N! with all factors p removed, computed recursively mod p^e. The independent
checker uses Granville's theorem instead (Section 5).

### 2.4 Worked example: n = 30

n = 30 = 2·3·5. With j ≥ 1 and k = 30j − 1, the three digit conditions are:

| p | q = 30/p | A = q·j | S = q·(30j − 1) | needed residue |
|---|---|---|---|---|
| 2 | 15 | 15j | 450j − 15 | C ≡ 1 (mod 2), automatic if carry-free |
| 3 | 10 | 10j | 300j − 10 | C ≡ 2 (mod 3) |
| 5 | 6 | 6j | 180j − 6 | C ≡ 4 (mod 5) |

## 3. The search technique

### 3.1 Why brute force stalls

Testing k = 0, 1, 2, … costs about one binomial-mod evaluation per k. Testing only k ≡ −1
(mod n) saves a factor n, but reaching 10^13 still needs about 3·10^11 tests. Beyond that, brute
force is hopeless.

### 3.2 Eliminating whole intervals by their leading digits

A(j) and S(j) increase with j. So for an interval [lo, hi] of j, the leading base-p digits that
A(lo) and A(hi) share are shared by **every** A(j) in the interval, and likewise for S. If at one
of those shared positions the digit of A exceeds the digit of S, every j in the interval has a
carry. By Kummer, p divides C(kn, k+1) for all of them, and the whole interval is discarded in one
step.

Example (n = 30, p = 2): for every j in [2^60, 2^60 + 2^53), 15j has a 1 in binary position 63,
while 450j − 15 has a 0 there. That forces a carry, so binomial(30k, k+1) is even for all ~9·10^15
of those k at once.

### 3.3 The algorithm

1. Search j in dyadic blocks [2^b, 2^(b+1)) for b = 0, 1, 2, ….
2. Within a block, run a depth-first search on intervals. Each interval is tested against every
   prime p | n (`interval_ok`).
3. A failed test discards the interval. Otherwise the interval is halved, and the **left half is
   searched first**.
4. A single surviving j (a *leaf*) is carry-free. It gets the exact residue test (`leaf_ok`).
5. Intervals are finished in increasing order of j, so the first solution found is the least
   one. A block with no solution is a proof that no j in it works.

All arithmetic is exact (GMP in C, built-in integers in Python). Different blocks are independent,
so they run in parallel (`single` mode). Different n are also independent (`search` mode).

### 3.4 Why it is fast

The leading digits in all bases constrain the same interval at once, so very few intervals
survive. For n = 30 a doubling range of j costs about 845 interval checks, whatever its size:
- A typical range is ruled out by the top ~25 bits of j.
- The deepest of the first 33,220 ranges needed 88 bits (at j ≈ 2^14003).

Covering all j < 2^33222 (every k up to ~2·10^10002) takes 28,078,632 checks. That is about
5 seconds on 14 cores in C, and 110 seconds in pure Python. The former brute-force bound was 10^13.

How many intervals survive depends on the exponent sum Σ of Section 6:
- **Σ > 1:** the survivors per range shrink as the numbers grow.
- **Σ < 1:** carry-free j become more and more common, and the search slows down as it goes.

### 3.5 Bottom-up enumeration (used for checking)

The lowest t base-p digits of A and S depend only on j mod p^t. So the carry-free j for one prime
can also be enumerated from the lowest digit upward, discarding residue classes. This is
`bottomup.py`: a completely different pruning, used to confirm minimality (Section 5). Its cost
grows like J^0.53 for p = 2, so it is practical up to about j ~ 10^14.

## 4. Results

### 4.1 Confirmed

All 29 data terms and all 11 values in the comments are reproduced exactly. Every one of them is
also re-checked independently (Section 5).

### 4.2 a(1) to a(100)

**Bold** values were not in the OEIS entry before. Primes and prime squares follow from a(n) = n − 1
and are not bolded. For the unknown terms, "> X" is a proven lower bound.

| n | a(n) | n | a(n) |
|---:|---:|---:|---:|
| 1 | 0 | 51 | **20297** |
| 2 | 1 | 52 | 473875 |
| 3 | 2 | 53 | 52 |
| 4 | 3 | 54 | **18402118919** |
| 5 | 4 | 55 | **886874** |
| 6 | 341 | 56 | 3583 |
| 7 | 6 | 57 | **13839770** |
| 8 | 79 | 58 | 30507 |
| 9 | 8 | 59 | 58 |
| 10 | 19599 | 60 | unknown (> 10^10001) |
| 11 | 10 | 61 | 60 |
| 12 | 3937027727 | 62 | 12703241 |
| 13 | 12 | 63 | **12034574** |
| 14 | 2841 | 64 | 447 |
| 15 | 22679 | 65 | **82438459** |
| 16 | 47 | 66 | unknown (> 10^10002) |
| 17 | 16 | 67 | 66 |
| 18 | 18459448019 | 68 | **1835** |
| 19 | 18 | 69 | **5111588** |
| 20 | 179 | 70 | unknown (> 10^10002) |
| 21 | 146 | 71 | 70 |
| 22 | 4003647 | 72 | **1827616696775** |
| 23 | 22 | 73 | 72 |
| 24 | 77934182399 | 74 | **721795** |
| 25 | 24 | 75 | **1378874** |
| 26 | 299519 | 76 | **132847** |
| 27 | 80 | 77 | **28748411** |
| 28 | 29952579 | 78 | unknown (> 10^10002) |
| 29 | 28 | 79 | 78 |
| 30 | unknown (> 10^10002) | 80 | **176997039** |
| 31 | 30 | 81 | **404** |
| 32 | 1343 | 82 | **11604639** |
| 33 | **1844765** | 83 | 82 |
| 34 | 1121 | 84 | unknown (> 10^10002) |
| 35 | **20089** | 85 | **545954** |
| 36 | **2191715** | 86 | **12673905** |
| 37 | 36 | 87 | **421253** |
| 38 | 417 | 88 | **6945311** |
| 39 | **552122** | 89 | 88 |
| 40 | 68991359 | 90 | unknown (> 10^10002) |
| 41 | 40 | 91 | **1138955** |
| 42 | unknown (> 10^10001) | 92 | **67711** |
| 43 | 42 | 93 | **144428** |
| 44 | **608888895** | 94 | **26362111** |
| 45 | **182249** | 95 | **3954754** |
| 46 | 17663 | 96 | **579332735** |
| 47 | 46 | 97 | 96 |
| 48 | 4886015 | 98 | **2568903105** |
| 49 | 48 | 99 | **1301088689** |
| 50 | **87268942049** | 100 | **47906324999** |

The eight unknown n ≤ 100 were searched for all j < 2^33220 (a(30): j < 2^33222). The published
table in the OEIS gives a(30) > 10^10001; the two extra ranges searched on Oct 12 2026 raise that to
10^10002.

### 4.3 n ≤ 1000

[a383505_table.txt](a383505_table.txt) lists n and a(n) for n = 1..1000. Unknown terms are marked
"? > X" with a proven bound. This file is byte-identical to the a383505.txt now linked from the
OEIS entry.

* **752 values found:** n = 1, 193 prime powers, 508 n with two distinct prime factors, and 50 n
  with three.
* **Every n ≤ 1000 with at most two distinct prime factors has a value.** The largest of these is
  a(768) = 112183904160626589695 (21 digits).
* **248 unknown, all with at least three distinct prime factors:**
  - 131 have no solution with j < 2^256, i.e. k < n·2^256 ≈ n·1.2·10^77. That's 108 with three
    distinct prime factors and 23 with four.
  - 117 hit the per-n work cap of 2·10^8 interval checks. They are searched completely up to
    some 2^b, between 2^66 and 2^244; the bound for each is in the table.

### 4.4 Three prime factors: huge values

Three distinct prime factors do **not** force a(n) = −1. Two examples:

    a(165) = 14641713442522601176468436017508613411824912974781040172906707965627599109   (74 digits)
    a(195) = 3730765249723478604417507539618684034748057456274                         (49 digits)

All 50 such values found for n ≤ 1000, given as n (number of digits):

165 (74), 182 (60), 190 (75), 195 (49), 230 (76), 231 (38), 266 (30), 273 (23), 310 (26), 322 (30),
357 (24), 374 (33), 385 (28), 399 (15), 406 (33), 410 (35), 418 (23), 429 (16), 434 (32), 442 (26),
455 (22), 465 (29), 494 (26), 506 (27), 530 (33), 555 (22), 564 (31), 580 (43), 595 (24), 598 (23),
627 (24), 644 (34), 670 (32), 715 (22), 741 (12), 742 (25), 748 (28), 759 (20), 762 (32), 805 (21),
820 (28), 855 (32), 861 (21), 874 (22), 897 (23), 935 (20), 938 (25), 946 (24), 957 (20), 969 (22).

### 4.5 The unknown n ≤ 1000

No solution with j < 2^256 (131 n; the eight n ≤ 100 were later pushed to 2^33220 or more):

30, 42, 60, 66, 70, 78, 84, 90, 102, 105, 110, 114, 120, 126, 130, 132, 138, 140, 150, 154, 156,
168, 170, 174, 180, 186, 198, 204, 210, 220, 222, 228, 234, 240, 246, 252, 258, 260, 264, 270, 276,
280, 282, 294, 300, 306, 308, 312, 315, 318, 330, 336, 340, 342, 348, 350, 360, 366, 372, 378, 390,
396, 408, 414, 420, 440, 450, 456, 462, 468, 480, 490, 492, 504, 510, 516, 520, 522, 525, 528, 540,
546, 550, 552, 558, 560, 570, 588, 594, 600, 612, 624, 630, 650, 660, 672, 684, 690, 696, 700, 702,
714, 720, 726, 735, 738, 750, 756, 770, 780, 792, 798, 810, 816, 828, 840, 858, 870, 880, 882, 900,
910, 912, 918, 924, 930, 936, 960, 966, 980, 990.

Stopped by the work cap (117 n; solutions are expected to exist but be huge, Section 6):

238, 255, 285, 286, 290, 345, 354, 364, 370, 380, 402, 426, 430, 435, 438, 444, 460, 470, 474, 476,
483, 495, 498, 518, 532, 534, 561, 572, 574, 582, 585, 590, 602, 606, 609, 610, 615, 616, 618, 620,
636, 638, 642, 645, 646, 651, 654, 658, 663, 665, 666, 678, 680, 682, 693, 705, 708, 710, 728, 730,
732, 740, 744, 754, 760, 765, 774, 777, 782, 786, 790, 795, 804, 806, 812, 814, 819, 822, 825, 826,
830, 834, 836, 846, 850, 852, 854, 860, 868, 876, 884, 885, 888, 890, 894, 902, 903, 906, 915, 920,
940, 942, 945, 948, 950, 952, 954, 962, 970, 975, 978, 984, 986, 987, 988, 994, 996.

### 4.6 a(30)

* **Proven:** no solution with j < 2^33222, so **a(30) ≥ 30·2^33222 − 1 ≈ 1.98·10^10002 if it
  exists.** Even stronger: for every k below that bound, binomial(30k, k+1) is divisible by 2, 3
  or 5. No single j survived to the residue test.
* **Not proven:** that a(30) = −1. See Section 6 for why it is almost certainly true, and why a
  proof looks out of reach.

## 5. Verification

Every result was checked by at least one method that shares no code with the search.

| Check | What it shows | Tool |
|---|---|---|
| Two independent implementations | C/GMP and pure Python give the same answers *and the same interval counts*: n = 1..200 (j < 2^128), a(165), a(195) (71,469,671 and 118,771,772 checks), the a(30) bound to 2^33222 (28,078,632 checks) | `a383505.c`, `a383505.py`, `check_bound.py` |
| Pruning vs brute force | for every n = 2..1000, the carry-free j < 2^20 found by the tree equal those found by brute force; selected hard n up to 2^28 | `a383505 enum` |
| Correctness of every value | all 752 values satisfy the congruence, checked with **Granville's theorem** (different formula, different program): 0 failures | `verify.gp` |
| Minimality, bottom-up | for 701 values (all with j ≤ 10^12, plus n = 384, 400, 432, 800, 1000) the bottom-up list of carry-free j below the answer has exactly the size the top-down search reported, and GP confirms none of them is a solution | `bottomup.py`, `verify_all.py` |
| Minimality, brute force | for a(n) ≤ 20000, GP tests every k < a(n) directly, without the k ≡ −1 reduction | `verify.gp` |
| The 51 largest values | j > 10^12 is too big for bottom-up; minimality rests on the exhaustive top-down search (and on the two implementations agreeing for a(165) and a(195)) | |

## 6. How likely is a(30) = −1?

### 6.1 The model

For p | n, the k with p ∤ binomial(kn, k+1) are those where every base-p digit of k+1 is at most
the digit of kn. Reading the digits d of k from the bottom, the digit of kn is c mod p, where c is
the incoming carry of the product. So the condition is a finite automaton:

* states c = 0..n−1
* from state c, digit d is allowed iff d ≤ c mod p
* the next state is (n/p)·d + ⌊c/p⌋

The number of such k below K grows like K^δ_p, where δ_p = log_p λ_p and λ_p is the automaton's
spectral radius (`heuristic.py`). If the conditions for different primes were independent, the
number of k ≤ K satisfying all of them would grow like K^(1−Σ), where

    Σ = Σ_{p|n} (1 − δ_p).

For n = 30: λ_2 = 1.4435, λ_3 = 1.9450, λ_5 = 2.8052, so Σ = 1.2239 > 1. Only finitely many
carry-free k are then expected, mostly small ones.

Σ > 1 does not mean "no solution": n = 6 (Σ = 1.215) and n = 24 (Σ = 1.066) have small solutions.
It means that once the small range is excluded, the chance of a later solution vanishes.

### 6.2 The model checks out on n = 30's own conditions

From `calibrate.py`, which counts exactly with `a383505 count`:

| Condition | Measured growth | Predicted | Observed / predicted count (j in [2^20, 2^31)) |
|---|---:|---:|---:|
| base 2 alone | 0.5281 | 0.5296 | |
| base 3 alone | 0.6055 | 0.6056 | |
| base 5 alone | 0.6437 | 0.6409 | |
| bases 2 & 3 | 0.1360 | 0.1352 | 10 / 8.1 |
| bases 2 & 5 | 0.1617 | 0.1705 | 32 / 30.6 |
| bases 3 & 5 | 0.2302 | 0.2465 | 270 / 274.2 |

Each pair of conditions, where solutions are plentiful, behaves as independence predicts. Across
the 298 n ≤ 1000 with at least three distinct prime factors, Σ also predicts the search outcome:

| Outcome | Count | Σ range | Σ > 1 |
|---|---:|---|---:|
| Solution found | 50 | 0.80–0.99 | 0 |
| Work cap reached | 117 | 0.84–0.99 | 0 |
| No solution below 2^256 | 131 | 0.98–1.42 | 114 |

### 6.3 Numbers for n = 30

* **Before any search:** the model expected about 0.18 carry-free j in total, nearly all with
  j < 2^31. About 1/8 of those would also meet the residue conditions mod 3 and 5. So a(30) had
  roughly a 2% chance of existing at all.
* **After the search:** the expected number of carry-free j with j ≥ 2^33222 is about 10^−2240.
* **Searching further is cheap,** but it cannot change this picture.

### 6.4 Why there is no proof

Within one doubling range, the search rules out every j using only finitely many leading digits.
No fixed number of digits works for all ranges, though. Over the first 33,220 ranges the deepest
needed 88 bits, and deeper ones keep appearing further out (their frequency decays like 0.85 per
extra bit, as the model predicts). So a proof would need infinitely many checks, or a new idea
about digits in bases 2, 3 and 5 at the same time. That is the same kind of open problem as
Erdős's conjecture that 2^n has a digit 2 in base 3 for every n > 8.

## 7. OEIS status and possible next edits

Checked on Oct 12 2026.

### 7.1 A383505: already approved

Revision #89 was approved on Oct 11 2026 by Stefano Spezia, after review by Michel Marcus. It
contains Jeff Sponaugle's edits #84 to #87:

* the link "Table of the first 1000 numbers in this sequence with bounds for numbers that are
  unknown". The uploaded a383505.txt is byte-identical to [a383505_table.txt](a383505_table.txt).
* the comment "a(30) > 10^10001, if it exists."
* the keyword "hard"

There are no pending drafts.

### 7.2 A398454: related entry

[A398454](https://oeis.org/A398454) (Jason Bard, created Oct 07 2026) is a(n) = (A383505(n)+1)/n,
i.e. the j of this README.

* Its data a(1..29) match the j values here.
* Its claim "among n ≤ 1000, a(n) = 1 only for n = 1, A000430, 125 and 343" matches the table.
* **Pending edit (#38/#39, Oct 11):** changes its comment "a(30) > 3.3·10^11 or 0" to
  "a(30) > 33·10^9999 or 0", i.e. 3.3·10^10000.
  - When proposed, this exceeded what had been proven (j ≥ 2^33220 ≈ 1.64·10^10000). It was probably
    meant to be 10^10001/30 ≈ 3.3·10^9999.
  - Two extra ranges were searched on Oct 12 2026, giving j ≥ 2^33222 ≈ 6.58·10^10000. The proposed
    statement is now true.
  - Worth a note in its discussion: "verified to j < 2^33222 ≈ 6.58·10^10000".

### 7.3 Not yet submitted for A383505

```
%C A383505 a(33) = 1844765, a(35) = 20089, a(36) = 2191715, a(39) = 552122, a(44) = 608888895, a(45) = 182249, a(50) = 87268942049, a(51) = 20297, a(54) = 18402118919, a(55) = 886874, a(57) = 13839770, a(63) = 12034574, a(65) = 82438459, a(68) = 1835, a(69) = 5111588, a(72) = 1827616696775, a(74) = 721795, a(75) = 1378874, a(76) = 132847, a(77) = 28748411, a(80) = 176997039, a(81) = 404, a(82) = 11604639, a(85) = 545954, a(86) = 12673905, a(87) = 421253, a(88) = 6945311, a(91) = 1138955, a(92) = 67711, a(93) = 144428, a(94) = 26362111, a(95) = 3954754, a(96) = 579332735, a(98) = 2568903105, a(99) = 1301088689, a(100) = 47906324999. - _Jeff Sponaugle_, Oct 12 2026
%C A383505 For n <= 1000, a(n) exists for every n with at most two distinct prime factors. With three distinct prime factors a(n) may exist but be huge, e.g., a(165) = 14641713442522601176468436017508613411824912974781040172906707965627599109 and a(195) = 3730765249723478604417507539618684034748057456274. - _Jeff Sponaugle_, Oct 12 2026
```

Optional:

* **Bound update:** change "a(30) > 10^10001" to "a(30) > 10^10002". The search now covers
  j < 2^33222.
* **Heuristic comment:**

```
%C A383505 Heuristic: for p | n, the k such that p does not divide binomial(k*n, k+1) form a p-automatic set with about K^log_p(L_p) elements below K, where L_p is the spectral radius of the automaton with states c = 0..n-1 and transitions c -> (n/p)*d + floor(c/p), 0 <= d <= c mod p. If Sum_{p|n} (1 - log_p(L_p)) > 1, only finitely many solutions are expected; for n = 30 this sum is 1.2239, suggesting a(30) = -1. - _Jeff Sponaugle_, Oct 12 2026
```

Program (this is [oeis_program.py](oeis_program.py) with its comments removed):

```
%o A383505 (Python)
%o A383505 from sympy import factorint
%o A383505 def A383505(n):
%o A383505     # k = j*n-1; for p^e || n the base-p digits of A=q*j may not exceed those of
%o A383505     # S=q*(n*j-1), q=n/p^e (Kummer).  Intervals of j are discarded by top digits.
%o A383505     if n == 1: return 0
%o A383505     F = [(p, e, n//p**e) for p, e in factorint(n).items()]
%o A383505     def le(a, s, p):
%o A383505         while a:
%o A383505             if a%p > s%p: return False
%o A383505             a, s = a//p, s//p
%o A383505         return True
%o A383505     def ok(lo, hi):
%o A383505         for p, e, q in F:
%o A383505             A0, A1, S0, S1, P = q*lo, q*hi, q*(n*lo-1), q*(n*hi-1), 1
%o A383505             while A0//P != A1//P or S0//P != S1//P: P *= p
%o A383505             if not le(A0//P, S0//P, p): return False
%o A383505         return True
%o A383505     def f(N, p, pe):  # N! with the factors p removed, mod p^e
%o A383505         x, w = 1, pow(-1, 0 if p == 2 and pe > 4 else 1, pe)
%o A383505         while N:
%o A383505             x = x*pow(w, N//pe, pe) % pe
%o A383505             for i in range(1, N%pe+1):
%o A383505                 if i%p: x = x*i % pe
%o A383505             N //= p
%o A383505         return x
%o A383505     def good(j):
%o A383505         k = j*n-1; m, r = k*n, k+1
%o A383505         return all(f(m, p, p**e)*pow(f(r, p, p**e)*f(m-r, p, p**e), -1, p**e) % p**e == p**e-1 for p, e, q in F)
%o A383505     def dfs(lo, hi):
%o A383505         if not ok(lo, hi): return None
%o A383505         if lo == hi: return lo if good(lo) else None
%o A383505         mid = (lo+hi)//2
%o A383505         return dfs(lo, mid) or dfs(mid+1, hi)
%o A383505     b = 0
%o A383505     while True:
%o A383505         j = dfs(1<<b, (2<<b)-1)
%o A383505         if j: return j*n-1
%o A383505         b += 1 # _Jeff Sponaugle_, Oct 12 2026
```

## 8. Reproducing the results

Build (needs GMP; the include and library paths are for Homebrew on macOS):

```bash
cc -O2 -Wall -o a383505 a383505.c -I/opt/homebrew/include -L/opt/homebrew/lib -lgmp -lpthread
```

The n ≤ 1000 table (j < 2^256, at most 2·10^8 interval checks per n; about 8 CPU-hours, under an
hour on 13 threads):

```bash
./a383505 search 1 1000 256 13 200000000
```

The a(30) bound (about 5 seconds), its per-range depth statistics, and the independent Python
re-check (about 2 minutes):

```bash
DEPTHS=depths30.txt ./a383505 single 30 33222 14
```

```bash
python3 check_bound.py 30 33222 13
```

Verification of a search output (bottom-up up to j = 10^12, GP brute force up to k = 20000):

```bash
python3 verify_all.py search_output.txt 1e12 20000
```

Self-test of the elimination rule against brute force:

```bash
./a383505 enum 30 24
```

The heuristic (Section 6):

```bash
python3 heuristic.py 30 42 165 195
```

```bash
python3 calibrate.py 30 7 33222
```

Software: Python 3 (sympy only for `oeis_program.py`), PARI/GP for `verify.gp`, a C compiler with
GMP.

## 9. Files

| File | Purpose |
|---|---|
| `a383505.c` | the fast search (C/GMP); modes `search`, `single`, `enum`, `list`, `count` |
| `a383505.py` | independent pure-Python implementation of the same search |
| `oeis_program.py` | compact program for the OEIS entry (commented) |
| `check_bound.py` | parallel pure-Python re-check of a "no solution with j < 2^B" bound |
| `bottomup.py` | bottom-up enumeration of carry-free j (minimality check) |
| `verify.gp` | PARI/GP checker based on Granville's theorem, plus a brute force over all k |
| `verify_all.py` | runs the bottom-up and GP checks on a search output file |
| `heuristic.py` | automaton growth rates λ_p and the exponent sum Σ |
| `calibrate.py` | tests the independence assumption on one n (Section 6.2) |
| `a383505_table.txt` | n, a(n) for n = 1..1000 with bounds for the unknown terms (as uploaded to the OEIS) |
| `compile_flags.txt` | include path for editors using clangd |

Every source file starts with a header describing its purpose, usage, output and failure modes.
Every function is documented with its inputs, outputs, method and failure modes.
