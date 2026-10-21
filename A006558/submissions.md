# OEIS submissions: A006558(11) and related entries

Draft of every OEIS change that follows from the exhaustive search in this project.
OEIS field lines are in the internal format (`%S`, `%C`, …). In the web editor, each line
goes in the matching box without the `%X Annnnnn` prefix.

**Name:** I have used `_Jeff Sponaugle_` throughout. Replace it with your name exactly as
registered on OEIS. **Date:** Oct 12 2026.

---

## Submission status (checked Oct 12 2026, 17:48 EDT)

| entry | submitted | state | review of the draft |
|---|---|---|---|
| A006558 | #155–156, 16:38 EDT | proposed | DATA has a(11) = 17707503256664346. Comment, extension and discussion note are correct. You used a shorter comment than 1b (no method sentence) and no EXAMPLE or link; both are optional. |
| A019273 | #31–32, 16:40 EDT | proposed | DATA has a(11) = 17707503256664356. The extension is correct. The discussion note says "A11" for "a(11)" (cosmetic). |
| A115158 | #17–18, 16:41 EDT | proposed | DATA has a(11) = 24. The extension is correct. |
| A292580 | not submitted | — | Optional comment, section 4. |
| new "k through k+9" sequence | not submitted | — | Optional, section 5. |

**Pre-existing error you could fix in the same edits.** The EXAMPLE lines of A019273 and
A115158 use phi (Euler's totient) where the number of divisors is meant. PARI gives
phi(33), phi(34), phi(35) = 20, 16, 24, while d(33) = d(34) = d(35) = 4.

```
A019273  now:   phi(33)=phi(34)=phi(35), so a(3)=35
         fix:   d(33) = d(34) = d(35) = 4 and d(32) = 6, d(36) = 9, so a(3) = 35.

A115158  now:   phi(33) = phi(34) = phi(35) = 4, so a(3)=4.
         fix:   d(33) = d(34) = d(35) = 4, so a(3) = 4.
```

Both published entries already contain this error; it was not introduced by your edits.

---

## 0. Before submitting

- [x] Pass 2 (independent re-search) is complete and agrees with pass 1 on every block.
      It covered all 219,231 blocks and found the identical set of 16,828 maximal runs
      (same start, length and D). 74.7% of the blocks were re-searched on the other machine
      than in pass 1; the remaining 25.3% got a separate second run on the same machine.
      Pass 1 ran 08:44–11:14 and pass 2 ran 11:15–12:55 on Oct 12 2026.
- [ ] Decide whether to publish the code and the run census. Optional, but editors like a
      link (see 1d).
- [ ] Submit one sequence at a time. Start with A006558. A019273 and A115158 follow
      mechanically, and the new sequence (section 5) can reference A006558.

---

## 1. A006558 (main result)

*Start of first run of n consecutive integers with same number of divisors.*

### 1a. DATA: append a(11)

```
%S A006558 1,2,33,242,11605,28374,171893,1043710445721,2197379769820,
%T A006558 2642166652554075,17707503256664346
```

The b-file is synthesized from DATA, so it updates on its own.

### 1b. COMMENTS: add (keep all existing comments)

```
%C A006558 a(11) = 17707503256664346 was confirmed by an exhaustive search of all starting points in [a(10), a(11)]. Every run of 8 or more consecutive integers contains some m == 4 (mod 8), and d(m) = 3*d(m/4), so the common number of divisors is divisible by 3 (cf. A115158). Hence every member of such a run has a prime factor whose exponent is == 2 (mod 3). A bit sieve for this property leaves only about 3*10^-11 of the starting points for runs of 11, and these were checked by factorization. The search was done twice, on different machines and with independent CPU and GPU (Metal) implementations, with identical results. - _Jeff Sponaugle_, Oct 12 2026
```

```
%C A006558 Below a(11) there are exactly 16 runs of exactly 10 consecutive integers with the same number of divisors (see A3xxxxx), and all of them have 24 divisors, as does the run at a(11). - _Jeff Sponaugle_, Oct 12 2026
```

Add the second comment only if the new sequence in section 5 is accepted; replace `A3xxxxx`
with its A-number.

Leave Wasserman's 2008 comment (`a(11) <= 17707503256664346, ...`) as it is. It is the
historical record of the bound, and editors can decide whether to trim it.

### 1c. EXAMPLE: add (optional but helpful)

```
%e A006558 a(11) = 17707503256664346: each of the 11 integers
%e A006558   17707503256664346 = 2 * 3^2 * 8231651 * 119508247
%e A006558   17707503256664347 = 7 * 19^2 * 53269 * 131545969
%e A006558   17707503256664348 = 2^2 * 433 * 22639 * 451598201
%e A006558   17707503256664349 = 3 * 47^2 * 6803 * 392771429
%e A006558   17707503256664350 = 2 * 5^2 * 67 * 5285821867661
%e A006558   17707503256664351 = 13^2 * 199 * 686891 * 766531
%e A006558   17707503256664352 = 2^5 * 3 * 184453158923587
%e A006558   17707503256664353 = 11^2 * 193 * 282683 * 2682347
%e A006558   17707503256664354 = 2 * 7^2 * 2053 * 88012084141
%e A006558   17707503256664355 = 3^2 * 5 * 17 * 23147063080607
%e A006558   17707503256664356 = 2^2 * 48733 * 69011 * 1316303
%e A006558 has 24 divisors, while 17707503256664345 = 5 * 3541500651332869 has 4 and 17707503256664357 = 29 * 41 * 14892769770113 has 8.
```

Every factorization above was produced by PARI/GP.

### 1d. LINKS: optional

If you publish the code (for example on GitHub), add:

```
%H A006558 Jeff Sponaugle, <a href="https://github.com/...">Programs (C and Metal) for the exhaustive search for a(11)</a>, 2026.
```

Alternatively, upload the run census as an a-file (see section 6) and link it:

```
%H A006558 Jeff Sponaugle, <a href="/A006558/a006558.txt">All runs of 9 or more consecutive integers with the same number of divisors starting in [a(10), a(11)]</a>
```

### 1e. EXTENSIONS: add

```
%E A006558 a(11) from _Jeff Sponaugle_, Oct 12 2026
```

### 1f. Keywords

Keep `nonn,more,hard`; a(12) is still unknown.

### 1g. Discussion note for the editors

This goes in the edit's discussion box, not in the entry:

> a(11) equals Wasserman's 2008 upper bound. It was confirmed by an exhaustive search of
> [a(10), 17707503256664346]. That covers everything needed, because any run of 11 contains a
> run of 10 starting at the same place, so a(11) >= a(10).
>
> The filter (3 | d(n) for every member of a run of length >= 8) follows from A115158's
> comment that a(n) is divisible by 3 for n > 7. The sieve marks exact exponent classes for
> p <= 7 and p^2 | n for p >= 11, so it marks a superset of the numbers that pass the filter.
> We checked it bit for bit against factorization on about 100 million integers.
>
> Pass 1 used an M4 Max (CPU plus GPU) and an M5 Pro (CPU plus GPU). It took about 2.5
> hours and covered 1.5065*10^16 starting points. It found 16,828 maximal runs of length >= 8,
> all re-verified with PARI/GP (numdiv of each member and of both neighbours).
>
> Pass 2 independently re-searched all 219,231 blocks of 2^36 starting points. 74.7% of the
> blocks ran on the other machine than in pass 1 and the rest in a separate run on the same
> machine. It found exactly the same 16,828 maximal runs. The result
> also agrees with the A292580 a-file, which already lists T(12,11) = 17707503256664346.

---

## 2. A019273 (end of the first run)

*First run of n consecutive integers with same number of divisors ends at a(n).*
a(n) = A006558(n) + n - 1, so a(11) = 17707503256664346 + 10.

```
%S A019273 1,3,35,245,11609,28379,171899,1043710445728,2197379769828,
%T A019273 2642166652554084,17707503256664356
%E A019273 a(11) from _Jeff Sponaugle_, Oct 12 2026
```

---

## 3. A115158 (number of divisors of A006558(n))

```
%S A115158 1,2,4,6,8,8,8,24,24,24,24
%E A115158 a(11) from _Jeff Sponaugle_, Oct 12 2026
```

Keep `nonn,more,hard`.

---

## 4. A292580 (comment only)

*T(n,k) = start of the first run of exactly k consecutive integers having exactly 2n divisors.*

The a-file already lists T(12,11) = 17707503256664346, and our search agrees. The search
also gives a lower bound for every other row, since it found every run of length >= 10 below
17707503256664346 for any number of divisors:

```
%C A292580 For k >= 10, T(n,k) > 17707503256664346 except for T(12,10) = 2642166652554075 and T(12,11) = 17707503256664346: an exhaustive search found that every run of 10 or more consecutive integers with equal number of divisors starting below 17707503256664347 has 24 divisors (cf. A006558). - _Jeff Sponaugle_, Oct 12 2026
```

The a-file is maintained by Hugo van der Sanden. Consider emailing him the census as well:
it confirms T(12,11) and gives lower bounds above 1.77*10^16 for rows such as T(24,10),
T(24,11), T(18,10) and T(36,10).

---

## 5. New sequence: runs of 10

The existing family stops at runs of 7: A005237 (2), A005238 (3), A006601 (4), A049051 (5),
A049052 (6), A049053 (7). OEIS has no sequence for runs of 8, 9 or 10; a search for
2642166652554075,3385071180586843 returns no results.

Our list is complete up to 17707503256664347. No run of 10 starts below A006558(10), and we
searched every start from there.

```
%N Numbers k such that k through k+9 all have the same number of divisors.
%S 2642166652554075,3385071180586843,4149124463955223,4536750226229148,
%T 6319788046138143,6826324348146972,7080343080186075,7830729393301017,
%U 9835159051323483,9921078873237724,10651023828594522,11697692471578524,12407565429275420,14425799994304281,15907956438291420,16760500631017819,17707503256664346,17707503256664347
%C a(1) = A006558(10) and a(17) = A006558(11); a(17) and a(18) both lie in the run of 11 consecutive integers starting at A006558(11).
%C All terms listed have exactly 24 divisors.
%C Every run of 8 or more consecutive integers contains some m == 4 (mod 8), and d(m) = 3*d(m/4), so the common number of divisors of the terms is divisible by 3.
%e 2642166652554075 is a term: 2642166652554075 = 3 * 5^2 * 11239 * 3134521639, 2642166652554076 = 2^2 * 19 * 23 * 1511536986587, ..., 2642166652554084 = 2^2 * 3 * 142217 * 1548201371 each have 24 divisors.
%Y Other runs of equidivisor numbers: A005237 (runs of 2), A005238 (runs of 3), A006601 (runs of 4), A049051 (runs of 5), A049052 (runs of 6), A049053 (runs of 7).
%Y Cf. A000005, A006558, A019273, A115158, A119479, A292580.
%K nonn,hard,more
%O 1,1
%A _Jeff Sponaugle_, Oct 12 2026
```

Before submitting, check these 18 terms with the PARI snippet in section 7.

---

## 6. Supporting data (optional uploads)

| file | contents | complete for |
|---|---|---|
| census of runs >= 9 | 759 maximal runs of length 9, 10 or 11, with start, length and D | starts in [a(10), 17707503256664346] |
| census of runs >= 8 | 16,828 maximal runs, about 760 KB | starts in [a(10), 17707503256664346] |

Pass-1 census:

| length | D=12 | D=24 | D=48 |
|---|---|---|---|
| 8 | 73 | 15,082 | 914 |
| 9 | 0 | 713 | 29 |
| 10 | 0 | 16 | 0 |
| 11 | 0 | 1 | 0 |

The runs of length 8 and 9 are complete only from a(10) upward. New sequences for runs of 8
and 9 would also need the range [a(8), a(10)] searched. That is 2.6*10^15 more starting
points, roughly 20 minutes on both Macs.

---

## 7. Self-check snippet (PARI/GP)

```
\\ every listed term starts a run of 10 with equal numdiv (a(17), a(18) lie inside the run of 11)
v=[2642166652554075,3385071180586843,4149124463955223,4536750226229148,6319788046138143,6826324348146972,7080343080186075,7830729393301017,9835159051323483,9921078873237724,10651023828594522,11697692471578524,12407565429275420,14425799994304281,15907956438291420,16760500631017819,17707503256664346,17707503256664347];
for(i=1,#v, my(k=v[i],d=numdiv(k)); if(#select(j->numdiv(k+j)!=d,[1..9]), print("BAD ",k)));
\\ a(11): exactly 11 consecutive, neighbours differ
N=17707503256664346; [numdiv(N-1), vector(11,i,numdiv(N+i-1)), numdiv(N+11)]
```
