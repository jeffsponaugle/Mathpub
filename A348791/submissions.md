# OEIS submissions

Status as of 2026-10-11. Two entries are ready to edit now (A348791 and A348790). Two
sister sequences are worth a later project (A054859 and A067381).

| Entry | What to submit | Status |
|---|---|---|
| A348791 | a(8), a(9); fix a(0) = 1 to 2; fix a dead cross-reference; examples; program | ready now |
| A348790 | a(8), a(9); fix the same dead cross-reference; examples; program | ready now |
| A054859 | a(15) (Moser's problem); needs a variant of our GPU program | candidate project |
| A067381 | a(13); needs a variant of our GPU program | candidate project |

You need an OEIS account to edit. Each change goes through "edit" on the entry and is
reviewed by an editor. Put the evidence paragraph (below) in the edit's comment box.
Use the name on your OEIS account in the EXTENSIONS lines. `_Your Name_` below is a
placeholder.

---

## 1. A348791 (smallest prime that is a sum of a prime number of consecutive primes in exactly n ways)

### Changes

**DATA:** change a(0), add a(8) and a(9).

    2, 5, 83, 863, 311, 1837067, 254298349, 2372135461, 305110973551, 181441006950523

**Why a(0) changes from 1 to 2:** the definition asks for the smallest *prime*, and 1
is not prime. 2 has no representation at all, because the smallest possible sum is
2 + 3 = 5. So the smallest prime with 0 representations is 2. The 1 looks copied from
A348790 ("smallest number"), where a(0) = 1 is correct.

**OFFSET:** change `0,2` to `0,1`. The second number is the position of the first
term greater than 1 in absolute value. With a(0) = 2 that is the first term. (A348790
keeps `0,2`, because its a(0) = 1 is correct.)

**EXAMPLE:** add after the existing examples.

    a(8) = 305110973551 is the sum of k consecutive primes for these 8 values of k:
      k = 3: 101703657821 + ... + 101703657871
      k = 13: 23470074739 + ... + 23470075043
      k = 239: 1276612607 + ... + 1276617457
      k = 439: 695008969 + ... + 695017963
      k = 607: 502648019 + ... + 502659853
      k = 1093: 279139447 + ... + 279160517
      k = 10301: 29530799 + ... + 29707747
      k = 11287: 26935687 + ... + 27128323
    a(9) = 181441006950523 is the sum of k consecutive primes for these 9 values of k:
      k = 3: 60480335650153 + ... + 60480335650187
      k = 7: 25920143849993 + ... + 25920143850179
      k = 59: 3075271303483 + ... + 3075271305013
      k = 439: 413305249237 + ... + 413305260763
      k = 449: 404100232267 + ... + 404100244039
      k = 1459: 124359822247 + ... + 124359858773
      k = 3631: 49969939307 + ... + 49970026607
      k = 3701: 49024814261 + ... + 49024905929
      k = 163621: 1107209689 + ... + 1110613697

**COMMENTS:** add a search limit. Every value below 1.5*10^16 has been searched.
[10^14, 10^15) holds 8 primes with count 9, [10^15, 10^16) holds 68, and
[10^16, 1.5*10^16) holds 27. None of them, and nothing below 10^14, has count 10 or
more:

    a(10) > 1.5*10^16. - _Your Name_, Oct 13 2026

**CROSSREFS:** replace `Cf. A082283.` with the line below. A082283 is now dead
("Duplicate of A065867"). A065867 is the live entry and already links back here.

    Cf. A065867, A054859, A067381.
    See A348790 for a different version.

**PROG:** tested. It prints `[2, 5, 83, 863, 311, 1837067]` in about 5 seconds.

    (Python)
    from sympy import isprime, primerange
    def A348791_list(lim):  # terms found among the primes below lim
        P, c = list(primerange(2, lim)), {}
        for k in primerange(2, len(P) + 1):
            s = sum(P[:k])
            for i in range(len(P) - k + 1):
                if s >= lim: break
                if isprime(s): c[s] = c.get(s, 0) + 1
                if i + k < len(P): s += P[i + k] - P[i]
        a = {}
        for p in P: a.setdefault(c.get(p, 0), p)
        return [a[n] for n in range(len(a)) if n in a]
    print(A348791_list(2 * 10**6))  # _Your Name_, Oct 11 2026

**EXTENSIONS:**

    a(0) corrected and a(8)-a(9) from _Your Name_, Oct 11 2026

### Evidence for the editors (comment box)

> Every window of k consecutive primes, for every prime k, was summed over all values
> below 1.82*10^14, and the representations of each value were counted.
> - Below 10^14 this used a multithreaded C program built on primesieve.
> - From 10^14 up it used a CUDA program on two NVIDIA GB10 GPUs. That program gives
>   the same per-count totals as the C program on test ranges near 3*10^9, 10^13,
>   10^14 and 5*10^15.
>
> No prime below 305110973551 has 8 or more representations, and no prime below
> 181441006950523 has 9 or more. Both terms were rechecked with a separate program that
> shares no code with the searches. It lists every representation (shown in the
> examples), and finds exactly 8 and 9 respectively.

---

## 2. A348790 (smallest number that is a sum of a prime number of consecutive primes in exactly n ways)

### Changes

**DATA:** add a(8) and a(9).

    1, 5, 83, 371, 311, 455713, 2196879, 77494559, 28938628433, 1037067675909

- 28938628433 = 11 * 13 * 19 * 31 * 343579
- 1037067675909 = 3 * 345689225303

**EXAMPLE:** written in Hugo Pfoertner's format for a(7):
[count, first prime in sum, last prime in sum, # of primes in sum].

    The 8 ways to get a(8): [1, 413719, 975263, 41851], [2, 59418097, 59426603, 487],
    [3, 85868021, 85874149, 337], [4, 208190261, 208192927, 139],
    [5, 490484669, 490485713, 59], [6, 615715031, 615716089, 47],
    [7, 5787725651, 5787725719, 5], [8, 9646209449, 9646209493, 3].
    The 9 ways to get a(9): [1, 2141687, 6019889, 255467], [2, 519293323, 519332357, 1997],
    [3, 1201691593, 1201709963, 863], [4, 3313311691, 3313318699, 313],
    [5, 5729653819, 5729657603, 181], [6, 6362376529, 6362380307, 163],
    [7, 45089898739, 45089899181, 23], [8, 207413535079, 207413535311, 5],
    [9, 345689225267, 345689225339, 3].

**COMMENTS:**

    For n >= 3, a(n) is odd. An even sum of a prime number of consecutive primes
    either has 2 terms, both odd, or is 2 plus the next k-1 primes for an odd prime k;
    each kind gives an even number at most one representation.

Search limit, from the finished runs over [10^12, 10^14). [10^12, 10^13) holds 4 odd
numbers with count 9, the smallest being a(9); [10^13, 10^14) holds 19. Neither has
any number with count 10 or more:

    a(10) > 10^14. - _Your Name_, Oct 11 2026

**CROSSREFS:** replace `Cf. A082283.` with the line below, for the same reason as in
A348791.

    Cf. A065867, A054859. See A348791 for another version.

**PROG:** tested. It prints `[1, 5, 83, 371, 311, 455713]`.

    (Python)
    from sympy import primerange
    def A348790_list(lim):  # terms found among the numbers below lim
        P, c = list(primerange(2, lim)), {}
        for k in primerange(2, len(P) + 1):
            s = sum(P[:k])
            for i in range(len(P) - k + 1):
                if s >= lim: break
                c[s] = c.get(s, 0) + 1
                if i + k < len(P): s += P[i + k] - P[i]
        a = {}
        for n in range(1, lim): a.setdefault(c.get(n, 0), n)
        return [a[n] for n in range(len(a)) if n in a]
    print(A348790_list(5 * 10**5))  # _Your Name_, Oct 11 2026

**EXTENSIONS:**

    a(8)-a(9) from _Your Name_, Oct 11 2026

### Evidence for the editors (comment box)

> Even numbers have at most 2 representations (see the comment), so for n >= 3 only
> odd numbers matter. Their representations were counted for every value below
> 1.04*10^12 with the same C program as for A348791, this time keeping composite
> values. That program reproduces a(2)-a(7). Both new terms were rechecked with a
> separate program that lists every representation: exactly 8 for a(8) and exactly 9
> for a(9).

---

## 3. Cross-reference cleanup (part of the edits above)

- **A082283 is dead** ("Duplicate of A065867"), but A348790 and A348791 both still cite
  it. Point both at **A065867** ("Primes which are the sum of a prime number of
  consecutive primes"), which already cross-references both of them.
- **Add A054859 and A067381** to both entries' cross-references. They are the same
  question with sums of any length.

---

## 4. Sister sequences worth looking at

### A054859: Moser's problem (smallest n that is a sum of consecutive primes in exactly n ways)

- **Current state:** data runs to a(14) = 84941668414584 (Eleanor Waiss, Jul 2026).
- **Source:** J. P. Sorenson and E. Waiss, "Analysis of Algorithms for Moser's
  Problems on Sums of Consecutive Primes", Integers 26A (2026), A24.
  - They computed all n <= 10^14; [10^13, 10^14] took 3 weeks on 560 EPYC cores.
  - They estimate about a year on that machine for [10^14, 10^15], where they expect
    the first n with 15 representations, i.e. a(15).
  - They list five more integers with 14 representations just past 10^14.
- **What it would take us:** our GPU program is the same kind of computation. It would
  need sums of every length (not just prime lengths, including length 1), even values,
  and sums containing 2.
  - That is roughly 5-7x the work per value of the current program.
  - My rough estimate is a day or two on both Sparks for [10^14, 10^15].
  - This is the most valuable target: an open, actively studied problem with a fresh
    paper.

### A067381: smallest prime that is a sum of at least two consecutive primes "in n ways"

- **Current state:** a(12) = 6123584726269 (Giovanni Resta, 2020).
- **Existing evidence:** none of the five integers with 14 representations past 10^14
  in Sorenson–Waiss is prime (I checked with sympy). So a(13) is not among them and
  probably lies above their search limit.
- **What it would take us:** only odd sums matter, so it fits our odd-value design. It
  needs all odd lengths k >= 3 instead of prime k, plus the sums that start at 2 with
  an even number of terms. That is roughly 3-4x the current work per value.
- **Caveat:** the entry has a(3) = a(4) = 311, so it seems to mean "at least n ways"
  despite the wording. That should be clarified with the editors before submitting.

### Lower priority

- **A065867, A066366:** b-files could be extended, but this is routine.
- **Distribution data for A348791:** our runs record how many primes have each count.
  For example, on [10^14, 2.8*10^14] there are 2589 with count 7, 51 with count 8 and
  1 with count 9. This could become a comment or a link if wanted.
- **A082277, A082244 and similar** ("smallest prime that is a sum of prime(n)
  consecutive primes"): easy and unrelated to this work.

---

## 5. Pending: don't submit yet

| Search | Status |
|---|---|
| A348791 a(10) | No count >= 10 below 1.5*10^16 (done Oct 13). Going further needs a new version of the GPU program (larger short/long split) |
| A348790 a(10) | No count >= 10 below 10^14 (done). Not being searched further; see the options below |

Taking A348790 a(10) further would need a GPU pass over [10^14, 10^15) after the
A348791 run: about 3 hours on both Sparks. The GPU runs only kept prime values, so
that range must be covered again for composite values, and the GPU program needs a
small change to report them. (No more studio runs, per your decision of
2026-10-11.)

## 6. Reproducing

Everything is in this folder; see NOTES.md for run logs and validation.

| File | What it is |
|---|---|
| `a348791.c` | First CPU search (stores primes up to N/3) |
| `a348791b.c` | CPU search; `ALLODD=1` keeps composite values, for A348790 |
| `a348791_gpu.cu` | CUDA search for the GB10 (DGX Spark) |
| `verify.c`, `verify2.c` | Independent checkers that list every representation of a given v |
