# OEIS submission: Carmichael counts below 10^25

Prepared 23 Nov 2026. Nothing has been submitted. On that day A055553 still ended at
a(24) = 308279939, showed "approved", and had no visible pending edit.

How to use this file: there is one section per OEIS entry. In each, the DATA block is the complete
field, ready to copy over the existing one; the only change is the new last term. The other
blocks are lines to add. A field that is not mentioned stays as it is.

Every number comes from `results/tally25.txt`, the verified final table of the run. The existing
terms of all eleven entries on oeis.org were compared with that table and agree.

## Before you submit: the OEIS rules on AI

The OEIS has a page on this, <https://oeis.org/wiki/Use_of_AI_for_OEIS_Submissions>. It applies
to updates of existing sequences too. The points that matter here:

* The human author is responsible for the correctness of anything an AI produced and must verify
  the terms. The FAQ lists "unverified AI-generated content" as a reason for rejection.
* Prohibited: using AI to generate the full text of comments, and pasting AI-generated text into
  the pink boxes (the discussion part of an edit) as responses to editors.
* Prohibited: submitting an AI-generated program you do not understand, including its limits.
* Prohibited: naming an AI tool as author or co-author.

How that bears on this file:

* The programs for this computation, and the Python example below, were written by an AI
  assistant (Claude). You are the one vouching for the terms; read the policy page and decide
  whether you can.
* DATA and EXTENSIONS are numbers and one formula line. Enter them as they are.
* The COMMENTS for A055553 are suggestions for content. Put them in your own words, or leave
  them out.
* The explanation to the editors has to be yours. The last-but-one section lists the facts to
  draw on; it is a list of facts on purpose, not a text to paste.
* I recommend saying openly in the edit discussion that the software was AI-written. The editors
  will ask how a term this expensive was obtained.

## A055553: Number of Carmichael numbers (A002997) less than 10^n

New term: a(25) = 774716397. Current last term: a(24) = 308279939. Offset 1 and keywords
(nonn, more) stay.

DATA

```
0, 0, 1, 7, 16, 43, 105, 255, 646, 1547, 3605, 8241, 19279, 44706, 105212, 246683, 585355, 1401644, 3381806, 8220777, 20138200, 49679870, 123381982, 308279939, 774716397
```

EXTENSIONS: add as the last line

```
a(25) from ~~~~
```

The four tildes become your name and the date when you save. The form follows the Style Sheet's
example ("a(10)-a(24) from _Name_, date") and the existing lines of the entry. The Style Sheet
does not say whether tildes belong on the EXTENSIONS line itself, so the editors may reformat it.

COMMENTS: suggested content (the entry has no comments at present)

```
Of the 774716397 Carmichael numbers below 10^25, 139763 have 13 prime factors, 1599 have 14 and 2 have 15; none has more. For 3 to 12 prime factors see A132195, A174612-A174617, A299710, A299711 and A392847. - ~~~~
```

```
a(25) comes from a single computation and has not been confirmed independently. - ~~~~
```

The first records counts that have no entry of their own (there are no OEIS sequences for 13, 14
or 15 prime factors). The second is the honest status; the editors may prefer it in EXTENSIONS,
or may hold the term until someone confirms it.

LINKS: add one line if you upload the supporting file (see "Files to upload")

```
_Your Name_, <a href="/A055553/a055553_1.txt">Carmichael numbers below 10^n by number of prime factors for n = 3..25, and counts below m*10^23</a>
```

Write your name between underscores as in the other LINKS lines of the entry, and use the file
name the OEIS shows after the upload if it differs.

PROG: add at the end (optional; a small program for checking the first terms)

```python
(Python)
# Sieve on Korselt's criterion: for a prime p, "p | n and p-1 | n-1" means n == p (mod p*(p-1)).
# acc[n] collects the product of these p; acc[n] == n exactly for the Carmichael numbers.
# Their prime factors are below sqrt(n). Work is proportional to 10^n: for small n only.
from math import isqrt
def carmichael_below(limit, seg=1 << 22):
    r = isqrt(limit)
    is_prime = bytearray([1]) * (r + 1)
    primes = []
    for p in range(3, r + 1, 2):
        if is_prime[p]:
            primes.append(p)
            is_prime[p * p::2 * p] = bytes(len(range(p * p, r + 1, 2 * p)))
    found = []
    for lo in range(0, limit, seg):
        hi = min(lo + seg, limit)
        acc = [1] * (hi - lo)
        for p in primes:
            m = p * (p - 1)
            first = p + m
            if first < lo:
                first += -(-(lo - first) // m) * m
            for n in range(first, hi, m):
                acc[n - lo] *= p
        found += [n for n, a in enumerate(acc, lo) if a == n and n > 1]
    return found
def A055553_list(nmax):
    c = carmichael_below(10**nmax)
    return [sum(1 for x in c if x < 10**n) for n in range(1, nmax + 1)]
print(A055553_list(8))  # ~~~~
```

The b-file needs nothing: the entry has no uploaded b-file, the one shown is generated by the
server from the entry and will follow the new DATA.

## A132195: Number of three-prime Carmichael numbers less than 10^n

New term: a(25) = 2835289. Current last term: a(24) = 1494738. Offset 3.

DATA

```
1, 7, 12, 23, 47, 84, 172, 335, 590, 1000, 1858, 3284, 6083, 10816, 19539, 35586, 65309, 120625, 224763, 420658, 790885, 1494738, 2835289
```

EXTENSIONS: add (the entry has no EXTENSIONS line yet)

```
a(25) from ~~~~
```

## A174612: Number of four-prime Carmichael numbers less than 10^n

New term: a(25) = 838642. Current last term: a(24) = 548265. Offset 0.

DATA

```
0, 0, 0, 0, 0, 4, 19, 55, 144, 314, 619, 1179, 2102, 3639, 6042, 9938, 16202, 25758, 40685, 63343, 98253, 151566, 232742, 357078, 548265, 838642
```

EXTENSIONS: add as the last line

```
a(25) from ~~~~
```

## A174613: Number of five-prime Carmichael numbers less than 10^n

New term: a(25) = 5322963. Current last term: a(24) = 3429390. Offset 0.

DATA

```
0, 0, 0, 0, 0, 0, 1, 3, 27, 146, 492, 1336, 3156, 7082, 14938, 29282, 55012, 100707, 178063, 306310, 514381, 846627, 1370257, 2181324, 3429390, 5322963
```

EXTENSIONS: add as the last line

```
a(25) from ~~~~
```

## A174614: Number of six-prime Carmichael numbers less than 10^n

New term: a(25) = 34464465. Current last term: a(24) = 19665194. Offset 0.

DATA

```
0, 0, 0, 0, 0, 0, 0, 0, 0, 14, 99, 459, 1714, 5270, 14401, 36907, 86696, 194306, 414660, 849564, 1681744, 3230120, 6034046, 11007792, 19665194, 34464465
```

EXTENSIONS: add as the last line

```
a(25) from ~~~~
```

## A174615: Number of seven-prime Carmichael numbers less than 10^n

New term: a(25) = 126040433. Current last term: a(24) = 62338997. Offset 0.

DATA

```
0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 41, 262, 1340, 5359, 19210, 60150, 172234, 460553, 1159167, 2774702, 6363475, 14056367, 30038569, 62338997, 126040433
```

EXTENSIONS: add as the last line

```
a(25) from ~~~~
```

## A174616: Number of eight-prime Carmichael numbers less than 10^n

New term: a(25) = 234824215. Current last term: a(24) = 99469866. Offset 0.

DATA

```
0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 7, 89, 655, 3622, 16348, 63635, 223997, 720406, 2148017, 6015901, 16005646, 40696220, 99469866, 234824215
```

EXTENSIONS: add as the last line

```
a(25) from ~~~~
```

## A174617: Number of nine-prime Carmichael numbers less than 10^n

New term: a(25) = 226570060. Current last term: a(24) = 81041495. Offset 0.

DATA

```
0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 27, 170, 1436, 8835, 44993, 196391, 762963, 2714473, 8939435, 27660029, 81041495, 226570060
```

EXTENSIONS: add as the last line

```
a(25) from ~~~~
```

## A299710: Number of ten-prime Carmichael numbers less than 10^n

New term: a(25) = 112558606. Current last term: a(24) = 33199094. Offset 16.

DATA

```
23, 340, 3058, 20738, 114232, 547528, 2347828, 9178659, 33199094, 112558606
```

EXTENSIONS: add as the last line

```
a(25) from ~~~~
```

## A299711: Number of eleven-prime Carmichael numbers less than 10^n

New term: a(25) = 27933830. Current last term: a(24) = 6529921. Offset 17.

DATA

```
1, 49, 576, 5804, 42764, 262818, 1388714, 6529921, 27933830
```

EXTENSIONS: add as the last line

```
a(25) from ~~~~
```

## A392847: Number of twelve-prime Carmichael numbers less than 10^n

New term: a(25) = 3186530. Current last term: a(24) = 547590. Offset 19.

DATA

```
2, 56, 983, 10018, 81434, 547590, 3186530
```

EXTENSIONS: add (the entry has no EXTENSIONS line yet)

```
a(25) from ~~~~
```

## Notes that apply to all the entries

* None of the eleven entries has an uploaded b-file; the b-files shown are generated by the
  server from the entry, so there is nothing to upload or update for them.
* The ten per-factor terms (3 to 12 prime factors) plus the counts for 13, 14 and 15 prime
  factors in the A055553 comment add up to 774716397.
* All DATA fields stay under the Style Sheet's guideline of about 260 characters; the longest
  is 169.
* Not part of this edit: the CROSSREFS line shared by the per-factor entries lists k = 3 to 11
  and does not mention A392847 (twelve-prime), which was added in January 2026.

## Files to upload

Both go with A055553 and both are optional. The OEIS requires supporting files to be named
starting with the entry's number in the form a055553; `a055553.txt` is already taken by an
existing file of the entry.

| File | What it is for |
| --- | --- |
| `results/a055553_1.txt` | Reference and confirmation. Counts by number of prime factors for n = 3..25, and the number of Carmichael numbers below m*10^23 for m = 10..100. Someone repeating the computation can compare against these intermediate values, not only against the final count. Needs the LINKS line given in the A055553 section. |
| `results/a055553_Py.txt` | The Python example as a file, with a longer explanation at the top. It is the same program as the PROG block; the Style Sheet prefers programs inline in PROG and suggests a file only for very long ones, so use one or the other. Run it with `python3 a055553_Py.txt 8`. |

Not suitable for upload:

* The 774716397 numbers themselves (13 GB, on the compute machine). The entry already links two
  externally hosted lists (up to 10^22 and up to 10^24), so the precedent is to host the list
  somewhere public and add a LINKS line. That needs a place to host it and is your decision.
* The verification logs in `results/` (`tally25.err`, `compare25.txt`, `check24final.log`,
  `coordinator_status.json`). Keep them to answer questions from the editors.

## About the Python example

What it does, so that you can check it yourself before submitting:

* A composite n is a Carmichael number exactly when n is squarefree and p - 1 divides n - 1 for
  every prime p dividing n (Korselt). For one prime p, "p divides n and p - 1 divides n - 1" is
  the single congruence n = p (mod p(p-1)).
* For every odd prime p up to sqrt(limit) the program steps through those n (skipping n = p
  itself) and multiplies `acc[n]` by p. At the end `acc[n] == n` means n is a product of distinct
  primes that all pass the test, which is the criterion.
* Primes up to sqrt(limit) are enough: if p is the largest prime factor of n = p*m, then p - 1
  divides n - 1 = (p-1)m + (m-1), so p - 1 divides m - 1, so p <= m, and p = m is impossible for a
  squarefree n. Hence p*p < n.
* The numbers are handled in segments of about 4 million so that memory stays small.

What was tested: the list below 200000 equals a direct factor-and-check of every number; segment
sizes from 1 to 10^7 give the same list; a(1)..a(10) come out as 0, 0, 1, 7, 16, 43, 105, 255,
646, 1547.

Its limits: plain Python, and the work is proportional to 10^n. On a laptop a(1)..a(8) take
about 2 seconds, a(1)..a(9) about 20 seconds and a(1)..a(10) about 5 minutes; each further term
takes ten times as long or a little more. It is a check of the small terms, not a way to reach
the large ones.

## Facts for your explanation to the editors

How it was computed

* Exhaustive search of all Carmichael numbers below 10^25, organised as a tree over the smallest
  prime factors (preproducts), following the approach of Pinch and of Shallue and Webster; small
  preproducts use the D-Delta method.
* The inner loops run on GPUs as a filter that can pass too much but never too little. Every
  reported number is then proven Carmichael on the CPU: complete factorisation and Korselt's
  criterion.
* Run from 11 Nov 2026 05:19 UTC to 16 Nov 2026 09:38 UTC, 124.3 hours, on four GPUs (two NVIDIA
  DGX Spark, two RTX A5500), 3974 work blocks.

What was checked

* The same run reproduces a(3)..a(24) and, for each, the published split by number of prime
  factors.
* The numbers below 10^24 found by the run are exactly the 308279939 numbers in Shallue and
  Webster's published table. This is a comparison of the sets, not only of the counts.
* A separate program re-proved all 774716397 numbers from scratch: 0 failures, 0 duplicates.
* 132 of the 3974 blocks were recomputed on a different machine, with identical results.
* Within the last decade the count per 10^23 falls off smoothly up to 10^25, and the smaller of
  the two 15-factor numbers is 6553130926752006031481761 = A006931(15).

What is not established

* Completeness between 10^24 and 10^25 (466436458 numbers) has no external reference. It rests
  on one run of one code base. Every number in that range is proven Carmichael; what cannot be
  shown from outside is that none is missing.
* The software was written by an AI assistant. The verification program is separate from the
  search program, but both come from the same source.

## Before submitting

1. Read <https://oeis.org/wiki/Use_of_AI_for_OEIS_Submissions> and decide whether you can vouch
   for the terms as it requires.
2. Consider asking for independent confirmation first. Shallue and Webster computed a(23) and
   a(24) and are the people best placed to check a count at 10^25 or to compare lists. The Style
   Sheet has a form for recording that afterwards ("a(25) verified by _Name_, date").
3. Read and run the Python example yourself.
4. Make a backup of the result files; they exist in one place.
