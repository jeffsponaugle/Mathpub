# A330308 family — OEIS submission notes

## Where things stand (live entries checked Oct 28 2026)

| entry | live revision | in the OEIS now | left to submit |
|---|---|---|---|
| [A174106](https://oeis.org/A174106) (Σp) | #9, approved Oct 21 2026 | a(1..14), your a(13), a(14) and comment (a(15) > 10^16) | bound → a(15) > 4\*10^16 |
| [A174862](https://oeis.org/A174862) (Σp²) | #19, approved Oct 14 2026 | a(1..15), your a(13)-a(15) and comment (a(16) > 3.3\*10^16) | bound → a(16) > 4\*10^16 |
| [A330308](https://oeis.org/A330308) (Σp³) | #24, approved Oct 21 2026 | a(1..14), your a(13), a(14) and comment (a(15) > 10^16) | bound → a(15) > 4\*10^16 |
| [A330309](https://oeis.org/A330309) (Σp^p) | #27, approved Oct 21 2026 | a(1..14), your a(12)-a(14) and comment (a(15) > 5.7\*10^15) | bound → a(15) > 10^16 |

All seven new terms are in (the Oct 21 edits were reviewed by Hugo Pfoertner and approved by Michael
De Vlieger). The runs that ended Oct 23-26 only raise the bounds, so each section below is **one edit of
one entry**: every field the work touches, with what to do to it. The text blocks are paste-ready field
contents for the edit form (no `%C A......` prefixes). In each edit:

- **DATA** and **EXTENSIONS**: no change; they already hold the new terms and your credit lines.
- **COMMENTS**: replace your comment line with the new one (same text apart from the bound).
- **EXAMPLE**: optional new lines showing each new term's residue; the entries have none for them yet.
- The signature dates say "updated Oct 28 2026"; change them to the day you submit.

## A174106 (sum of primes): a(15) > 4*10^16

| field | action |
|---|---|
| DATA | no change |
| COMMENTS | replace your Oct 21 line |
| EXAMPLE | optional: add 2 lines |
| EXTENSIONS | no change |

DATA (live):
```
5, 23, 35677, 106853, 632501, 31190879, 58369153, 707712517, 26219976521, 87424229843, 1642257355619, 2962734127453, 357417613153241, 541781239601461
```

COMMENTS — replace
```
a(13)-a(14) were found by an exhaustive search of all primes up to 10^16 (in ranges started from Lucy-Hedgehog prime sums, overlapping a sequential scan from 0 to 10^15), keeping the running sum mod 2^64 and mod 5^27; a(15) > 10^16. - _Jeff Sponaugle_, Oct 21 2026
```
with
```
a(13)-a(14) were found by an exhaustive search of all primes up to 4*10^16 (in ranges started from Lucy-Hedgehog prime sums; below 10^16 also in a sequential scan from 0), keeping the running sum mod 2^64 and mod 5^27; a(15) > 4*10^16. - _Jeff Sponaugle_, Oct 21 2026, updated Oct 28 2026
```

EXAMPLE — optional, add after the two existing lines:
```
a(13) = 357417613153241: 2 + 3 + 5 + ... + 357417613153241 == 84129*10^13 (mod 10^18).
a(14) = 541781239601461: 2 + 3 + 5 + ... + 541781239601461 == 6159*10^14 (mod 10^18).
```

EXTENSIONS (live):
```
a(13)-a(14) from _Jeff Sponaugle_, Oct 21 2026
```

Discussion note:
```
Search extended to 4*10^16 with no 15th term, so the bound becomes a(15) > 4*10^16.
```

## A174862 (sum of squares of primes): a(16) > 4*10^16

| field | action |
|---|---|
| DATA | no change |
| COMMENTS | replace your Oct 14 line |
| EXAMPLE | optional: add 1 line |
| EXTENSIONS | no change |

DATA (live):
```
907, 977, 977, 36643, 1067749, 17777197, 71622461, 2389799983, 31252968359, 49460594569, 1915014433303, 4076200167673, 372023681252023, 372023681252023, 31808252495639657
```

COMMENTS — replace
```
a(13)-a(15) were found by an exhaustive search of all primes up to 3.19*10^16, keeping the running sum of p^2 modulo 10^18. Each new term was confirmed by an independent CPU-only rescan of the interval containing it and by computing Sum_{primes p <= a(n)} p^2 mod 10^18 with a Lucy Hedgehog-type prime-sum algorithm. a(16) > 3.3*10^16. - _Jeff Sponaugle_, Oct 14 2026
```
with
```
a(13)-a(15) were found by an exhaustive search of all primes up to 3.19*10^16, keeping the running sum of p^2 modulo 10^18. Each new term was confirmed by an independent CPU-only rescan of the interval containing it and by computing Sum_{primes p <= a(n)} p^2 mod 10^18 with a Lucy Hedgehog-type prime-sum algorithm. A second exhaustive search of all primes up to 4*10^16 (in ranges started from Lucy-Hedgehog prime sums, keeping the running sum mod 2^64 and mod 5^27) re-found a(13)-a(15); a(16) > 4*10^16. - _Jeff Sponaugle_, Oct 14 2026, updated Oct 28 2026
```

EXAMPLE — optional, add after the two existing lines:
```
a(15) = 31808252495639657: 2^2 + 3^2 + 5^2 + ... + 31808252495639657^2 == 597*10^15 (mod 10^18).
```

EXTENSIONS (live):
```
a(13)-a(15) from _Jeff Sponaugle_, Oct 14 2026
```

Discussion note:
```
A second, independent search of all primes up to 4*10^16 re-found a(13)-a(15) and found no 16th term, so the bound becomes a(16) > 4*10^16.
```

## A330308 (sum of cubes of primes): a(15) > 4*10^16

| field | action |
|---|---|
| DATA | no change |
| COMMENTS | replace your Oct 21 line |
| EXAMPLE | optional: add 2 lines |
| EXTENSIONS | no change |

DATA (live):
```
5, 233, 8783, 24763, 5828099, 9229931, 262707241, 7717488553, 34529828929, 311995561321, 549120448879, 33777547344991, 578822460095963, 4380944497538659
```

COMMENTS — replace
```
a(13)-a(14) were found by an exhaustive search of all primes up to 10^16 (in ranges started from Lucy-Hedgehog prime sums, overlapping a sequential scan from 0 to 10^15), keeping the running sum mod 2^64 and mod 5^27; a(15) > 10^16. - _Jeff Sponaugle_, Oct 21 2026
```
with
```
a(13)-a(14) were found by an exhaustive search of all primes up to 4*10^16 (in ranges started from Lucy-Hedgehog prime sums; below 10^16 also in a sequential scan from 0), keeping the running sum mod 2^64 and mod 5^27; a(15) > 4*10^16. - _Jeff Sponaugle_, Oct 21 2026, updated Oct 28 2026
```

EXAMPLE — optional, add after the three existing lines:
```
a(13) = 578822460095963: 2^3 + 3^3 + 5^3 + ... + 578822460095963^3 == 37272*10^13 (mod 10^18).
a(14) = 4380944497538659: 2^3 + 3^3 + 5^3 + ... + 4380944497538659^3 == 5275*10^14 (mod 10^18).
```

EXTENSIONS (live):
```
a(13)-a(14) from _Jeff Sponaugle_, Oct 21 2026
```

Discussion note:
```
Search extended to 4*10^16 with no 15th term, so the bound becomes a(15) > 4*10^16.
```

## A330309 (sum of p^p): a(15) > 10^16

| field | action |
|---|---|
| DATA | no change |
| COMMENTS | replace your Oct 21 line |
| EXAMPLE | optional: add 3 lines |
| EXTENSIONS | no change |

DATA (live):
```
11, 751, 1129, 361649, 361649, 12462809, 12462809, 1273183931, 1273183931, 671946598957, 1936133384597, 1936133384597, 27296327887957, 4466753957477359
```

COMMENTS — replace
```
a(12)-a(14) were found by an exhaustive sequential search of all primes up to 5.7*10^15, keeping the running sum mod 2^26 and mod 5^16; a(15) > 5.7*10^15. a(12) and a(13) were confirmed by independent rescans with different code for p^p, a(14) by an independent re-computation of the sum in three pieces whose prime counts and power sums agree with Lucy-Hedgehog prime sums. - _Jeff Sponaugle_, Oct 21 2026
```
with
```
a(12)-a(14) were found by an exhaustive sequential search of all primes up to 10^16, keeping the running sum mod 2^26 and mod 5^16; a(15) > 10^16. a(12) and a(13) were confirmed by independent rescans with different code for p^p, a(14) by an independent re-computation of the sum in three pieces whose prime counts and power sums agree with Lucy-Hedgehog prime sums. - _Jeff Sponaugle_, Oct 21 2026, updated Oct 28 2026
```

EXAMPLE — optional, add after the existing line:
```
a(11) = a(12) = 1936133384597: 2^2 + 3^3 + 5^5 + ... + 1936133384597^1936133384597 == 5145*10^12 (mod 10^16), so the sum is divisible by 10^12 but not by 10^13.
a(13) = 27296327887957: 2^2 + 3^3 + 5^5 + ... + 27296327887957^27296327887957 == 763*10^13 (mod 10^16).
a(14) = 4466753957477359: 2^2 + 3^3 + 5^5 + ... + 4466753957477359^4466753957477359 == 78*10^14 (mod 10^16).
```

EXTENSIONS (live):
```
a(10)-a(11) from _Giovanni Resta_, Dec 11 2019
a(12)-a(14) from _Jeff Sponaugle_, Oct 21 2026
```

Discussion note:
```
The sequential search reached 10^16 with no 15th term, so the bound becomes a(15) > 10^16.
```

## Evidence (for questions from the editors)

The result files are in `results/` (index: `results/README.md`). v is the number of trailing zeros of
the running sum (mod 10^18 for p, p^2, p^3; mod 10^16 for p^p).

**Sums of p, p^2, p^3: every prime up to 4\*10^16, no gaps.** Ranges started from Lucy-Hedgehog prime
sums, so they ran in parallel; the prime counts agree wherever two ranges meet:

| range | machine | result files | check where it ends |
|---|---|---|---|
| [0, 10^15] | jeff-model2, sequential from 0 | `scan_0_1e14.txt`, `scan_1e14_1e15.txt` | π and the three sums at 10^14 and 10^15 equal `lucy` |
| [10^14, 6\*10^14] | jeff-model3 | `scan_s123_1e14.txt`, `scan_s123_resume.txt` | sums at 6\*10^14 equal `lucy 6e14` |
| [6\*10^14, 3\*10^15] | jeff-model1 | `scan_s123_6e14.txt` | count at 3\*10^15 = π of jeff-model3's Lucy start there |
| [3\*10^15, 5.47\*10^15] | jeff-model3 | `scan_s123_3e15.txt`, `scan_s123_3e15b.txt` | continues into the next range from its checkpoint |
| [5.47\*10^15, 6\*10^15] | jeff-model2 | `scan_s123_5e15_6e15.txt` | count at 6\*10^15 = π of jeff-model1's Lucy start there |
| [6\*10^15, 10^16] | jeff-model1 | `scan_s123_6e15.txt` | count at 10^16 = the known π(10^16) = 279238341033925 |
| [10^16, 2\*10^16] | jeff-model2 | `scan_s123_1e16.txt`, `scan_s123_1e16b.txt` | count at 2\*10^16 = the known π(2\*10^16) = 547863431950008 |
| [2\*10^16, 4\*10^16] | jeff-model1 | `scan_s123_2e16.txt`, `scan_s123_2e16b.txt` | count at 4\*10^16 = the known π(4\*10^16) = 1075292778753150 |

The sequential scan of all four sums (below) also covers [0, 10^16] a second time for these sums, with
π(10^16) and all three sums equal to `lucy 1e16`. Up to 4\*10^16 the largest v is 14 for the sum of p and
for the sum of p^3; for the sum of p^2 it is 15, at a(15) = 31808252495639657 and at 37082750333343521.

**A174106** (sum of p):
- a(13) = 357417613153241, sum == 841290000000000000 (mod 10^18), v = 13: found by jeff-model3's range
  [2.9\*10^14, 6\*10^14]. `lucy` in C gives the same residue at p (π = 11005253700445), and at p-1 a sum
  exactly p smaller; the numpy Lucy (`verify_py_a174106_13.txt`) agrees; the sequential scan from 0
  (`scan_1e14_1e15.txt`) finds the same first prime with v >= 13 and the same residue.
- a(14) = 541781239601461, sum == 615900000000000000, v = 14: the same three checks
  (π = 16470817756903; `verify_py_a174106_14.txt`). The only v = 13 primes between are 376556258846087
  and 408936221705443.

**A330308** (sum of p^3):
- a(13) = 578822460095963, sum == 372720000000000000 (mod 10^18), v = 13: found by jeff-model3's range
  [2.9\*10^14, 6\*10^14]; C `lucy` (π = 17561570815317; at p-1 the sum differs by p^3), the numpy Lucy
  (`verify_py_a330308_13.txt`) and the sequential scan from 0 agree. (653608486784399, found first by
  jeff-model1, also has v = 13 but is larger.)
- a(14) = 4380944497538659, sum == 527500000000000000, v = 14: found by jeff-model3's range
  [3.43\*10^15, 5.47\*10^15]; C `lucy` at p and p-1 (`jeff-model1/lucy_a330308_14.txt`, π =
  125221244410977), the numpy Lucy (`verify_py_a330308_14.txt`) and the sequential all-four scan agree.

**A174862** (sum of p^2): the same ranges re-found a(13) = a(14) = 372023681252023 (sum == 4767\*10^14
mod 10^18, v = 14) and a(15) = 31808252495639657 (sum == 597\*10^15, v = 15, in `scan_s123_2e16b.txt`).
No prime up to 4\*10^16 has v >= 16.

**A330309** (sum of p^p, kept mod 2^26 and 5^16): one sequential scan from 0 (jeff-model2 to 1.058\*10^15,
then jeff-model3 from the same checkpoint, AVX-512 IFMA code) found all three terms.
- a(11) = a(12) = 1936133384597, sum == 5145000000000000 (mod 10^16), v = 12: confirmed by a rescan from
  0 with the scalar p^p code (`verify_a330309_12_scalar.txt`) and by the single-threaded reference path
  `direct`, which uses plain arithmetic and the full exponent (`verify_a330309_12_direct.txt`, 8.7 h).
  The rescan's π (71045757725) and sums of p, p^2, p^3 at p equal both Lucy implementations.
- a(13) = 27296327887957, sum == 7630000000000000, v = 13: confirmed by a scalar rescan from 0 on another
  machine (`verify_a330309_13_scalar.txt`); its π (912866211873) and sums at p equal both Lucys.
- a(14) = 4466753957477359, sum == 7800000000000000, v = 14: confirmed by recomputing the sum up to p in
  three pieces with the `totals` mode: [0, 10^15] on jeff-model1 (scalar code, AMD CPU without AVX-512),
  [10^15, 2.2\*10^15] on jeff-model2, [2.2\*10^15, p] on jeff-model3. Combined (`combine_totals.py`) they
  give the same sum, and π = 127603135534369 and the sums of p, p^2, p^3 equal `lucy 4466753957477359`.
- a(15) > 10^16: the scan reached 10^16 on Oct 23 (`jeff-model3/scan_all4_resume.txt`) with no v >= 15;
  at 10^16 π and the sums of p, p^2, p^3 equal `lucy 1e16` (`jeff-model3/lucy_1e16.txt`).
