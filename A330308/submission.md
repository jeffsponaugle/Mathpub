# A330308 family — OEIS submission notes

Checked against the live entries on Oct 15 2026:

| entry | revision | data | status |
|---|---|---|---|
| [A174106](https://oeis.org/A174106) (Σp) | #5, Oct 6 2021 | a(1..12), a(12) = 2962734127453 | **NEW a(13), a(14)**, see below |
| [A174862](https://oeis.org/A174862) (Σp²) | #19, Oct 14 2026 (Jeff) | a(1..15), a(16) > 3.3·10¹⁶ | bound raised to **a(16) > 4·10¹⁶**, see below |
| [A330308](https://oeis.org/A330308) (Σp³) | #20, Dec 12 2019 | a(1..12), a(12) = 33777547344991 | **NEW a(13), a(14)**, see below |
| [A330309](https://oeis.org/A330309) (Σp^p) | #21, Dec 12 2019 | a(1..11), a(11) = 1936133384597 | **NEW a(12), a(13), a(14)**, see below |

## A330309: a(12) = 1936133384597 (= a(11))  — verified, submit-ready

The exhaustive scan from 0 (`scan_0_1e14.txt` on jeff-model2, Oct 15 2026) finds that
the sum at the known a(11) is divisible by 10^12 as well:

    2^2 + 3^3 + ... + 1936133384597^1936133384597 == 5145 * 10^12  (mod 10^16)

so a(11) = a(12) = 1936133384597 (the fourth such pair in this sequence, after
a(4) = a(5), a(6) = a(7), a(8) = a(9)), and the sum is not divisible by 10^13.

Verification:
- [x] independent rescan from 0 with the scalar p^p kernel (64-bit Montgomery, R = 2^64,
      binary powering; the main run used the AVX-512 IFMA kernel), chunk 123456789,
      11 threads (`verify_a330309_12_scalar.txt`, 41.7 min on jeff-model2): the same
      sum mod 10^16 = 5145000000000000 and the same A330309 records a(1..12).
- [x] that rescan's prime count up to 1936133384597, 71045757725, and its sums of p, p^2,
      p^3 there (mod 10^18: 837974646760911294, 541704074548920496,
      932838435242099284) agree with Lucy-Hedgehog in C (`a330308 lucy`) and with the
      separate numpy implementation (`verify_lucy.py`, mod 10^17), neither of which
      sieves the range -- so the rescan summed p^p over exactly the right primes.
- [x] single-threaded reference path (`direct`: sums mod 10^16 in plain arithmetic, p^p with
      the full exponent, no chunks, no residue split; 8.7 h on jeff-model2,
      `verify_a330309_12_direct.txt`): 71045757725 primes, sum of p^p mod 10^16 =
      5145000000000000, records a(1..11) = OEIS and a(12) = 1936133384597.

## A330309: a(13) = 27296327887957  — verified, submit-ready

The same scan (jeff-model2, IFMA kernel, chunks of 5*10^8) found the first prime with
v >= 13 at 27296327887957, with every chunk below it complete:

    2^2 + 3^3 + ... + 27296327887957^27296327887957 == 763 * 10^13  (mod 10^16)

so v = 13 exactly. The scan went on to 10^14 (3204941750802 primes, the sums of p, p^2,
p^3 there equal to Lucy-Hedgehog's) without another prime of v >= 13, so a(14) > 10^14.

Verification:
- [x] independent rescan from 0 on jeff-model3 (scalar p^p kernel, chunk 98765432,
      44 threads, primesieve 12.7 instead of 11.0; 2 h 9 min, `verify_a330309_13_scalar.txt`):
      the same sum mod 10^16 = 7630000000000000 and the same A330309 records a(1..13).
- [x] its prime count and S1, S2, S3 at 27296327887957 equal the Lucy-Hedgehog values of
      both implementations (C `lucy`, numpy `verify_lucy.py`): pi = 912866211873; mod
      10^18: S1 = 245633188004708158, S2 = 900699475093512716, S3 = 466017616790126828.
- The rescan's complete list of primes with v >= 12 below a(13): A330309 1936133384597,
  12640672779997, 27296327887957 (v = 13); A174106 2962734127453, 10368165221719,
  23607926907223, 27114211630169 (the three non-records confirmed by `lucy`);
  A174862 4076200167673.

## Lines for A330309 a(12)-a(13) — SUPERSEDED: paste the a(12)-a(14) lines and comment in the a(14) section below

```
%S A330309 11,751,1129,361649,361649,12462809,12462809,1273183931,1273183931,671946598957,1936133384597,1936133384597,27296327887957
%e A330309 a(11) = a(12) = 1936133384597: 2^2 + 3^3 + 5^5 + ... + 1936133384597^1936133384597 == 5145*10^12 (mod 10^16), so the sum is divisible by 10^12 but not by 10^13.
%e A330309 a(13) = 27296327887957: 2^2 + 3^3 + 5^5 + ... + 27296327887957^27296327887957 == 763*10^13 (mod 10^16).
%E A330309 a(12)-a(13) from _Jeff Sponaugle_, Oct 15 2026
```

Suggested comment. The bound is solid: jeff-model2's sequential scan from 0 reached 10^15 on Oct 16
21:03 UTC with pi(10^15) = 29844570422669 and the sums of p, p^2, p^3 at 10^15 identical to
`lucy 1e15`, and no prime of v >= 14 for p^p (raise it further if stage 3 has gone on when you submit):

```
%C A330309 a(12)-a(13) were found by an exhaustive search of all primes up to 10^15, keeping the running sum mod 2^26 and mod 5^16; a(14) > 10^15. Both terms were confirmed by an independent rescan with different code for p^p. - _Jeff Sponaugle_, Oct 16 2026
```

## A330308: a(13) = 578822460095963  — found Oct 16 2026, 01:47 UTC

Found by jeff-model3 (its Lucy-seeded scan of the sums of p, p^2, p^3, resumed over [2.9e14, 6e14]):

    2^3 + 3^3 + 5^3 + ... + 578822460095963^3 == 37272 * 10^13  (mod 10^18)

(An earlier candidate, 653608486784399 from jeff-model1's range [6e14, 3e15], also has v = 13
but lies above this prime, so it is not a(13).)

- [x] `lucy 578822460095963` gives the same residue (372720000000000000); pi = 17561570815317.
      At 578822460095962 the cube sum is 812399963361778653 (v = 0); the difference is p^3 mod 10^18.
- [x] no earlier prime with v >= 13: [0, 1e14] (jeff-model2) and [1e14, 2.9e14] (jeff-model3) max
      v = 12; [2.9e14, p]: model3's completion frontier passed p with no other v >= 13 line.
- [x] end-to-end check of the scan that found it: jeff-model3's scan of [1e14, 6e14] (seeded by
      Lucy at 1e14, interrupted and resumed at 2.9e14) ends at 6e14 with pi = 18184255291570 and
      sums of p, p^2, p^3 mod 10^18 = 685377265959286201, 550915818307872805, 884366930674255631,
      identical to `lucy 6e14`; its complete list of primes with v >= 13 in [2.9e14, 6e14] is
      A174106 357417613153241 (13), 376556258846087 (13), 408936221705443 (13), 541781239601461 (14);
      A174862 372023681252023 (14), 528602604483193 (13); A330308 578822460095963 (13),
      588910622793707 (13). (`scan_s123_resume.txt`)
- [x] numpy Lucy (`verify_py_a330308_13.txt`, jeff-model3, 2.6 h): pi = 17561570815317, sum of p^3
      mod 10^17 = 72720000000000000 (13 trailing zeros) -- same values.
- [x] jeff-model2's sequential all-four scan from 0 reached it (Oct 16) and reports the same
      first prime with v >= 13 and the same residue 372720000000000000 (`scan_1e14_1e15.txt`).

(The a(13)-only lines that were here are superseded: paste the combined a(13)-a(14) lines in the
A330308 a(14) section below.)

## A174106: a(13) = 357417613153241  — found Oct 16 2026, 00:01 UTC

Found by jeff-model3 (scan of the sums of p, p^2, p^3 over [2.9e14, 6e14], resumed from its
Lucy-seeded scan that started at 1e14):

    2 + 3 + 5 + ... + 357417613153241 == 84129 * 10^13  (mod 10^18)

so the sum is divisible by 10^13 but not 10^14.

- [x] `lucy 357417613153241` gives the same residue (841290000000000000 mod 10^18); pi =
      11005253700445. At 357417613153240 the sum is 840932582386846759 mod 10^18 (v = 0),
      exactly p less.
- [x] no prime below it with v >= 13: [0, 1e14] jeff-model2 (sequential from 0, sums at 1e14
      = lucy), [1e14, 2.9e14] and [2.9e14, p] jeff-model3 (completion frontier past p).
- [x] end-to-end check of the scan that found it: jeff-model3's scan of [1e14, 6e14] (seeded by
      Lucy at 1e14, interrupted and resumed at 2.9e14) ends at 6e14 with pi = 18184255291570 and
      sums of p, p^2, p^3 mod 10^18 = 685377265959286201, 550915818307872805, 884366930674255631,
      identical to `lucy 6e14`; its complete list of primes with v >= 13 in [2.9e14, 6e14] is
      A174106 357417613153241 (13), 376556258846087 (13), 408936221705443 (13), 541781239601461 (14);
      A174862 372023681252023 (14), 528602604483193 (13); A330308 578822460095963 (13),
      588910622793707 (13). (`scan_s123_resume.txt`)
- [x] numpy Lucy (`verify_py_a174106_13.txt`, jeff-model3, 1.8 h): pi = 11005253700445, sum of p
      mod 10^17 = 41290000000000000 (13 trailing zeros) -- independent implementation, same values.
- [x] second, differently seeded scan over it: jeff-model2's sequential all-four scan from 0 (its own
      prefix, not Lucy) reached it on Oct 16 ~05:30 UTC and reports the same first prime with v >= 13
      and the same residue 841290000000000000 (`scan_1e14_1e15.txt`).

## A174106: a(14) = 541781239601461  — found Oct 16 2026, 01:27 UTC (same jeff-model3 run)

    2 + 3 + 5 + ... + 541781239601461 == 6159 * 10^14  (mod 10^18)

- [x] `lucy 541781239601461` gives the same residue (615900000000000000); pi =
      16470817756903. At 541781239601460 the sum is 615358218760398539 (v = 0), exactly p less.
- [x] no earlier prime with v >= 14: [0, 1e14] max v = 12; [1e14, 2.9e14] max v = 12;
      [2.9e14, p]: v = 13 at 357417613153241 (a(13)), 376556258846087, 408936221705443 only.
- [x] end-to-end check of the scan that found it: jeff-model3's scan of [1e14, 6e14] (seeded by
      Lucy at 1e14, interrupted and resumed at 2.9e14) ends at 6e14 with pi = 18184255291570 and
      sums of p, p^2, p^3 mod 10^18 = 685377265959286201, 550915818307872805, 884366930674255631,
      identical to `lucy 6e14`; its complete list of primes with v >= 13 in [2.9e14, 6e14] is
      A174106 357417613153241 (13), 376556258846087 (13), 408936221705443 (13), 541781239601461 (14);
      A174862 372023681252023 (14), 528602604483193 (13); A330308 578822460095963 (13),
      588910622793707 (13). (`scan_s123_resume.txt`)
- [x] numpy Lucy (`verify_py_a174106_14.txt`, jeff-model3, 2.5 h): pi = 16470817756903, sum of p
      mod 10^17 = 15900000000000000 (14 trailing zeros) -- same values.
- [x] jeff-model2's sequential all-four scan from 0 reached it (Oct 16) and reports the same
      first prime with v >= 14 and the same residue 615900000000000000 (`scan_1e14_1e15.txt`).

The run also re-found A174862 a(13) = a(14) = 372023681252023 (sum of squares there
== 4767*10^14 mod 10^18), the first prime with v >= 13 for the squares above 10^14.

```
%S A174106 5,23,35677,106853,632501,31190879,58369153,707712517,26219976521,87424229843,1642257355619,2962734127453,357417613153241,541781239601461
%e A174106 a(13) = 357417613153241: 2 + 3 + 5 + ... + 357417613153241 == 84129*10^13 (mod 10^18).
%e A174106 a(14) = 541781239601461: 2 + 3 + 5 + ... + 541781239601461 == 6159*10^14 (mod 10^18).
%E A174106 a(13)-a(14) from _Jeff Sponaugle_, Oct 16 2026
```

Suggested comment for A174106 (final bound; the scans ended Oct 26 2026):

```
%C A174106 a(13)-a(14) were found by an exhaustive search of all primes up to 4*10^16 (in ranges started from Lucy-Hedgehog prime sums; below 10^16 also in a sequential scan from 0), keeping the running sum mod 2^64 and mod 5^27; a(15) > 4*10^16. - _Jeff Sponaugle_, Oct 26 2026
```

## A330308: a(14) = 4380944497538659  — found Oct 16 2026 ~13:20 UTC, verified

Found by jeff-model3 (its p, p^2, p^3 scan from 3e15, seeded by Lucy at 3e15, resumed at
3.4278e15):

    2^3 + 3^3 + 5^3 + ... + 4380944497538659^3 == 5275 * 10^14  (mod 10^18)

- [x] no earlier prime with v >= 14 for the cube sum -- complete coverage, every range listing
      only v = 13 hits below it: [0, 1e14] (model2, max v = 12); [1e14, 6e14] (model3:
      578822460095963, 588910622793707); [6e14, 3e15] (model1: 653608486784399,
      816844369401119, 1101149026001483, 1488064408792363, 2609920231056407); [3e15, 3.4278e15]
      (model3: 3333420959016691); [3.4278e15, p] (model3: 4344351211829599). model3's
      completion frontier is past p.
- [x] model1's prime count at 3e15 (86688602810119) equals pi from model3's independent Lucy
      seed at 3e15.
- [x] `lucy 4380944497538659` (jeff-model1, 35 min, `lucy_a330308_14.txt`): cube sum mod 10^18 =
      527500000000000000 (v = 14), the scan's value; pi = 125221244410977. At p-1: pi =
      125221244410976, cube sum 641405647025274821 (v = 0); the difference is p^3 mod 10^18 =
      886094352974725179, and the sums of p differ by exactly p.
- [x] numpy Lucy (`verify_py_a330308_14.txt`, jeff-model3, 10.9 h): pi = 125221244410977, cube sum
      mod 10^17 = 27500000000000000 (14 trailing zeros) -- independent implementation, same values.

```
%S A330308 5,233,8783,24763,5828099,9229931,262707241,7717488553,34529828929,311995561321,549120448879,33777547344991,578822460095963,4380944497538659
%e A330308 a(14) = 4380944497538659: 2^3 + 3^3 + 5^3 + ... + 4380944497538659^3 == 5275*10^14 (mod 10^18).
%E A330308 a(13)-a(14) from _Jeff Sponaugle_, Oct 16 2026
```

Suggested comment for A330308:

```
%C A330308 a(13)-a(14) were found by an exhaustive search of all primes up to 4*10^16 (in ranges started from Lucy-Hedgehog prime sums; below 10^16 also in a sequential scan from 0), keeping the running sum mod 2^64 and mod 5^27; a(15) > 4*10^16. - _Jeff Sponaugle_, Oct 26 2026
```

Coverage behind both bounds (sums of p, p^2, p^3, no gaps): [0, 1e15] jeff-model2 sequential from 0
(pi(10^15) and the sums equal `lucy 1e15`); [1e14, 6e14] and [3e15, 5.47e15] jeff-model3; [6e14, 3e15]
and [6e15, 1e16] jeff-model1; [5.47e15, 6e15] jeff-model2. Range joins check out: model1's count at
3e15 = pi from model3's Lucy seed there; model2's count at 6e15 = pi from model1's Lucy seed there;
model1's count at 1e16 = 279238341033925 = the known pi(10^16) = pi from model2's Lucy seed at 1e16.
No prime below 1e16 has v >= 15 for any of the three sums. The sequential scan of all four sums from 0
(jeff-model2, then jeff-model3) also reached 1e16 on Oct 23 2026 with the same pi and sums of p, p^2,
p^3 as `lucy 1e16` and the same records, so every prime below 1e16 was checked twice for these sums.
Above 1e16 (finished Oct 23 and Oct 26 2026): [1e16, 2e16] jeff-model2 (Lucy seed at 1e16: pi = the known
pi(10^16); its count at 2e16 = 547863431950008 = the known pi(2*10^16) = pi from model1's Lucy seed at
2e16) and [2e16, 4e16] jeff-model1 (count at 4e16 = 1075292778753150 = the known pi(4*10^16)). Up to 4e16
no prime has v >= 15 for the sum of p or of p^3 (largest v = 14), and none has v >= 16 for the sum of p^2:
its only v = 15 primes are 31808252495639657 (= A174862 a(15)) and 37082750333343521.

## A174862: a(16) > 4*10^16  — bound only (Oct 26 2026)

The same range scans track the sum of p^2, so they also raise the A174862 bound (the entry says
a(16) > 3.3*10^16, from the GPU search): no prime up to 4e16 makes the sum of squares divisible by 10^16.
They re-found a(13) = a(14) = 372023681252023 and a(15) = 31808252495639657 (sum == 597*10^15 mod 10^18).
Suggested replacement for the bound in the A174862 comment:

```
a(16) > 4*10^16 (exhaustive search of all primes up to 4*10^16 in ranges started from Lucy-Hedgehog prime sums, keeping the running sum mod 2^64 and mod 5^27). - _Jeff Sponaugle_, Oct 26 2026
```

## A330309: a(14) = 4466753957477359  — found Oct 18 2026 ~21:25 UTC, verified Oct 20 2026

Found by the sequential scan of all four sums (jeff-model2 from 0 to 1.058e15, then jeff-model3 from
the same checkpoint; IFMA kernel), with every chunk below it complete:

    2^2 + 3^3 + 5^5 + ... + 4466753957477359^4466753957477359 == 78 * 10^14  (mod 10^16)

The same scan passed A330308 a(14) = 4380944497538659 with the same residue the range scans found,
and its sums of p, p^2, p^3 and pi matched `lucy` exactly at 1e15. It paused for the verification at
5703674500000001 and then finished on jeff-model3 (Oct 23 2026, `results/jeff-model3/scan_all4_resume.txt`):
no prime up to 1e16 has v >= 15 for the p^p sum (largest v in [5.7e15, 1e16]: 14 for all four sums), so
**a(15) > 10^16**. At 1e16 the p^p sum is 4440704842701970 mod 10^16, the prime count is the known
pi(10^16) = 279238341033925, and the sums of p, p^2, p^3 equal `lucy 1e16` exactly (`lucy_1e16.txt`).
The final checkpoint (`results/jeff-model3/a330308_all4_1e16.state`) lets a later `scan N -S` continue
all four sums from 1e16 without redoing [0, 1e16].

Verification (Oct 19-20 2026): independent recomputation of the four sums up to p in three pieces with
the `totals A B` mode, added up by `combine_totals.py` (files in `results/`):
- [x] [0, 1e15] on jeff-model1: scalar p^p code (64-bit Montgomery), AMD EPYC without AVX-512, 26.9 h.
      Its p^p total equals the sequential scan's value at 1e15 (mod 2^26 = 21421240, mod 5^16 =
      106031442522, i.e. 7885543043161272 mod 10^16), and its pi and sums of p, p^2, p^3 equal `lucy 1e15`.
- [x] [1e15+1, 2.2e15] on jeff-model2: IFMA kernel, p^p re-checked against the full-exponent reference on
      every 256th prime, other chunking, 29.1 h.
- [x] [2.2e15+1, p] on jeff-model3: same, 27.9 h.
- [x] combined: p^p sum mod 10^16 = **7800000000000000** (= the scan's value; v = 14); pi = 127603135534369
      and the sums of p, p^2, p^3 mod 10^18 (762116551201029750, 599841935650312860, 028908352464482340)
      equal `lucy 4466753957477359` exactly -- so the pieces covered exactly the primes up to p.

Lines (replace the A330309 block above with these; they include a(12)-a(14)):

```
%S A330309 11,751,1129,361649,361649,12462809,12462809,1273183931,1273183931,671946598957,1936133384597,1936133384597,27296327887957,4466753957477359
%e A330309 a(14) = 4466753957477359: 2^2 + 3^3 + 5^5 + ... + 4466753957477359^4466753957477359 == 78*10^14 (mod 10^16).
%E A330309 a(12)-a(14) from _Jeff Sponaugle_, Oct 19 2026
```

Suggested comment for A330309 (replaces the earlier draft above):

```
%C A330309 a(12)-a(14) were found by an exhaustive sequential search of all primes up to 10^16, keeping the running sum mod 2^26 and mod 5^16; a(15) > 10^16. a(12) and a(13) were confirmed by independent rescans with different code for p^p, a(14) by an independent recomputation of the sum in three pieces (one with different code on a different CPU), whose prime counts and power sums agree with Lucy-Hedgehog prime sums. - _Jeff Sponaugle_, Oct 23 2026
```
