# OEIS submission candidates from the A007508 project

Cross-checked against OEIS with the JSON search API
(`https://oeis.org/search?fmt=json&q=id:A......`) on 2026-10-03, 10-10 and
10-19. "Now" is the DATA field at the last check, with the extension line
that added the last term.

**Status legend**
- 🟢 **DONE** — in OEIS, nothing left to do
- 🟡 **READY / IN PROGRESS** — computed or verified here, submission or a run outstanding
- 🔴 **TO DO** — needs computation first (tool exists, or needs the generalization in section 4)
- ⚫ **CLOSED** — extended by others or out of reach; nothing to add

## Summary (2026-10-19)

| status | sequence | what we add | next action |
|---|---|---|---|
| 🟢 | A167874 primes in twin pairs < 10^n | a(19) | none (in OEIS Oct 10) |
| 🟢 | A350826 sextuplets, n-digit initial term | a(18)-a(20) | none (in OEIS Oct 8) |
| 🟢 | A350825 5-tuples per decade | a(10)-a(16) + formula | none (in OEIS Oct 11, verified by primesieve) |
| 🔴 | A033843 twin pairs < 2^n | a(42)-a(57) | patch bound handling, ~1 week GPU |
| 🔴 | A369109 twin pairs ≤ 10^n, p ≡ 1 (mod 4) | a(13)-a(17) | residue split in the count, ~5 days GPU |
| 🔴 | A049035 / A093683 twin pairs ≤ 10^n-th prime | a(14)-a(16) | bound handling, 3 h / 1.5 d / 3 w |
| 🔴 | A146214 / A147797 10^n-th twin prime | a(11)-a(14) / a(14)-a(15) | locate m-th survivor, days |
| 🔴 | A396644 cousin pairs < 2^n | a(40)-a(57) | pair-sieve generalization, ~1 week |
| 🔴 | A370158 {p,p+2,p+6,p+12} < 10^n | a(15)-a(18) | constellation sieve, hours to weeks |
| 🔴 | A125517 5-tuples ≤ 10^n | a(17), a(18) | constellation sieve, days to weeks (also feeds A350825) |
| 🔴 | A050258 quadruplets < 10^n | a(18) | constellation sieve, ~1 month |
| 🔴 | A055737 prime triples < 10^n | a(15)-a(18) | constellation sieve, hours to weeks |
| 🔴 | A118552 / A152127 sums of twin / cousin pairs < 10^n | a(16), a(17) | 128-bit sum accumulator, 7 h / 5 d |
| ⚫ | A007508 twin pairs < 10^n | nothing | optional program link; a(20) ~100 GPU-months |
| ⚫ | A080840, A152052, A080841 cousin / sexy < 10^n | nothing | Chaffin to 10^19 (2026) |
| ⚫ | A063501 sextuplets ≤ 10^n | nothing | yours, to 10^20 (Oct 2026) |

Our tools: the CPU twin sieve (`a007508.c`, verified to a(15), works to 10^20)
and the GPU twin sieve (`gpu/a007508_cuda.cu`, GB10, verified to a(15)),
plus primesieve 12 for direct k-tuplet counts. Measured GPU rates: 3.8e11
numbers/s at 10^15, 2.2e11 at 10^17, 1.8e11 at 10^18; primesieve -c5 at
10^15: Studio 7.0e10, each Spark 5.3e10, M3 Max 3.6e10, Orin Nano 5.5e9.
Time estimates below are for one DGX Spark unless noted.

## 1. Derived from existing terms — all 🟢 DONE

### 🟢 A167874 — primes < 10^n that belong to a twin prime pair
- Formula in the entry: a(n) = 2*A007508(n) - 1 (5 is counted once).
- In OEIS since 2026-10-10: a(19) = 14475036187469089 from Jeff Sponaugle,
  derived from A007508(19) (Chaffin, corrected Jul 08 2026). 19 terms.

### 🟢 A350826 — prime sextuplets with an n-digit initial term
- In OEIS since 2026-10-08: a(18) = 3439443854, a(19) = 24711327817,
  a(20) = 180637585474 (Jeff Sponaugle), as differences of A063501, with a
  comment giving the straddle argument (a sextuplet with members of
  different lengths would have to start at 10^n - 3, needing 10^n + 1
  prime). 20 terms.

### 🟢 A350825 — prime 5-tuples with initial member between 10^(n-1) and 10^n
- In OEIS since 2026-10-11: a(10)-a(16) = 33193, 204898, 1306911, 8665337,
  59193016, 415670619, 2988054630 (Jeff Sponaugle), with the formula
  a(n) = A125517(n) - A125517(n-1) for n >= 4 provided 10^n + 1 is composite,
  and the straddle comment. 16 terms.
- Verification record (2026-10-10/11), all seven terms reproduced exactly by
  per-decade counts with `primesieve LO HI -c5` (counts both 5-tuple
  patterns; a tuplet counts only when all members lie inside [LO, HI]):

  | n | value | machine, time |
  |---|---|---|
  | 10 | 33193 | M3 Max, <1 s |
  | 11 | 204898 | M3 Max, 1 s |
  | 12 | 1306911 | M3 Max, 9 s |
  | 13 | 8665337 | M3 Max, 2 min |
  | 14 | 59193016 | M3 Max, 29 min |
  | 15 | 415670619 | M3 Max, 6.1 h |
  | 16 | 2988054630 | Studio + 2 Sparks, 16 h wall |

  Decade 16 pieces [i*10^15, (i+1)*10^15] (piece 7 split at 7.5e15):
  Studio 1-4 = 390169461, 362113856, 345179938, 333267916; spark1 5, 6, 7a =
  324113179, 316692264, 155982925; spark2 7b, 8, 9 = 154563581, 305260167,
  300711343. No 5-tuple straddles any cut used (Miller-Rabin on the
  candidates just below each cut; cuts that are multiples of 30 cannot be
  straddled). Logs: `a350825.out` here, `~/A007508/a350825_16.log` on each
  remote host.
- Why the formula's condition is harmless: 10^n + 1 can be prime only for n a
  power of 2, and it is composite with known factors for n = 4, 8, ..., 2^18
  (A185121, A102050); the first unknown case is n = 2^19, far beyond any
  computable term.

## 2. ⚫ Our main sequence: A007508 — twin prime pairs below 10^n
- Now: 19 terms, a(19) = 7237518093734545 (Chaffin, Jun 2026, corrected Jul
  2026). a(17)-a(18) Oliveira e Silva; a(16) Sebah (corrected Jacobsen 2014).
- We reproduced a(1)..a(15) with two independent implementations (CPU, GPU).
  No new term is within reach: a(20) is ~100 GB10-GPU-months.
- Optional: a link to the programs once they are on GitHub (the entry links
  Nicely's, Oliveira e Silva's and Richstein's programs), or a short comment
  that a(14)-a(15) were independently confirmed. Low priority.

## 3. 🔴 New terms with the existing twin sieve plus a small patch

The sieve counts pairs with k < K, p = 30k + r. Counting below an arbitrary
bound N (2^n, the 10^n-th prime) needs one addition: finish the last partial
block of 30 by testing its at most three candidates directly.

### 🔴 A033843 — twin prime pairs with lesser member < 2^n
- Now: 41 terms, a(41) = 3879202049 (a(39)-a(41) Hugo Pfoertner, Feb 2024).
  Unchanged since Oct 3.
- Submit a(42)..a(57) with a b-file. GPU time, cumulative from 2^41:
  2^50 (1.1e15) ~1 h, 2^53 ~8 h, 2^55 ~1.5 days, 2^57 (1.4e17) ~7 days.
  Also recompute a(1)..a(41) as a check (2^41 = 2.2e12: seconds).

### 🔴 A369109 — twin pairs with p <= 10^n and p ≡ 1 (mod 4)
- Now: 12 terms, a(12) = 935286453 (Amiram Eldar, Jun 2024). Unchanged.
- p mod 4 follows from the parity of k and the class r, so the count splits
  by masking alternate k in the popcount. Submit a(13)..a(17):
  a(15) ~45 min, a(16) ~7 h, a(17) ~5 days cumulative; a(18) ~2 months.

### 🔴 A049035 / A093683 — twin pairs with smaller member <= the 10^n-th prime
- Now: 13 terms each, a(13) = 408231310520 (Eduard Roure Perdices, Jan 2024).
  Unchanged.
- Bounds are the 10^n-th primes (A006988), known far beyond this. Submit
  a(14) (bound 3.5e15, ~3 h), a(15) (3.7e16, ~1.5 days), a(16) (3.9e17,
  ~3 weeks). The two sequences differ only in the boundary convention.

### 🔴 A146214 — the 10^n-th lesser twin prime; A147797 — A001097(10^n)
- Now: A146214 has 11 terms, a(10) = 6100479510551; A147797 has 14 terms,
  a(13) = 4646528385435887 (Donovan Johnson, 2009). Unchanged.
- Needs locating the exact m-th survivor: count chunks until the running
  total passes m, then enumerate the last segment (half a day of work on the
  CPU tool). Submit A146214 a(11)..a(14) (the 10^14-th pair is near 1.1e17,
  ~6 days) and A147797 a(14)..a(15) (near 5.4e16 and 6e17: 2 days, 4 weeks).

## 4. 🔴 New terms needing a generalized constellation sieve

The twin sieve is a "pairs (p, p+d) in residue classes R mod 30" sieve with
R = {11,17,29}, d = 2. Making R and the offset list parameters gives cousin
pairs ({7,13,19}, +4), sexy pairs ({1,7,11,13,17,23}, +6), and constellations
(one or two classes, 3 to 6 progressions per prime). The GPU kernels only
need the wheel tables and presieve patterns regenerated; roughly a day or
two of work and validation against primesieve's -c3/-c4/-c5 counts.

| status | sequence | counts | now (unchanged since Oct 3) | candidate terms | GPU time |
|---|---|---|---|---|---|
| 🔴 | A396644 | cousin pairs < 2^n (upper member) | 39 terms, 2^39 | a(40)..a(57) | ~1 week to 2^57 |
| 🔴 | A370158 | {p,p+2,p+6,p+12}, p < 10^n | a(14) (Martin Ehrenstein, Feb 2024) | a(15)..a(18) | 1 h, 8 h, 4 days, 5 weeks |
| 🔴 | A125517 | 5-tuples, largest <= 10^n | a(16) (Norman Luhn, Nov 2021) | a(17), a(18) | ~4 days, ~5 weeks; each new term gives A350825 another term for free |
| 🔴 | A050258 | quadruplets {p,p+2,p+6,p+8}, largest < 10^n | a(17) (Jonathan Webster, Jun 2018) | a(18), maybe a(19) | ~4 weeks; a(19) ~1 year |
| 🔴 | A055737 | triples {p,p+2,p+6} or {p,p+4,p+6} < 10^n | a(14) (Charles R Greathouse IV, Feb 2022) | a(15)..a(18) | 1 h, 8 h, 4 days, 5 weeks |
| 🔴 | A118552 | sum of twin prime pairs < 10^n | a(15) (Chaffin, Jun 2026) | a(16), a(17) | 7 h, 5 days (128-bit sum accumulator) |
| 🔴 | A152127 | sum of cousin primes < 10^n | a(15) (Chaffin, Jun 2026) | a(16), a(17) | same, cousin classes |

primesieve alone can also do A125517 a(17) (10^17 with -c5: about 12 days
on the Studio, or 4 days split across Studio and both Sparks) and A055737,
A050258 via -c3 / -c4, with no new code; the GPU sieve is the faster path.
Times assume twin-sieve cost per number; sparser constellations are cheaper
because their candidate classes are rarer (a quadruplet sieve with a
mod-30030 wheel has one candidate per 155 integers).

## 5. ⚫ Closed: extended by others, nothing to add below 10^20

| sequence | counts | state |
|---|---|---|
| A080840, A152052 | cousin primes < 10^n (upper / lower member) | a(19), Chaffin Jun 2026 (corrected Jul 2026) |
| A080841 | pairs (p, p+6) with q < 10^n | a(19), Chaffin Jun 2026 |
| A063501 | sextuplets, largest <= 10^n | a(20), Jeff Sponaugle Oct 2026 |
| A007508 | twin pairs below 10^n | a(19), Chaffin 2026 |

## 6. Suggested order for the 🔴 items

1. Patch the bound handling and run A033843 to 2^53 overnight, then to
   2^57; run A369109 to a(16) alongside (both reuse the twin kernels).
2. Start A125517 a(17) with primesieve -c5 split across the Studio and
   Sparks whenever they are idle (no code needed); it yields A350825 a(17).
3. Generalize the residue classes and offsets; do A396644 and A370158 first
   (cheap, recent sequences with active editors), then A050258 a(18).

OEIS mechanics: terms beyond the ~260-character DATA line go in a b-file
(`b######.txt`, "n a(n)" per line); add an EXTENSIONS line "a(k)-a(m) from
Jeff Sponaugle, <date>"; for derived terms state the formula in FORMULA and
the dependency in a COMMENT; for computed terms editors like a note on the
method and an independent check (the CPU/GPU pair or primesieve gives one).
