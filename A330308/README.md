# A330308 — sums of prime powers divisible by 10ⁿ (and A174106, A174862, A330309)

Tool for computing and extending [OEIS A330308](https://oeis.org/A330308) and its three
cross-references, which all ask for the first prime at which a running sum over the
primes ends in n zeros:

| sequence | sum over primes q ≤ p | a(n) = smallest prime p with 10ⁿ dividing the sum | known when this started (Oct 15 2026) |
|---|---|---|---|
| [A174106](https://oeis.org/A174106) | q | 5, 23, 35677, … | a(1..12), a(12) = 2962734127453 (Carmody 2010) |
| [A174862](https://oeis.org/A174862) | q² | 907, 977, 977, … | a(1..15), a(16) > 3.3·10¹⁶ (Jeff, Oct 14 2026) |
| [A330308](https://oeis.org/A330308) | q³ | 5, 233, 8783, … | a(1..12), a(12) = 33777547344991 (Buhrow 2010) |
| [A330309](https://oeis.org/A330309) | q^q | 11, 751, 1129, … | a(1..11), a(11) = 1936133384597 (Resta 2019) |

Ben Buhrow reported scanning the first three sums to 10¹⁴ in April 2010
([Mersenneforum thread 13181](https://www.mersenneforum.org/showthread.php?t=13181),
post #64) without a 13th term for q or q³, so A174106 a(13) and A330308 a(13) are
both > 10¹⁴. Nothing beyond the OEIS data has been posted since (the thread's last
posts are from Dec 2019).

## How it works

Single C file, pthreads, primesieve (same pipeline as `../A252768`); see the header
comment of `a330308.c` for the full theory of operation.

* **Residues, not sums.** 10ⁿ | S is decided by S mod 2ⁿ and S mod 5ⁿ. The scan keeps
  S₁, S₂, S₃ mod 2⁶⁴ (wrapping arithmetic) and mod 5²⁷, and S_P mod 2²⁶ and 5¹⁶,
  so valuations up to 27 (16 for q^q) are exact.
* **Parallel prefix sums.** The range is cut into chunks; each worker sieves a chunk,
  forms its totals, takes its starting residues from the previous chunk in an ordered
  hand-off, then replays the chunk's primes (stored as one gap byte each) with exact
  residues. The range is sieved once.
* **Offset power sums.** For primes q = lo + d of a chunk the exact integers
  Σd, Σd², Σd³ give Σq^k for k ≤ 3 by the binomial theorem, so per prime only two
  64-bit multiplications are needed; the 5-adic residue is formed only when the 2-adic
  residue already ends in enough zero bits (probability 2⁻ᵗ).
* **q^q.** q^q mod 2²⁶ = q^(q mod 2²⁴) and q^q mod 5¹⁶ = q^(q mod 4·5¹⁵). An AVX-512
  IFMA kernel (8 lanes × 8 interleaved vectors, Montgomery multiplication with
  R = 2⁵², lazy reduction, 2-bit fixed windows) does this in ~11.6 ns per prime on
  one Sapphire Rapids core, 17× the scalar code. Every 4096th prime of every chunk is
  recomputed with a plain full-exponent reference and must agree.
* **Records only.** A chunk only needs to detect valuations above the best one found
  below the completion frontier, so after the first chunks almost every prime is
  rejected by a single mask test.
* **Checks.** Each chunk's replay must reproduce its sieve-pass totals exactly.
  `lucy X` computes π(X) and S₁, S₂, S₃ at X mod 10¹⁸ with the Lucy–Hedgehog
  recursion (no sieving of the range), an independent check of the scan's sums at
  checkpoints and at every new term. `direct P` is a plain single-threaded reference
  with 128-bit arithmetic mod 10¹⁸.

## Usage

```
make                      # needs primesieve >= 11; IFMA kernel picked at run time
./a330308 selftest        # 22 checks, ~41 s on jeff-model2
./a330308 scan 1e15 -S a330308.state -i 300   # resumable exhaustive scan from 0
./a330308 scan 1e15 -P 0  # without q^q: 1.76e10 numbers/s instead of 1.0e10
./a330308 lucy 1e14       # pi(X) and S1, S2, S3 mod 10^18 at X
./a330308 direct 1e9      # single-threaded reference
./a330308 bench           # kernel speed and scan rate at 1e15
```

Throughput on jeff-model2 (22 vCPU Sapphire Rapids) at 10¹⁵: 1.02·10¹⁰ numbers/s
with all four sums (10¹⁵ from 0 in ~27 h), 1.76·10¹⁰ without q^q (~16 h).

## Validation

* `selftest` (passed on jeff-model2 and the M1 Pro): CRT, Montgomery, Faulhaber sums,
  both q^q kernels against the full-exponent reference on 256 primes from 2 to
  1.8·10¹⁹; the reference path reproduces every OEIS term below 2.5·10⁹
  (A174106 a(1..8), A174862 a(1..8), A330308 a(1..7), A330309 a(1..9)); the scan with
  two chunk sizes matches it in prime count, all four sums at 2.5·10⁹, all records, and
  all 48,514 primes with v ≥ 4; a resumed scan matches; Lucy matches π and the sums
  at 2.5·10⁹, confirms 10⁸ | S₂(2389799983), 10¹⁰ | S₁(87424229843),
  10¹¹ | S₃(549120448879), and π(10¹²) = 37607912018.
* Sums of primes up to 10⁸ and 10⁹ (279209790387276, 24739512092254535) agree with
  the known values (A046731).

## Results

All seven new terms below are in the OEIS (A174106 #9, A330308 #24 and A330309 #27, approved
Oct 21 2026). The higher bounds from the final runs (Oct 23-26) are drafted in `submission.md`.

**New term (Oct 15 2026): A330309 a(12) = 1936133384597**, the same prime as a(11):

    2^2 + 3^3 + 5^5 + ... + 1936133384597^1936133384597 ≡ 5145·10¹²  (mod 10¹⁶)

so the sum is divisible by 10¹² but not 10¹³. Found 7 minutes into the exhaustive scan
from 0 on jeff-model2 (IFMA kernel); confirmed by an independent rescan from 0 with the
scalar q^q kernel and different chunking (41.7 min, `verify_a330309_12_scalar.txt`),
whose prime count (71045757725) and S₁, S₂, S₃ at that prime also agree with both
Lucy–Hedgehog implementations.

**New term (Oct 15 2026): A330309 a(13) = 27296327887957**:

    2^2 + 3^3 + ... + 27296327887957^27296327887957 ≡ 763·10¹³  (mod 10¹⁶)

found 70 minutes into the same scan; confirmed by a scalar-kernel rescan from 0 on jeff-model3
(`verify_a330309_13_scalar.txt`).

**New terms (Oct 16 2026), from the Lucy-seeded scans of the sums of p, p², p³:**

| sequence | n | a(n) | sum mod 10¹⁸ |
|---|---|---|---|
| A174106 | 13 | **357417613153241** | 84129·10¹³ |
| A174106 | 14 | **541781239601461** | 6159·10¹⁴ |
| A330308 | 13 | **578822460095963** | 37272·10¹³ |
| A330308 | 14 | **4380944497538659** | 5275·10¹⁴ |
| A330309 | 14 | **4466753957477359** | 78·10¹⁴ (mod 10¹⁶) |

Each residue was confirmed at the prime by `lucy` (and, for the first three, by the numpy
`verify_lucy.py`; neither sieves the range), and every prime below each term was scanned
([0, 10¹⁴] jeff-model2, [10¹⁴, 6·10¹⁴] and [3·10¹⁵, 6·10¹⁵] jeff-model3, [6·10¹⁴, 3·10¹⁵]
jeff-model1; model3's sums at 6·10¹⁴ equal `lucy 6e14`). jeff-model2's sequential scan from
0 re-found a(13), a(14) of A174106 and a(13) of A330308 with the same residues.
The same scans independently re-found A174862 a(13) = a(14) = 372023681252023, and on Oct 21 2026
jeff-model1's range [2·10¹⁶, 4·10¹⁶] re-found A174862 a(15) = 31808252495639657 (sum of squares
≡ 597·10¹⁵ mod 10¹⁸, v = 15 exactly), agreeing with the earlier GPU search. The
complete list of primes with v ≥ 13 in [2.9·10¹⁴, 6·10¹⁴] is in `submission.md`.
A330309 a(12) was also confirmed by the single-threaded `direct` path (8.7 h). A330309 a(14)
was found by the sequential scan (model2 from 0, continued on model3) and confirmed by an
independent recomputation of the sum up to it in three `totals` pieces on the three machines
(one with the scalar p^p code on the AMD box), whose combined value, prime count and sums of
p, p², p³ agree with the scan and with `lucy` (Oct 20 2026).

**Exhaustive scan of [0, 10¹⁴]** (jeff-model2, 3.0 h, Oct 15 2026, `scan_0_1e14.txt`):
3204941750802 primes (= π(10¹⁴)), and the sums of p, p², p³ at 10¹⁴ agree digit
for digit with `lucy 1e14` (mod 10¹⁸: 710736940541561021, 967892555485354493,
787234114404747147). It re-finds every OEIS term below 10¹⁴ — A174106 a(1..12),
A174862 a(1..12), A330308 a(1..12), A330309 a(1..11) — and gives

* A174106 a(13) > 10¹⁴, A330308 a(13) > 10¹⁴ (independent of Buhrow's 2010 search),
  A174862 a(13) > 10¹⁴ (known: a(13) = 372023681252023),
* A330309 a(12) = 1936133384597, a(13) = 27296327887957, **a(14) > 10¹⁴**.

**Final status (Oct 26 2026; all runs finished, nothing is running):**

| machine | job | range | result |
|---|---|---|---|
| jeff-model3 (44 vCPU SPR) | all four sums, sequential from 0 (`run_verify3.sh`) | → 10¹⁶ | done Oct 23 08:03 UTC: A330309 a(15) > 10¹⁶; π(10¹⁶) and the sums of p, p², p³ at 10¹⁶ equal `lucy 1e16` |
| jeff-model1 (96 vCPU EPYC 7B13) | p, p², p³, Lucy-seeded (`run_verify1.sh`) | [2·10¹⁶, 4·10¹⁶] | done Oct 23 19:12 UTC: no v ≥ 15 for the sum of p or of p³; prime count at 4·10¹⁶ = the known π(4·10¹⁶) = 1075292778753150 |
| jeff-model2 (22 vCPU SPR) | p, p², p³, Lucy-seeded (`run_verify2.sh`) | [10¹⁶, 2·10¹⁶] | done Oct 26 02:17 UTC: no v ≥ 15 for any of the three sums; prime count at 2·10¹⁶ = the known π(2·10¹⁶) = 547863431950008 = π from model1's Lucy seed there |

The q^q sum can only be scanned sequentially (there is no shortcut to its value at an
arbitrary point), so it ran on the fastest machine with AVX-512 IFMA; the sums of p, p², p³
can start anywhere from `lucy`, so they were split into ranges that together cover
[0, 4·10¹⁶] with no gaps (the prime counts agree at every join). Final bounds:

* A174106 a(15) > 4·10¹⁶ and A330308 a(15) > 4·10¹⁶ (each was about two-thirds likely below
  4·10¹⁶ by the uniform model).
* A174862 a(16) > 4·10¹⁶ (the entry has a(16) > 3.3·10¹⁶): below 4·10¹⁶ the only primes whose
  sum of squares is divisible by 10¹⁵ are a(15) = 31808252495639657 and 37082750333343521.
  a(16) itself (expected near 4·10¹⁷) is out of reach.
* A330309 a(15) > 10¹⁶.

To go on later, copy a saved checkpoint to a machine and resume it with `-S`:

* A330309: `results/jeff-model3/a330308_all4_1e16.state`, all four sums at 10¹⁶:
  `./a330308 scan 4e16 -S a330308_all4_1e16.state -i 300`. Given a(15) > 10¹⁶, the uniform
  model puts its median near 3.6·10¹⁶, about 15 days of jeff-model3.
* A174106, A330308: `results/jeff-model1/s123_4e16.state`, the sums of p, p², p³ at 4·10¹⁶:
  `./a330308 scan 1e17 -P 0 -S s123_4e16.state -r 13 -i 300` (or more ranges in parallel with
  `-L`). Given a(15) > 4·10¹⁶, each median is near 6.7·10¹⁶, about 3.5 days of all three machines.
