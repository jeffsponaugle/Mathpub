# a248757

Search tools for [OEIS A248757](https://oeis.org/A248757): indices n such that
the pentanacci number P(n) ([A001591](https://oeis.org/A001591):
P(0..3) = 0, P(4) = 1, P(n) = P(n−1) + … + P(n−5)) is prime.
[A105756](https://oeis.org/A105756) is the same list minus 3.

```
6, 10, 11, 28, 149, 172, 185, 754, 815, 1510, 1594, 3160, 3755,
10654, 12743, 71807, 155957, 642083        (a(19) > 7*10^5, S. Manor 2026)
```

**Result (search stopped 2026-11-09, no new term): a(19) > 2139831.**
Every sieve survivor in [7·10^5, 2,139,831] failed a base-3 Fermat test
(21,205 tests; 546 more above the bound reach 2,224,054). The OEIS edit is
drafted in `submission.md`, and the raw logs from the three VMs are in
`results/`.

P(n) has 0.975225·n bits (0.293572·n digits), so every candidate past
7·10^5 is a 200,000+ digit number that needs a full Fermat test.

## Tools

| file | what | runs on |
|---|---|---|
| `a248757.c` | sieve (SIMD, pthreads, primesieve) + GMP Fermat tests + selftest | macOS / Linux, ARM or x86 |
| `gwprp.c` | Fermat tests with gwnum (Prime95's FFT library), one test per core | x86-64 Linux |
| `fftlen.c` | the FFT length `gwprp` will use for P(n) on this CPU, without running a test (for planning) | x86-64 Linux |

### Build

```
make                                   # a248757 (Homebrew or Linux PREFIX=/usr)
make gwprp GWDIR=~/src/p95dl/src/gwnum # needs gwnum built with `make -f make64`
make fftlen GWDIR=~/src/p95dl/src/gwnum
```

gwnum comes from the Prime95 30.19b21 source
(`p95v3019b21.source.zip`, linked from mersenne.org, SHA-256
`bdc843a547a6f91dc67004a3efbcd99858af7db075ecd77b7188b23e5ac2ce2a`):
unzip it, `cd gwnum && make -f make64` (needs gcc and g++). Built this
way on Debian 13 / gcc 14.2 (model1, model3) and Debian 12 / gcc 12.2
(model2, which has no `unzip`: `python3 -m zipfile -e … src`).

### Usage

```
./a248757 -T                                   # selftest (~40 s)
./a248757 -S -s 700000 -e 1400000 -B 1e10 -c r1.ckpt -o r1.txt
                                               # sieve; resumable; rerun with a
                                               # larger -B to sieve deeper
./a248757 -P r1.txt -c prp.ckpt                # GMP tests (slow, portable)
./gwprp -f r1.txt -t 48 -a -c gw.ckpt -l gw.log   # gwnum tests, 48 pinned workers
./gwprp -n 642083                              # one test, prints RES64 and timing
./a248757 -n 50032 -v                          # GMP RES64 of the same test
```

Unattended runs: `run_search.sh` (one machine) or `run_split.sh ME W1 W2`
(two machines). The two-machine driver alternates n-blocks of width W1 and
W2 between the machines, sized by throughput, so both reach a given n at
about the same time. By default each machine sieves only its own blocks
of the later ranges, so the two never need to exchange files. If
`runs/r2_all.txt` or `runs/r3_all.txt` exists and its header covers
exactly that range, the driver takes its share from that file instead.
That way the faster sieve machine can sieve a whole range once for both,
and the file is then copied to the other machine. A hit on one machine
is a(19) only once the other machines' frontiers have passed it.
Writing that n to `runs/stop_at` on the others stops them from
starting higher work. To change W1:W2, kill the driver on both machines by
PID (leave `gwprp` running) and start each again with the new widths. A
restarted driver waits for the `gwprp` it finds running on its list
instead of starting a second one. Each range's list is built once (r1
at the start, r2/r3 when their sieve starts), so new widths apply only to
ranges neither machine has started sieving. A list that already exists
(non-empty) is used as it is. So a split computed elsewhere, such as the
three-machine split of r3 below, can be dropped in as `runs/r3_m<ME>.txt`
before a driver reaches r3, with no restart. A list that holds only a
`#` header means "no share": jeff-model2 runs the same script as
machine 3 with header-only r1/r2 lists.

`gwprp` prints `HIT: n` on stdout only after every smaller candidate has
finished, so the first hit is the next term. Each finished test is logged
as `n result RES64 seconds fftlen maxerr`. The checkpoint (`frontier F` plus
`hit n` lines) lets a killed run restart where it left off.

## How it works

**Sieve.** Since x^5 ≡ x^4 + x^3 + x^2 + x + 1 (mod f), with
f = x^5 − x^4 − x^3 − x^2 − x − 1, P(n) is the coefficient of x^4 in
x^n mod f (Fiduccia). For each prime q this gives P(N1), …, P(N1+5) mod q
in O(log N1) polynomial squarings. The sieve then walks the range with
P(n) = 2P(n−1) − P(n−6), which is one subtraction, one addition and two
conditional corrections per step, with no multiplications. SIMD lanes
hold 8 (AVX2) or 4 (NEON) primes, and 2–4 lane groups are interleaved to
hide the serial dependency. Lanes are 32-bit for q < 2^31 and 64-bit up to
2^61. The q = 2 case is in closed form: P(n) ≡ P(n−6) (mod 2), so P(n) is
odd iff n ≡ 4, 5 (mod 6). There is no shortcut through periodicity,
because the period of P mod q is the order of the companion matrix (up
to ~q^5).

**PRP.** Base-3 Fermat test with left-to-right binary powering. In gwnum,
the ×3 for set exponent bits is folded into the squaring (`GWMUL_MULBYCONST`).
For a general odd modulus, gwnum 30.19 uses Montgomery reduction with a
cyclic/negacyclic FFT pair ("2x48K" at n = 10^6), or Barrett when N
shares a factor with 2^k − 1 (sieved candidates never do). The FFT
length depends only on the bit length of N·400000009 (gwnum multiplies
in that prime to break up bad bit patterns) and on the CPU. `fftlen`
repeats gwnum's choice (see Performance). Roundoff is checked on every squaring, and
the test restarts on a larger FFT if it ever exceeds 0.45. The final
residue is reduced mod N with GMP, and its low 64 bits (RES64) are
logged. A probable prime is re-tested in base 5 on a larger FFT before it
is reported.

## Validation

- `a248757 -T`: Fiduccia vs the plain recurrence (n < 400), modular windows
  vs exact values for 14 primes up to 2^61, SIMD kernels vs scalar
  reference (bit-identical marks across the 2^30, 2^31 and 2^32
  boundaries), the 11 known terms with n ≥ 1000 survive sieving to 10^8, the full
  pipeline reproduces a(1)..a(15) from scratch, and P(71807) passes /
  P(71806) fails the GMP Fermat test. It passes on M1 (NEON) and on
  EPYC 7B13 (AVX2).
- `gwprp` against GMP (`a248757 -n n -v`): RES64 identical for 16
  composites, 8 on the Barrett path (n = 30001 … 155956) and 8 sieve
  survivors on the Montgomery path (n = 50032 … 150310). P(12743),
  P(71807) and P(155957) are PRP, and so is P(642083) = a(18) in bases 3
  and 5 (on two different FFT lengths), confirming Shay Manor's term.

## Performance (jeff-model1: 2× EPYC 7B13, 48 cores / 96 threads, AVX2)

| step | rate |
|---|---|
| sieve, q < 2^31 (32-bit lanes) | 4.0·10^11 lane-steps/s (96 threads) |
| sieve, q > 2^31 (64-bit lanes) | 1.5·10^11 lane-steps/s |
| gwnum test, n = 7·10^5 (682,653 bits) | 322 s per core alone (FFT 2x36K); 475 s with all 48 cores busy |
| gwnum test, n = 10^6 (975,228 bits) | 591 s per core (FFT 2x48K) |
| GMP test, n = 7·10^5 / 10^6 | 78 / 143 min per core (14.5× slower) |
| 48 vs 96 workers (SMT) | 48 tests/475 s vs 96 tests/983 s: SMT loses 3%, so use 48 |
| sieve on the 48 SMT siblings next to 48 gwnum tests | sieve at 47% of its 96-thread rate, tests at 53% of normal speed: no net gain, so pause the tests instead |

jeff-model3 (Xeon Platinum 8481C, 22 cores / 44 threads, AVX-512): gwnum
test 265 s at n = 7·10^5 (FFT 2x40K) and 468 s at n = 10^6 (FFT 2x48K),
alone on the machine, 1.2–1.26× model1's per-core speed. Both machines give identical
RES64 for P(700000) (6a226969aa2cf0b8) and P(1000007) (fa7083a074e70105),
which cross-checks the FMA3 and AVX-512 code paths at full size.
jeff-model2 (same Xeon, 11 cores / 22 threads, Debian 12) gives the same
two RES64s in 266.9 s and 460.5 s alone, so it matches model3 core for core.
model3's sieve is 4.3× slower than model1's: 3.5·10^10 lane-steps/s
with 44 threads for q > 2^31 (64-bit lanes). Its r2 share took 5 h,
against 70 min for the same width on model1.

With every core busy, model1's cost per FFT word rose with FFT length
up to 60K and then levelled off. On model3 it rises slowly. Figures are
µs per n per 1K FFT words. They leave out the end of each list, where
fewer tests run at once:

| FFT | model1 (48 workers) | model3 (22 workers) | model1 : model3 throughput at equal FFT |
|---|---|---|---|
| 40K | 16.20 | 9.45 | 1.27 |
| 48K | 16.72 | 9.49 | 1.24 |
| 50K / 56K | 17.61 | 9.76 | — |
| 60K | 18.38 | 10.06 | 1.19 |
| 64K | 18.19 | 9.78 | 1.17 |
| 72K | 18.23 (r1); r2: 17.55–17.60 (Nov 6 after 08:32), 18.9–19.3 (first 96 tests) | 10.07 (r1), 10.11 (r2) | 1.18–1.25 |
| 80K | 17.84–17.93; about 19.5 Nov 6 16:00–~21:00 UTC, 17.97 after | 9.90 | 1.21 (1.11 while slow) |
| 84K | — | 10.39 | — |
| 96K | 18.42 (r2) | 9.96 (model2: 9.85) | 1.18 |
| 120K | 20.49 (r3; 20.2–20.7 per round of 48, creeping up) | 10.81 (model2: 10.43) | 1.15 |

Single tests scatter by about ±2% on model1 and ±0.2% on model3 (80K).
From 60K to 96K the cost per word is flat on both machines. At 120K it
jumps on all three: model1 +11%, model3 +8.5% and model2 +6%, presumably
because the tests' working sets stop fitting in cache. The jump is
biggest on model1, which has the least L3 per core. Larger FFTs may cost
more again, so projections allow 0–15% (model1) and 0–8% (Intel) more
above 120K. Projections use T = c·n·(FFT words)/1024 µs. Until Nov 7 they took the
FFT length proportional to n, T = c·10^-6·1.42·10^6·72·(n/1.42·10^6)^2
seconds (β = 0 in the old notation; the β = 0.25 / 0.16 trend fitted
from the first 72K data did not continue). Since then they use the real
FFT lengths from `fftlen` (table below). The remaining uncertainty is model1's
speed as a VM: with only `gwprp` running it drifts by up to about 10%
for hours at a time (the first 96 r2 tests ran 8% slow, and it was
about 9% slow again from Nov 6 16:00 UTC), presumably because of other
load on its host. model3 has not drifted. Multi-threaded tests (fewer
FFTs in flight) might help model1, but this is untested.

FFT lengths `gwprp` uses, from `fftlen`. They agree with 17,462 of the
17,468 logged tests; the other 6 are early benchmark runs near 7·10^5.

| FFT | n on model2/model3 (AVX-512) | n on model1 (FMA3) |
|---|---|---|
| 72K | 1,400,000 – 1,511,864 | same |
| 80K | 1,511,865 – 1,679,866 | same |
| 84K | 1,679,867 – 1,763,867 | — |
| 96K | 1,763,868 – 2,015,870 | 1,679,867 – 2,015,870 |
| 120K | 2,015,871 – 2,393,875 | same |
| 128K | 2,393,876 – 2,553,477 | same |
| 144K | 2,553,478 – 2,872,681 | same |
| 160K | — | 2,872,682 – 3,191,886 |
| 192K | 2,872,682 – 3,830,294 | 3,191,887 – 3,830,294 |
| 200K | 3,830,295 – 3,989,896 | same |
| 240K | 3,989,897 – 4,787,907 | same |
| next | 280K from 4,787,908 | 256K from 4,787,908 |

Up to 96K, gwnum puts up to 20 bits of N in each FFT word. From 120K on
it puts only 19, and the available lengths are further apart. So r3 costs
about 9% more on the Intel machines and 5% more on model1 than with the
FFT length proportional to n. The stretch [2,872,682, 3·10^6) costs 29%
more on the Intel machines, which jump from 144K straight to 192K there.
Relative to r3, [3·10^6, 4·10^6) still costs 1.94× and [4·10^6, 5·10^6) 3.2×.

Sieving [n1, n2) costs (n2 − n1) lane-steps per prime. A sieve prime q is
worth its cost while q < d·T·R, where d is the survivor density, T the test
time and R the per-core sieve rate. That puts the optimum around
10^10 for n ≈ 10^6 and 10^11 for n ≈ 3·10^6.

## Expected yield

The sieve prints Σ e^γ·ln(B)/ln P(n) over the survivors (Mertens
heuristic). For pentanacci numbers it predicts about 0.93 primes per
e-fold of n. The 17 known terms with n ≥ 10 fit this within Poisson noise.

| range | expected primes | P(at least one) |
|---|---|---|
| 7·10^5 – 10^6 | 0.33 | 28% |
| 7·10^5 – 1.4·10^6 | 0.65 | 48% |
| 7·10^5 – 2·10^6 | 0.97 | 62% |
| 7·10^5 – 3·10^6 | 1.35 | 74% |

The search stopped on Nov 9 at 21:46 UTC with no hit up to 2,139,831,
nor in the parts of r3 tested above it. Everything tested since a(18)
carried about 1.14 expected primes (a 68% chance), so the hunt was
unlucky. The untested r3 candidates carry about 0.13 expected primes
below 2.5·10^6 and 0.29 below 3·10^6. That gives P(a(19) < 2.5·10^6) ≈
12% and P(< 3·10^6) ≈ 25%, about 43% by 4·10^6 and 53% by 5·10^6.
These were 24%, 35%, 51% and 60% on Nov 7, and 34%, 44%, 57% and 65%
on Nov 6; each batch of composites lowered them. Each further
stretch costs much more, since the test time grows like n^2 (in steps,
see Performance): [3·10^6, 4·10^6) would take 1.94 times as long as r3
(about 3 weeks on all three machines at the 120K costs), and
[4·10^6, 5·10^6) about 3.2 times as long (about 5 weeks).

## Search log

- 2026-11-03: tools written and validated; [7·10^5, 1.4·10^6) sieved
  to 10^10 on jeff-model1 (10,824 survivors, 0.65 expected primes); gwnum
  tests started from n = 700000.
- 2026-11-04 01:27 UTC: split across two machines with
  `run_split.sh ME 30000 22000` (blocks sized by measured loaded
  throughput: model1 0.109 tests/s with 48 workers, model3 0.080 tests/s
  with 22). Shares of [7·10^5, 1.4·10^6): model1 6,437 and model3 4,387
  candidates. Estimated finish of that range is about 1.4 days, reaching 2·10^6 is about 4
  days, and reaching 3·10^6 about 12.5 days.
- 2026-11-04 06:35 UTC: no hits. Every candidate below 877,421 is
  composite (frontiers: model1 877,421, model3 903,670), about 3,050 of
  the 10,824 r1 candidates are done, and roundoff stays at or below 0.16.
  Test time per n grows with the FFT length (model1 648 → 800 µs from
  40K to 48K, model3 378 → 452 µs), so the total grows like n^2 and the
  estimates above were optimistic. Revised: r1 done around Nov 5
  14:00–16:00 UTC (model3's share about 5 h earlier), 2·10^6 around
  Nov 8–9, 3·10^6 around Nov 19–20. At the same FFT length, the loaded
  throughput ratio is 1.23–1.27, not 1.36, so model3 is gradually
  getting ahead of model1.
- 2026-11-04 15:07 UTC: rebalanced. Both drivers were restarted with
  `run_split.sh ME 23100 22000`; the running r1 `gwprp` processes
  were kept, and the r1 lists keep the 30000/22000 split. A first
  restart at 15:03 used 26400/22000, which was lowered after the 56K/60K
  figures above came in. Frontiers were 1,076,147 (model1) and
  1,108,060 (model3), with no hits. Projection from the power-law fit:
  r1 done on model3 ~Nov 5 09:30 UTC and on model1 ~15:40 UTC; 2·10^6
  ~Nov 8 23:00 UTC on both; 3·10^6 ~Nov 21–22 (model3 about 13 h ahead,
  so recheck the r3 widths with r2 data before r3 sieving starts, ~Nov 8).
  The old 30000/22000 split would have reached 3·10^6 about 2 days later.
- 2026-11-05 17:35 UTC: r1 is finished with no hits (model3 at 09:15
  and model1 at 15:23 UTC, each within 17 min of the projection). Every
  candidate below 1,415,285 is composite. Sieving the r2 shares to
  5·10^10 took 70 min on model1 and 5 h 04 min on model3. The r2 lists
  hold 4,253 (model1) and 4,258 (model3) candidates. The two shares are
  almost equal in width (300,300 and 299,700), because [1.4·10^6, 2·10^6)
  spans only 13.3 block periods. r2 tests have run since 16:34 (model1)
  and 14:20 UTC (model3). The 72K data showed that the Nov 4 power-law
  fits were too pessimistic for model1 (see Performance). Projection with
  the new model: r2 done on model1 Nov 8 13:00–17:40 UTC and on model3
  Nov 8 22:40 – Nov 9 01:30, so a(19) > 2·10^6 about Nov 9 01:00 UTC.
  With the 23100/22000 split, model3 would finish r3 1–2 days after
  model1 (3·10^6 on Nov 21–22). Refitted widths (W1 = 25,000–29,600 for
  W2 = 22,000) give Nov 20–21. The widths must be reset before model1
  starts sieving r3 (Nov 8, 12:45 UTC at the earliest).
- 2026-11-05 18:00 UTC (Jeff approved): model1 is sieving all of
  [2·10^6, 3·10^6) to 2·10^11 in one piece, into `runs/r3_all.txt`. The
  sieve started at 17:52 UTC at nice 19 with 48 threads, which landed on
  the 48 SMT siblings that `gwprp` leaves idle (CPUs 48–95). On 32-bit
  lanes it runs at 1.7·10^11 lane-steps/s, about 42% of the whole
  machine's rate, so it should take about 35 h. When it is done, the file
  goes to model3, which then skips its own ~16 h r3 sieve. Both drivers
  were restarted at 17:56/17:58 UTC with the new `run_split.sh` (which
  takes its share from `runs/<tag>_all.txt`) and widths 25500/22000. That
  is the central estimate for this plan, to be refined with r2 data before
  model1 starts r3. Both drivers adopted their running r2 `gwprp`.
- 2026-11-05 19:15 UTC: the sieve on the SMT siblings slowed the tests
  much more than expected, so model1's tests are paused while the sieve
  has the whole machine. Under the sieve, model1's tests ran at about 53%
  of normal speed: the first test that started under it was on course
  for 3,670 s instead of 1,935 s, and the 48 tests already in flight took
  50% longer overall. The sieve itself got 6.6·10^4 primes/s, 47% of the
  1.4–1.5·10^5 it gets on all 96 threads. Either way model1 loses about
  15 h of testing, but the pause finishes the sieve 17 h sooner and keeps
  model1's r2 timings clean for the width fit. Model1's `gwprp` was
  stopped (SIGSTOP) after 144 tests, and the sieve was restarted from its
  checkpoint (q < 8.49·10^9) with 96 threads. The wrapper
  `runs/r3_all.sh` resumes `gwprp` (SIGCONT) when the sieve exits,
  expected about Nov 6 10:00 UTC. Leave model1's r2 list positions
  96–191 out of cost fits, because they ran slowed or paused.
  `runs/r3_all.txt` must reach model3 before model3 finishes r2;
  otherwise model3 sieves its own share to 10^11 (about 15 h). New
  projection (β model, pause included): r2 done on model3 Nov 8 22:55 –
  Nov 9 01:30 UTC and on model1 Nov 9 06:00–09:40, so a(19) > 2·10^6
  then. With 25500/22000, 3·10^6 lands on Nov 19 21:30 – Nov 21 17:40;
  W1 = 24,100–24,600 would gain 3–11 h. Set the final widths from r2
  data before model3 finishes r2.
- 2026-11-06 08:45 UTC: the r3 sieve finished at 08:32 UTC: 7.62·10^9
  primes in 13.3 h at 1.59·10^11 lane-steps/s on 96 threads. It left
  13,391 candidates in [2·10^6, 3·10^6), against 13,430 predicted by the
  density formula, with 0.372 expected primes. The list (md5 9b7c4d95…)
  passed the checks (header, count, range, n ≡ 4, 5 mod 6) and was copied
  to model3 at 08:41 UTC. Model1's `gwprp` resumed automatically at 08:32;
  the 48 tests that were paused mid-run logged about 51,000 s each. No
  hits: every candidate below 1,435,540 is composite (model3's frontier
  is 1,580,213). With 25500/22000 the r3 shares are 7,202 (model1) and
  6,189 (model3) candidates. The share jumps around as W1 changes,
  because [2·10^6, 3·10^6) spans only about 21 block periods. Model3's
  cost per FFT word fell from 10.14 at 72K to 9.91 at 80K. Model1 has no
  clean data above 72K yet, and the best W1 depends on it: about
  24,200–25,300 if model1's cost per word stays flat, and about 22,200 if
  it grows like n^0.25. The best compromise now gains only about 2 h in
  expectation, so the widths stay at 25500/22000 until model1's r2 data
  reaches 80K–96K FFTs. Refit around Nov 8 14:00 UTC, before model3
  finishes r2 (projected Nov 8 21:00 – Nov 9 00:30 UTC). Projection with
  the current widths: a(19) > 2·10^6 early on Nov 9 (about 02:30–07:45
  UTC), and 3·10^6 between Nov 19 13:00 and Nov 21 13:30.
- 2026-11-06 17:20 UTC: no hits. Every candidate below 1,531,720 is
  composite (frontiers: model1 1,531,720, model3 1,639,732), with 911 of
  4,253 (model1) and 1,841 of 4,258 (model3) r2 tests done. Model1's
  clean r2 data (after the 08:32 resume) gives 17.55–17.60 µs per n per
  1K words at 72K and 17.9 at 80K: flat, like model3 (10.11 → 9.90). The
  18.93 used so far came from the first 96 r2 tests, which ran 8% slow.
  Since about 16:00 UTC model1 has been about 9% slow again (19.5),
  with nothing else running on it. Projection with β = 0, model3 9.90 and
  model1 17.6–19.5: model3 finishes r2 Nov 8 about 20:30 UTC, model1
  Nov 8 23:30 – Nov 9 05:30, so a(19) > 2·10^6 then. With 25500/22000,
  3·10^6 comes Nov 19 05:20 – Nov 20 02:45 UTC. The best W1 is
  22,700–26,100 depending on model1's speed; keeping 25,500 costs at most
  10 h at 3·10^6 (if model1 stays slow for two weeks), and the
  minimax-regret choice (24,400) would cut that worst case by only 2 h.
  So the widths stay at 25500/22000 for the rest of the search, and the
  Nov 8 refit is cancelled. The r3 step was dry-run on both machines (the
  driver's own functions, in a scratch directory, on each machine's
  `runs/r3_all.txt`): it takes 7,202 (model1) and 6,189 (model3)
  candidates, identical (md5) to an independent computation, so each
  machine moves on to r3 by itself. Remote access note: ssh to the GCP
  VMs runs through a `gcloud` IAP tunnel, which stops working 16 h after
  the last `gcloud auth login` ("Reauthentication failed. cannot prompt
  during non-interactive execution"). That happened Nov 6 09:47–17:10
  UTC. The runs are unaffected, but nobody can check on them until the
  next login. OEIS A248757 is unchanged since Oct 31 (a(19) > 7·10^5,
  Shay Manor).
- 2026-11-06 22:40 UTC (Jeff offered jeff-model2): model2 joined as
  machine 3 with 11 workers. gwnum and `gwprp` were built there from the
  same source zip (SHA-256 checked), and both reference RES64s matched.
  Status at 22:20 UTC: no hits; every candidate below 1,578,629 is
  composite (frontiers: model1 1,578,629, model3 1,683,995), with 1,295 of
  4,253 and 2,133 of 4,258 r2 tests done. Model1 is back to 17.97 at 80K.
  Model3 costs 10.39 at 84K, 5% more than at 80K. Plan: model2 starts on
  r3 at once, while model1 and model3 still have about two days of r2
  left. It first takes all of [2·10^6, 2,060,000), done around Nov 8
  17:00–22:00, before r2 ends. Then all three share [2,060,000, 3·10^6) in
  blocks of 25000 (model1) / 22000 (model3) / 11000 (model2), with period
  58000 from 2,060,000. That puts the joint frontier at 2,060,000 as soon
  as r2 is done; a later hit is usually settled within a day. X, W1 and W3 were
  picked by an exact worker-pool simulation of 90 plans under 24 speed
  scenarios (model1 17.6–19.5, model3 9.9–10.4, model2 0.97–1.03 × model3).
  The chosen plan is within 0.1 h of the best expected settle time for a
  hit in r3 and within 1 h of the best worst case at 3·10^6. The r3 lists
  were made on the Mac from `runs/r3_all.txt` and checked by a second
  implementation (disjoint, union = all 13,391): `r3_m1.txt` 5,504
  candidates (md5 202784ad…), `r3_m2.txt` 4,735 (f1c8b422…), and
  `r3_m3.txt` 3,152 (4656e32a…). They were installed at 22:28 UTC as the
  r3 lists on model1 and model3, which take them when their r2 ends; no
  process was restarted. Model2's driver
  (`run_split.sh 3 25000 22000 11`; its r1/r2 lists are header-only)
  started its r3 `gwprp` at 22:38 UTC. Projection: a(19) > 2,060,000 when
  r2 ends, Nov 9 00:00–05:00 UTC; 2.5·10^6 about Nov 12 (Nov 11 23:00 –
  Nov 12 11:00); 3·10^6 Nov 16 22:00 – Nov 17 18:00, against Nov 19
  05:00 – Nov 20 02:30 without model2. Model2's first 11 tests
  (n ≈ 2.0·10^6, FFT 96K, all 11 workers busy) took 1,889–1,907 s each:
  9.88 µs per n per 1K words, as planned. Max roundoff was 0.17–0.20.
- 2026-11-07 23:30 UTC: no hits. Every candidate below 1,796,740 is
  composite (frontiers: model1 1,796,740, model3 1,865,873; model2
  2,033,650 in its own share). Done so far: 2,833 of 4,253 (model1) and
  3,330 of 4,258 (model3) r2 tests, and 438 of 3,152 r3 tests on model2.
  Max roundoff in any log is 0.235. Model2 moved from 96K to 120K FFTs at
  n = 2,015,871, and its tests now take about 2,550 s (10.43 µs per n per
  1K words). The reason: above 96K, gwnum allows 19 bits per word
  instead of 20, and its FFT lengths are further apart (Performance).
  `fftlen.c` repeats gwnum's choice without running a test, and it
  matches every logged test except 6 early benchmarks. With the real FFT
  lengths, r3 costs about 9% more than the FFT ∝ n model assumed.
  New projection over 18 scenarios (above 96K: model1 18.4–19.5, Intel
  machines 10.2–10.8):
  - model3 finishes r2 about Nov 8 21:20 UTC and model1 about Nov 9
    03:00, so a(19) > 2,060,000 from then on;
  - 2.5·10^6 Nov 12 09:00–14:00;
  - 3·10^6 Nov 17 23:00 – Nov 18 10:30 (was Nov 16 22:00 – Nov 17 18:00).

  Model1 would finish its r3 share 7–8 h before the other two. Moving
  work to it would gain at most about 4 h and would need a restart of
  model2's `gwprp`, so the split stays. OEIS A248757 is unchanged since
  Oct 31 (rev. 23). Jeff logged in to gcloud at 23:25 UTC, so ssh works
  until about Nov 8 15:25 UTC.
- 2026-11-09 16:35 UTC: no hits. r2 is complete on both machines (all
  4,253 + 4,258 composite), and the hand-over to r3 worked as planned.
  Model3's driver started its r3 `gwprp` on the pre-placed
  `r3_m2.txt` (4,735 candidates) at Nov 8 21:05 UTC, and model1's
  started on `r3_m1.txt` (5,504) at Nov 9 03:29. In each case a
  0-test resume of r2 ran first. r3 done so far: 425 (model1), 550 (model3)
  and 1,060 (model2) tests, 2,035 of 13,391 in all. Every candidate below
  2,127,238 is composite (checked against the union of all logs), so
  a(19) > 2,127,237. r3 roundoff is at most 0.015 at 120K.
  At 120K the cost per FFT word is 20.49 on model1 (18.42 at 96K), 10.81
  on model3 and 10.43 on model2 (Performance), so model1 is now the
  slowest machine in the split. New projection, 36 scenarios (model1
  20.3–21.0 at 120K and up to 15% more above it; Intel machines up to 8%
  more above 120K):
  - 2.5·10^6 Nov 12 17:30 – 23:50;
  - 3·10^6 Nov 18 11:30 – Nov 19 20:20 (median Nov 19 03:40).
    Model2 finishes its list around Nov 18 12:00 and model3 around 17:00,
    so model1 (median Nov 19 03:40) sets the date.

  Giving model2 and model3 the top of model1's list after their own
  lists would need no restarts (model1 would just stop once its frontier
  passes the split point). But it gains only about 2 h in the median (at
  best about 6 h) and 10 h in the worst case, because the Intel machines
  use 192K FFTs where model1 uses 160K. So the split stays. The odds
  dropped again with 2,000 more composites (Expected yield): P(a(19) <
  3·10^6) ≈ 26%. OEIS A248757 is unchanged since Oct 31 (rev. 23). Jeff
  logged in to gcloud at 16:31 UTC, so ssh works until about Nov 10
  08:30 UTC.
- 2026-11-09 21:25 UTC: no hits. r3 done 578 (model1), 682 (model3) and
  1,131 (model2), 2,391 of 13,391 in all. Every candidate below 2,139,286
  is composite, so a(19) > 2,139,285. Model1 had another slow spell
  (about +9% for one round of 48 tests, around tests 433–528) and is back
  to about 20.2–20.7. Model3 holds at 10.80 and model2 at 10.44. The
  projection is unchanged: 3·10^6 between Nov 18 midday and Nov 20 early
  morning, median Nov 19 04:00–08:30 UTC depending on model1. P(a(19) <
  3·10^6) ≈ 25%. OEIS A248757 is still at rev. 23 (Oct 31).
- 2026-11-09 21:46 UTC: **stopped** at Jeff's request (he moved on to
  another sequence). On each VM the driver, then `gwprp`, was killed by
  PID after its command line was checked. Neither program traps signals,
  and every completed test was already in its log. Only the tests in
  flight were lost. Nothing is left running on model1, model3 or model2.
  Final state: r1 (10,824) and r2 (8,511) are complete, and r3 has 2,416
  of 13,391 tested (584 model1, 699 model3, 1,133 model2). All are
  composite and no HIT was reported. From the union of all lists and
  logs, every candidate in [700000, 2139832) is composite, so
  **a(19) > 2139831**. 21,751 distinct n were tested (21,788 tests;
  max roundoff 0.235). Each machine's `runs/` directory (lists,
  checkpoints, logs, `split.log` with a closing note) was copied to
  `results/model1`, `results/model3` and `results/model2`. The r3 lists'
  md5s match the deployed ones. The OEIS edits (new bound plus the
  editorial fixes) are drafted in `submission.md`.

Status on any machine:

    cd ~/src/math/A248757; cat runs/split.log; tail -n2 runs/gw_r*.err runs/r3_all.log; grep -h HIT runs/gw_*.out

Resuming: rerun the machine's own command from `runs/split.log`
(`nohup ./run_split.sh ME W1 W2 workers >> runs/split.log 2>&1 < /dev/null &`
with ME 1 = model1 `25500 22000 48`, ME 2 = model3 `25500 22000 22`, ME 3 =
model2 `25000 22000 11`). r1 and r2 finish at once, and r3 restarts from
`runs/gw_r3.ckpt`. Tests that had finished above a machine's checkpoint
frontier (at most one per worker) are run again. If a VM's files are gone, restore its `runs/` from
`results/`.
