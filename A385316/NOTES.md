# Sums of three prime cubes — extending A385316 / A401035

## Result (2026-11-05)

* **a(6) = 744329589323862599** (A385316) = 184279^3+670379^3+758741^3 = 201911^3+617369^3+794119^3
  = 203767^3+613049^3+796583^3 = 230303^3+561047^3+822049^3 = 327829^3+427991^3+857579^3
  = 332951^3+422209^3+858239^3. Smallest n with exactly 6 representations (search complete below 3e18).
  Next 6-way value: 809646129009707543. a(7) > 3e18; no n < 3e18 has 7 or more representations.
* Exhaustive search complete for all n < 3*10^18: 165,161,215,937,848 triples;
  exactly 2/3/4/5/6 representations: 90,578,169,701 / 60,460,786 / 51,263 / 111 / 2.
* A401035: 113 terms below 3e18 (104 new); a(79), a(84) have six representations, the rest five.
* Every r >= 5 value re-verified independently (verify.c); GPU production spot-checked against the CPU
  engine (12 random windows in [5.6e17, 3e18), all exact).
* Draft OEIS edits / new entries: `submission.md` (regenerate with `python3 make_submission.py --fetch`).

r(n) = #{p <= q <= r prime : p^3 + q^3 + r^3 = n}  (primes may repeat).

* A385316: smallest n with r(n) = k exactly: 24, 185527, 8627527, 999979163, 10588881419, ?
* A401035: n with r(n) >= 5.
* Companion lists proposed by Morfis Sallis (not in OEIS as of 2026-11-05): r(n) >= 2, >= 3, >= 4.
* Erdős Problem #979 (limsup r(n) = infinity).

## Published search bounds (2026-11-05)

| entry | bound in entry |
|---|---|
| A385316 | "a(6) > 3.166*10^14, if it exists" (Morfis Sallis, Oct 16 2026) |
| A401035 | data = all 9 terms < 3.166*10^14 (exhaustive search, independently confirmed by Alper Ferudun: 39,151,313,376 triples below 3.166e14) |
| A374270/1/2, A349764 (n distinct n-th powers of primes in exactly k ways) | no explicit bounds stated; keyword "more" |

## Code

| file | what |
|---|---|
| `ref.c` | brute force (enumerate + qsort); ground truth for N <= ~1e12 |
| `p3s.c` | v1 windowed engine (per-window search of run starts) |
| `p3s2.c` | v2: pair state carried across consecutive windows |
| `p3s3.c` | **v3 (production)**: v2 + NEON 8-wide branch-free runs, staged scatter, 2^9 level-1 buckets with spill, in-cache level-2 split, two-bitmap duplicate filter |
| `gpu/p3g.m`, `gpu/p3g.metal` | **Metal GPU version** (same output format as p3s3) |
| `gpu/p3gt.m`, `gpu/p3gt.metal` | GPU version with "next-window tags" in the pair state (skips idle pairs; use for N >= 1e18) |
| `gpu/bench_scatter.m` | microbenchmark: device-atomic scatter throughput vs bucket count |
| `gpu/p3gw.m`, `gpu/p3gw.metal` | **128-bit Metal version of p3gt** (two-word sums in the kernels, 64-bit ring offsets); ~20% slower than p3gt on the M4 Max (2.71 vs 3.4 G triples/s at 1e19). Kernel file loaded from next to the binary, so p3gt.metal stays untouched for running jobs |
| `gpu/p3cu.cu` | **CUDA port of p3gt** with 128-bit sums (no 1.8e19 limit), 64-bit ring offsets, two streams (detect of w overlaps gen of w+1; gen ordered by events). Same .win/.rec format. Build `nvcc -O3 -arch=native -o p3cu p3cu.cu` |
| `verify.c` / `verify.py` | independent per-value check: lists all representations of given n |
| `wincheck.c` / `wspot.py` | independent 128-bit recount of one window (binary search per pair, one global sort; same `W` line + records as the engines); `wspot.py` spot-checks random windows of a run (first/last always). Used for N >= 6e18, where p3s3 cannot run |
| `pp/pp.c`, `pp/pp2.c`, `pp/ppcheck.c`, `pp/ppcheck128.c` | sums of s distinct e-th powers of primes (A374270/1/2, A349764, A374229): exact multiplicity counts and minima; `pp2` = pp with unbounded windows (sorts offsets mod 2^64, recounts repeated keys exactly; for sparse totals such as S=11); `ppcheck` = independent plain enumeration + sort (u64); `ppcheck128` = the same in 128-bit, multithreaded over value slices, primes chosen largest first with two-sided pruning, full multiplicity histogram (progress on stderr every K/64 slices); `pp/reps.py` = all representations of given values (meet in the middle, Python) |
| `make_submission.py` | builds `submission.md` + `submission/` (b-files, tables) from all run logs (`--fetch` pulls studio logs) |
| `agg.py` | aggregate `.win` logs: coverage, triple count, multiplicity histogram, minima |
| `decades.py` | multiplicity counts per range (heuristics) |

Build: `clang -O3 -mcpu=native -o p3s3 p3s3.c`
Run:   `./p3s3 Nlo Nhi -w 41 -b 9 -t 24 -r 4 -o runs/name`  (resumable; skips windows already in `runs/name.win`)

Output: `.win` = per window `W idx lo hi ntriples c2 c3 ... | min2 min3 ...` (c_m = #values with exactly m reps);
`.rec` = every value with >= r reps (`-r`).

## Validation

* p3s/p3s2/p3s3 == ref for N = 2e10 and 1e12 (histograms and full lists of values with r >= 3), 1 and 8 threads, unaligned range splits.
* p3s (v1) for [0, 3.166e14): exactly 39,151,313,376 triples and exactly the 9 published A401035 terms; no r >= 6.
* v3 == v1 on [3e15, 3.2e15) (all values with r >= 4).
* r >= 2 list below 1e10 (23,916 values) and r >= 3 list below 1e12 identical to brute force.
* Every reported r = 5 value re-checked with `verify` (independent two-pointer search).

## GPU version (Metal)

Build: `cd gpu && clang -O2 -fobjc-arc -framework Metal -framework Foundation p3gt.m -o p3gt`
(kernels are compiled at run time from `p3gt.metal` next to the binary; no Xcode needed on the studio).
Run:   `gpu/p3gt Nlo Nhi -w 42 -v 26 -r 4 -s 2 -o runs/name` (resumes after the longest completed prefix).

Per window (W = 2^42, 2^16 buckets of width 2^26 ~ 4-6K elements):
1. host: per k (largest prime index) advance the active j range; cut into units (256 pairs, 1024 when N >= 1e18).
2. `gen`: one threadgroup per unit. Each thread reads its pair's state (next i; in p3gt also the window
   index of the next element mod 256), finds the run length with 8 parallel probes + exponential search,
   a threadgroup scan splits the unit's elements evenly across threads (long small-p runs don't stall
   SIMD groups), elements are scattered to buckets with device atomics. Pair state lives in per-k ring
   buffers (no re-initialization between windows).
3. `detect`: one threadgroup per bucket: two 64K-bit filters in threadgroup memory, bitonic sort of the
   candidates, exact multiplicities. Overflowing buckets (rare) are recounted on the CPU.

Validation: identical to the CPU engine / brute force at 1e12 (histogram + all r >= 3 values, including
933-window runs where the 8-bit tags wrap), and identical to the CPU production logs on 64 windows at 1e17
(1.86e10 triples), 48 windows at 3e15 and 32 windows at 3e17 (histograms, minima, r >= 4 records).

GPU throughput (G triples/s, end to end; gen/detect measured separately):

| N | M4 Max (32 GPU cores) | M2 Ultra (60 GPU cores, CPU job running) |
|---|---|---|
| 3e17 | 6.9 (gen 10.1, detect 21.6) | 6.8 (gen 10.8, detect 18.0) |
| 1e18 | 6.1 (gen 8.3, detect 23) | 6.1 (production) |
| 3e18 (p3gt, unit 1024) | 4.5 (gen 5.5, detect 22) | |
| 1e19 (p3gt, unit 1024) | 3.4 (gen 4.0, detect 22) | |

Findings: device-atomic scatter peaks at ~14 G elements/s for 2^12..2^16 counters (falls to ~3.7 at 2^18);
the scatter is ~2/3 of gen time in the dense regime. The 60-core M2 Ultra GPU is no faster than the
32-core M4 Max here (atomic/memory-system bound). In the sparse regime (N >= 3e18) most of ~7e8 active
pairs per window are idle; the 8-bit next-window tag lets them be skipped with one 4-byte read (~2x).
Each machine runs CPU and GPU jobs concurrently: ~10 G triples/s per machine at 1e17..1e18.

## Runs

| range | machine | code | file |
|---|---|---|---|
| [0, 3.166e14) | laptop | v1 | runs/v316 |
| [0, 3e15) | laptop | v1 | runs/main |
| [3e15, 3e16) | studio | v1 | runs/s1 |
| [3e16, 3e17) | studio | v3 | runs/s2 (studio ~/p3s/runs) |
| [3e17, 6e17) | laptop | v3 | runs/l2 (stopped at 5.575e17; last 18,790 windows = runs/studio/gap, studio GPU, same 2^41 grid) |
| [6e17, 1e18) | studio CPU | v3 | runs/s3 (chained after s2) |
| [1e18, 2e18) | laptop GPU | p3g | runs/g1 |
| [2e18, 3e18) | studio GPU | p3g | runs/g2 (studio ~/p3s/runs) |
| [3e18, 3.54e18) | laptop GPU | p3gt | runs/g3 (stopped 2026-11-05; continued on the M5 Pro — do NOT restart on the laptop) |
| [3.54e18, 5.576e18) | M5 Pro GPU | p3gt | M5 `~/p3s/runs/g3.*` (log includes the laptop's windows); restart: `~/p3s/restart_g3.sh` on the M5 |
| [6.5e18, 1e19) | studio GPU | p3gt | runs/g4 (resumed 2026-11-13 at 7.57e18); restart: `~/p3s/restart_g4.sh` |
| [5.576e18, 6.5e18) | studio GPU | p3gt | runs/g3top, queued by `~/p3s/chain_g3top.sh` after g4 |

Split point X = 5575992900359028736 (2^42-aligned) balances the M5 (2.7 G triples/s) and the studio
(4.3 G triples/s); both should finish ~10 h after 2026-11-13 18:20. M5 production validated: 10^12
check identical to brute force; 4 random production windows identical to the CPU engine.

Restarting: `nohup runs/restart_g3.sh > /dev/null 2>&1 &` (laptop) and
`ssh jeffsponauglejbs@10.1.10.6 'cd ~/p3s && nohup ./restart_g4.sh > /dev/null 2>&1 &'` (studio).
Both resume after the last logged window (kill/resume verified bit-identical on 3,984 windows) and
retry up to 5 times if a run aborts. Ring sizing fixed 2026-11-05 (per-k width spike near the window
containing C[k] was missed by the old 512-point sampling; caused a clean "ring too small" abort).

## Speed profile (v3 unless noted)

| machine | N scale | G triples/s |
|---|---|---|
| M4 Max laptop, 14 thr, v1 | 1e14–3e15 | 2.4–2.8 |
| M4 Max laptop, 14 thr, v1 | 1e16 | 1.6 |
| M4 Max laptop, 14 thr | 1e16 | 2.9 |
| M4 Max laptop, 13 thr | 3e17 | 2.45 |
| M2 Ultra studio, 24 thr, v1 | 3e15–3e16 | 3.0 |
| M2 Ultra studio, 24 thr, v1 | 1e17 | 2.0 |
| M2 Ultra studio, 24 thr | 3e16 | 3.8 |
| M2 Ultra studio, 24 thr | 1e17 | 3.0 |

Single M4 P-core at 1e16: v1 5.4 ns/triple, v3 3.6 ns/triple (generation 1.5, duplicate detection 2.0).

Cumulative triples T(N) ~ 3.9e10 * (N/3.166e14) * (33.39/ln N)^3 (~4% high at 3e16):
T(3e16) = 2.41e12 (exact), T(1e17) ~ 7.3e12, T(3e17) ~ 2.0e13, T(1e18) ~ 6.2e13, T(1e19) ~ 5.3e14.

Scaling limit of the current design: active (j,k) pairs per window ~ 4.5e7 at 1e17, ~1.9e8 at 1e18,
~7e8 at 1e19, independent of window width. With per-thread windows of 2^41 the pair work exceeds the
triple work near 1e18, and the per-thread pair state (4 B/pair) becomes GBs. Beyond ~1e18 the
windows must be shared by all threads (pair state partitioned by k), which is also the GPU layout.

## Multiplicity statistics (exact counts c_m of values with exactly m reps)

Below 3.166e14: c2 = 53,593,096, c3 = 119,428, c4 = 496, c5 = 9.
Below 3e15:     c2 = 315,208,189, c3 = 491,241, c4 = 1,407, c5 = 15.
Below 3e16:     c2 = 2,009,073,696, c3 = 2,261,674, c4 = 4,193, c5 = 30, c6 = 0.

Ratios over [1e14, 3e16]: c3/c2 ~ 1.0e-3, c4/c3 ~ 1.6e-3, c5/c4 ~ 5.7e-3 (all slowly decreasing in N).
Extrapolated c6/c5 ~ 0.015–0.025 => expected number of r = 6 values: ~0.6 below 3e16 (none found),
~1 below 3e17, ~1.3 below 1e18, ~2 below 1e19.  a(6) plausibly anywhere in 1e17..1e19.

## Structure of high-multiplicity values (2026-11-13; scripts and samples in `analysis/`)

* Identity: p^3+q^3+r^3 = (p+q+r)^3 - 3(p+q)(q+r)(r+p). Representations of n with the same s = p+q+r
  correspond to factorizations of (s^3-n)/3 = (p+q)(q+r)(r+p) into three factors that sum to 2s.
* a(2)..a(6) and 809646129009707543: all representations share one s, and (s^3-n)/3 is very smooth
  (a(6): s = 1613399, (s^3-n)/3 = 2^10*3^5*5^2*7^3*11*13^2*17*19*29*31).
* The singular-series Poisson model (`analysis/sing.py`, `analysis/model.py`) vs the exact counts below ~4e18
  (observed/predicted): c2 x1.02, c3 x1.09, c4 x1.37, c5 x3.8, c6 x95. The excess comes from same-sum clusters:
  of 134 five-way values, 58 have all five representations with one s and 25 have four; 31 have five different
  sums (the model predicts ~35 of the random kind). The model predicts ~1e-5 seven-way values below 4e18.
* Same-sum share (samples, `analysis/final.py`): r=2 at 1e17: 5.7%; r=3: 3.7% with all three; r=4: 16% at 1e17,
  7% at 2e18. Per e-fold of N (1e16..1e19): >= 4 reps in one sum group ~900-3000, >= 5 ~8, >= 6 ~0.3 (2 values).
  Ratios K5/K4 ~ 0.0075, K6/K5 ~ 0.04; extrapolated K7/K6 ~ 0.05-0.15, i.e. ~0.015-0.05 seven-way per e-fold.
* `analysis/q6check.py` recovers the 6-way cluster of a(6) from the product alone (0.15 s): basis for a targeted
  search over smooth products, which is not limited by the exhaustive search's cost ~ N.

## Targeted cluster search (2026-11-14; code in `clus/`)

* `clus/clus.c`: for each Q (given as a factorization), list the triangle factorizations Q = u*v*w
  (u <= v <= w < u+v) with s = u+v+w <= 3.3*Q^(1/3) (all known clusters have s/Q^(1/3) in [3.006, 3.192]),
  keep those with s odd and s-2u, s-2v, s-2w prime (bitmap), group by s, report groups >= k as
  n = s^3 - 24Q.  Divisors in [0.52, 1.65]*Q^(1/3) by meet in the middle; ~33M triangle factorizations per
  core-second (a(6)'s Q: 1.2 ms).  Q up to ~1e26 (128-bit).  Generator `-g Q1 Q2 B DMIN` = DFS over
  B-smooth Q; `-A amin` prunes by the predicted alpha below; `-n` = planning (predicted totals only).
* `clus/rcount.c`: exact r(n) up to ~1e26, independent of both searches: for t = q+r in
  [(2n/3)^(1/3), (4n)^(1/3)], p runs over the cube roots of n mod t (per prime: closed forms or
  Adleman-Manders-Miller, Hensel lifting, CRT), then q, r from q+r = t, q^2-qr+r^2 = (n-p^3)/t.
  1 s at 1e21, 4.5 s at 1e23.  Agrees with `verify` on all 1605 recorded values and 600 random ones.
* Recall test, Q in [1e17, 2e17], B = 101, d(Q) >= 30000: 5.6M Q in 196 s (studio, 22 threads) found all
  5 known clusters with Q in that range (both 6-way values and the three 5-way ones) plus 266 4-clusters.
* Yield structure: for one Q, the number c_j of s-buckets with exactly j valid representations falls off
  geometrically, c_{j+1}/c_j ~ alpha(Q) (checked for j = 1..4 in bins of predicted alpha).  alpha is
  predicted from the factorization alone: alpha ~ T*pv/(0.15*Q^(1/3)) with T ~ d3(Q)*0.0334/sigma^2
  (d3 = prod C(e+2,2), sigma^2 = sum ln^2(p) e(e+3)/18) and pv = 27*f2*f3*prod_{l|Q,l>3} F_l*0.65/ln^3(Q^(1/3))
  (f2, f3: the 2- and 3-adic splits must have exactly one zero part; F_l: l dividing one or two of u,v,w).
  Observed c2/c1 = predicted alpha within ~10% over alpha = 0.003..0.055 (KAPPA = 1).  Yield of k-clusters
  per Q ~ V*alpha^(k-1) (V = valid factorizations), so the k = 7 yield per CPU-second rises like ~alpha^6.
* The best alpha falls with the size of Q (more divisors cannot keep up with Q^(1/3) and 1/ln^3):
  max predicted alpha 0.032 (Q in 1e17..2e17), 0.022 (2e18..1e19), 0.0175 (1e19..1e20), 0.014 (1e20..1e21),
  0.010 (1e21..1e22).  Predicted totals in the exhausted region (Q < 2e18): ~2.4 six-way clusters (2 found),
  ~0.02-0.09 seven-way.
* Runs above the exhaustive bound (all Q with predicted alpha above the threshold, B = 300):

  | Q range | alpha >= | Q processed | time | c2 | c3 | c4 | c5 | obs/pred (c2..c5) |
  |---|---|---|---|---|---|---|---|---|
  | 2e18..1e19 | 0.0078 | 290,050 | 53 s studio | 2.77e6 | 26,335 | 290 | 3 | 0.54 0.54 0.61 0.62 |
  | 1e19..1e20 | 0.0055 | 1,370,276 | 366 s studio | 1.28e7 | 93,038 | 825 | 5 | 0.76 0.77 0.92 0.73 |
  | 1e20..1e21 | 0.0046 | 1,145,480 | 583 s M5 | 1.61e7 | 103,226 | 768 | 5 | 0.82 0.90 1.11 1.17 |
  | 1e21..1e22 | 0.0039 | 784,807 | 877 s studio | 1.68e7 | 95,545 | 651 | 4 (+1 six) | 0.63 0.77 1.11 1.41 |

  Every cluster found was confirmed with `rcount`: 17 values with exactly 5 representations and one with
  exactly 6, n = 20389287119410986705629 (all six with s = 43737509, Q = 2^4*3^4*5^2*7^3*11*13*17*19*23*29*31*41*73*83),
  the third known 6-way value (predicted 6-clusters over the four runs: ~0.15 in total, so a lucky find).
  These are beyond 1e19 but not consecutive terms of A401035 (the search above 1e19 is not exhaustive).
  Cluster lists: `clus/runs/*.clusters.txt`.  At Q ~ 1e21 the observed alpha is ~1.3x the prediction.
* Projection for a(7): the predicted number of 7-clusters is ~5e-4 per decade of Q at 1e19 and falls by
  ~0.4-0.8 per decade, so ~1e-3 in total above 1e19 even allowing for model error.  The random
  (Poisson-mixture) part gives N*lambda^7*M_7/7! seven-way values per e-fold, with lambda ~ 3.3e-5 at 1e19
  (~1/ln^3 N) and M_7 = 7.5e9: ~6e-7 per e-fold at 1e19, ~0.2 at 1e28, ~1 at 1e29.  Heuristically a(7) is of
  order 1e28-1e29, far beyond both the exhaustive search (cost ~ N) and the cluster search.
* Continuing runs (started 2026-11-14 09:45): `clus/queue.sh HOST THREADS` runs `~/p3s/clus/jobs.txt` on the studio
  (23 threads) and the M5 (17 threads): tiers 1-3 = successive bands of predicted alpha in each decade of Q from
  2e18 to 1e26 (B = 300; `-A`/`-X` bands never repeat a product).  Output `out/NAME.out`; every cluster >= 5 is
  re-counted with `rcount` into `verified_studio.txt` / `verified_m5.txt`; `queue.log` has start/done lines.
  jobs.txt is re-read after each job (append to extend); `touch ~/p3s/clus/STOP` ends the queue after the current
  job.  Predicted for tiers 1-3: ~45 more 5-way values, ~0.3 six-way, ~0.002 seven-way; ~7 h (studio) and
  ~8.5 h (M5).  `make_submission.py --fetch` pulls the verified files into `clus/runs/` and regenerates the
  proposed A385316 / A401035 comments (common p+q+r; larger six-way numbers) and the status line.
* Tiers 1-3 results (studio queue done 16:48; M5's last job t3_23 still running at 18:00):

  | job | Q range | alpha band | Q | time | c4 | c5 | c6 |
  |---|---|---|---|---|---|---|---|
  | t1_18 | 2e18..1e19 | 0.005..0.0078 | 3.70M | 450 s S | 671 | 9 | |
  | t1_19 | 1e19..1e20 | 0.0042..0.0055 | 5.42M | 1113 s S | 831 | 6 | |
  | t1_20 | 1e20..1e21 | 0.0037..0.0046 | 3.71M | 1550 s M | 839 | 9 | |
  | t1_21 | 1e21..1e22 | 0.0032..0.0039 | 2.58M | 2262 s S | 801 | 4 | |
  | t1_22 | 1e22..1e23 | >= 0.0032 | 0.62M | 1337 s M | 597 | 2 | |
  | t1_23 | 1e23..1e24 | >= 0.0029 | 0.17M | 779 s M | 271 | 5 | |
  | t1_24 | 1e24..1e25 | >= 0.0026 | 35k | 408 s M | 98 | 1 | |
  | t2_18 | 2e18..1e19 | 0.004..0.005 | 7.98M | 781 s S | 445 | 4 | |
  | t2_19 | 1e19..1e20 | 0.0035..0.0042 | 10.6M | 1868 s S | 766 | 3 | |
  | t2_20 | 1e20..1e21 | 0.0031..0.0037 | 8.66M | 3159 s M | 922 | 3 | |
  | t2_21 | 1e21..1e22 | 0.0027..0.0032 | 6.74M | 5267 s S | 1042 | 5 | |
  | t2_22 | 1e22..1e23 | 0.0027..0.0032 | 1.82M | 3298 s M | 754 | 5 | |
  | t2_23 | 1e23..1e24 | 0.0024..0.0029 | 0.83M | 3392 s M | 561 | 4 | |
  | t2_24 | 1e24..1e25 | 0.0022..0.0026 | 0.19M | 2004 s S | 214 | 0 | |
  | t2_25 | 1e25..1e26 | >= 0.0022 | 10k | 281 s M | 26 | 0 | |
  | t3_18 | 2e18..1e19 | 0.0033..0.004 | 15.9M | 1351 s S | 427 | 2 | |
  | t3_19 | 1e19..1e20 | 0.003..0.0035 | 19.4M | 3003 s S | 715 | 3 | |
  | t3_20 | 1e20..1e21 | 0.0027..0.0031 | 15.0M | 4871 s M | 951 | 3 | |
  | t3_21 | 1e21..1e22 | 0.0024..0.0027 | 10.3M | 7209 s S | 1006 | 7 | 1 |
  | t3_22 | 1e22..1e23 | 0.0024..0.0027 | 3.32M | 5447 s M | 752 | 3 | |

  78 five-clusters (77 above 1e19 plus the known 7975793580648142913) and one six-cluster, every one
  confirmed by `rcount` (r = 5 exactly, resp. r = 6): n = 11796238969660322494829, all six with
  s = 37738709, Q = 2^5*3^3*5^4*7^2*11*13^2*17^2*23*31*37*59*79 -- the fourth known 6-way value and the
  smallest known above 1e19.  Planned ~45 five-way and ~0.3 six-way, observed 77 and 1.  The excess grows
  with Q: tier-1 obs/pred for c4 = 0.60 0.68 0.85 1.03 1.28 1.65 2.32 (decades 1e18..1e24; c5: 1.3 1.0 2.2
  1.5 1.1 9.2 8.3), while c2 stays at 0.5-0.6 -- the predicted alpha is too small at large Q (the observed
  step ratio c_{j+1}/c_j exceeds the prediction by ~1.2x at 1e18 and ~1.5-2.6x at 1e23-1e24, more for larger j).
  Over all tier 1-3 jobs c5/c4 = 78/12689 = 0.0061; totals above 1e19 so far (with the earlier runs):
  94 values with exactly 5 representations and 2 with exactly 6.
* Tier 4 (queued 2026-11-14 18:30; planner `plan4.sh` on the studio, tables `~/p3s/clus/p4_*.txt`, cost
  predT / ~9e8 per s for Q < 1e22, ~7.5e8 at 1e23, ~6e8 at 1e24).  Per decade the predicted cost per unit of
  ln(alpha) doubles every quarter-octave while the predicted c5 per unit of ln(alpha) stays flat, so each
  further band costs ~2x more per hit.  Jobs (estimated time; raw predicted c5):
  studio t4_18 [0.0023,0.0033) 1.6 h (3.1), t4_20 [0.0023,0.0027) 2.8 h (3.2), t4_19 [0.0023,0.003) 2.9 h (4.4),
  t4_21 [0.0021,0.0024) ~3.7 h (~2.7); M5 (after t3_23) t4_18a = Q in [1e18,2e18), alpha >= 0.0023, 0.8 h
  (9.6, mostly n < 1e19, which must all be in the exhaustive list: a recall check), t4_23 [0.00195,0.0021)
  2.2 h (0.7), t4_24 [0.00195,0.0022) 1.4 h (0.4), t4_22 [0.0021,0.0024) ~3.5 h (~2.1), t4_25 [0.0016,0.0022)
  1.9 h (0.3).  With the observed excess (x1-1.5 at low Q, ~x5 at 1e23-1e25): ~25-30 five-way, ~0.3 six-way,
  ~0.01 seven-way; ETA ~05:00-06:00 Nov 15.  rcount is fine up to n ~ 1.2e27 (Q < 1e26): all n-sized
  quantities are 128-bit, t < 1.7e9, sieve ~100 MB, ~100 s per count.
* Tier 4 results (both queues empty since Nov 15 05:58; ~22 machine-hours incl. t3_23):

  | job | Q range | alpha band | Q | time | c4 | c5 | raw pred c5 |
  |---|---|---|---|---|---|---|---|
  | t3_23 | 1e23..1e24 | 0.0021..0.0024 | 2.03M | 7235 s M | 723 | 7 | |
  | t4_18a | 1e18..2e18 | >= 0.0023 | 55.1M | 2675 s M | 934 | 2 (both < 1e19, known) | 9.6 |
  | t4_18 | 2e18..1e19 | 0.0023..0.0033 | 86.0M | 5727 s S | 785 | 3 | 3.1 |
  | t4_19 | 1e19..1e20 | 0.0023..0.003 | 79.3M | 10393 s S | 1350 | 4 | 4.4 |
  | t4_20 | 1e20..1e21 | 0.0023..0.0027 | 35.4M | 10339 s S | 1228 | 8 | 3.2 |
  | t4_21 | 1e21..1e22 | 0.0021..0.0024 | 23.2M | 14518 s S | 1389 | 5 | ~2.7 |
  | t4_22 | 1e22..1e23 | 0.0021..0.0024 | 8.26M | 12276 s M | 1204 | 7 | ~2.1 |
  | t4_23 | 1e23..1e24 | 0.00195..0.0021 | 2.34M | 7632 s M | 541 | 4 | 0.73 |
  | t4_24 | 1e24..1e25 | 0.00195..0.0022 | 0.54M | 4362 s M | 323 | 5 | 0.38 |
  | t4_25 | 1e25..1e26 | 0.0016..0.0022 | 0.48M | 8780 s M | 401 | 2 | 0.28 |

  45 new five-way values above 1e19, no six-way (planned ~25-30 and ~0.3).  obs/pred for c5 rises with Q
  (~0.2-1 at Q ~ 1e18-1e19, 2-3 at 1e20-1e22, 5-13 at 1e23-1e25).  Every one of the 126 clusters reported by
  the queued jobs has an rcount line with r equal to the cluster size (no extra representations with another
  s).  Cluster search totals above 1e19 (tiers 0-4, ~45 machine-hours): 139 with exactly 5, 2 with exactly 6
  (11796238969660322494829, 20389287119410986705629), largest 3.96e26.  Stopped here: each further band
  costs ~2x more per hit and no six-way came from tier 4.  Search formally stopped Nov 17: both queues had
  already exited ("queue empty", Nov 15), and a STOP file is now in ~/p3s/clus on the studio and the M5, so
  queue.sh exits at once if restarted (delete STOP to resume; jobs.txt and out/ are kept).
* Recall check against the exhaustive list (Nov 17): both t4_18a hits are A401035 terms (a(128), a(146)).
  The 161 terms < 1e19 include 66 pure same-s clusters (64 five-way, both six-way); 63 have 300-smooth Q and
  `clus -f` reproduces all 63.  In Q = [1e18,2e18) there are five: the two found (alpha 0.0088, 0.0082),
  6173555084348510643 (alpha 0.0001, 3 does not divide Q), 9828584881269351751 (alpha 0.0014, Q odd) and
  8968964989735982629 (383 | Q, not 300-smooth); 7975793580648142913 (Q = 2.5e18, alpha 0.0069) was found by
  t1_18.  So nothing in the searched bands was missed.  5 of the 63 have alpha < 0.0023 (0.0001-0.0014).
* Pure clusters are a minority of the 5-way values, and a shrinking one: among the 161 terms < 1e19 the
  largest same-s group has size 5 (or 6) for 66, 4 for 27, 3 for 9, 2 for 15 and 1 (all five s distinct)
  for 44; the pure-cluster share is 12/20 for n in [1e16,1e17), 20/45 in [1e17,1e18), 23/76 in [1e18,1e19).
  So the cluster search finds perhaps a quarter of the 5-way values above 1e19.  The 6-way values (and
  a(2)..a(6)) are all pure clusters, so for 6 and more ways the cluster search remains the right tool.

## Exhaustive search [1e19, 1.8e19) (started 2026-11-23)

* p3gt is limited to Nhi <= 1.8e19 (u64).  Checked: all in-window sums are < Nhi; the only sum that can
  wrap is the next-window tag t + C[e] of a pair whose next element is already > 2^64 > Nhi, and a failed
  tag test falls back to "re-check in 255 windows", so it is harmless.  Host-side bounds use u128.
* Split by measured speed (studio 3.95, M5 2.13 G triples/s): studio `runs/g5` [1e19, X2), M5 `runs/g6`
  [X2, 1.8e19), X2 = 15197366156236161024 (2^42-aligned); restart with `~/p3s/restart_g5.sh` (studio) /
  `~/p3s/restart_g6.sh` (M5).  ~3.9e14 triples, ETA ~2026-11-24 10:00.  State 6-10 GB of 64 GB.
* Validation: p3s3 stops at 6e18, so `wincheck.c` recounts windows independently (128-bit, ~5-15 s per
  2^42 window with 8 threads).  Reproduces a laptop g3 window at 3.54e18 exactly; first 10 windows checked
  of g5/g6 (incl. the clipped first window at 1e19) all MATCH.
* Progress 2026-11-23 21:50 (~30%): 13 new 5-way values (10037157343722735409 ... 16054292654307038321),
  no 6-way.  `WSPOT_RECMIN=5 wspot.py` (every window holding a 5-way value + random ones): 25/25 MATCH.

## Sums of n distinct n-th powers of primes (`pp/`, 2026-11-23)

Related entries A374270/1/2 (n distinct n-th powers of primes in exactly 2/3/4 ways), A349764 (n ways),
A374229 (three distinct n-th powers in n ways); all keyword "more".
* `pp/pp.c`: exact counts for every multiplicity over [Nlo, Nhi), 128-bit.  Each set = its s/2 smallest
  primes (A, all A-sets sorted by power sum) + the rest (B); for fixed B the valid A (max A < min B) give
  increasing totals, so every B is a run with one cursor.  Chunks (threads) x adaptive windows, radix sort.
  ~7e8 sets/s on the laptop (12 threads).
* Validation: reproduces every known term (A374270 n = 2..7, A374271 n = 2..5, A374272 n = 2..4,
  A349764 n = 2..4, A374229 n = 1..3); full histograms and minima identical to a Python brute force on 9
  ranges (Nlo > 0, 41 chunks, tiny windows, sums above 2^64 up to 1e31).  `pp/ppcheck.c` = independent plain
  enumeration + sort (value slices to bound memory) for confirming each new term.
* **A374270(8) = 9517439630837126408** = 11^8+31^8+43^8+71^8+83^8+113^8+193^8+229^8
  = 59^8+97^8+109^8+157^8+181^8+191^8+197^8+211^8.  Below 1e21: 2.39e10 sets, 234 values with exactly 2
  representations, none with 3 (99 s).  ppcheck: of all 428,764,170 sets with sum <= a(8), the only repeated
  value is a(8).
* **A374271(6) = 56470220777767110** = 23^6+131^6+151^6+433^6+521^6+557^6 = 53^6+61^6+127^6+173^6+239^6+619^6
  = 89^6+131^6+179^6+467^6+503^6+557^6.  Below 1e18: 2.04e10 sets, c2 = 397,979, c3 = 12 (83 s).  ppcheck:
  1,743,114,425 sets <= a(6), 45,358 repeated values, the only one with >= 3 representations is a(6).
* **A374270(9) = 200904818899292602852533** = 17^9+29^9+31^9+179^9+211^9+257^9+263^9+283^9+383^9
  = 43^9+83^9+89^9+103^9+107^9+227^9+311^9+317^9+373^9 (18 distinct primes; found by the mathx chain
  2026-11-24).  pp over [0, a(9)+1): 102,357,540,354 sets, the only value with >= 2 representations is
  a(9) (166 s, 48 threads).  ppcheck128 (S=9 E=9 X=a(9), 2048 slices, 48 threads, 739 s, 137 GB): the same
  102,357,540,354 sets and an identical histogram (m=1: 102,357,540,352; m=2: a(9) only).  ppcheck128 was
  first checked against ppcheck on 6 cases (S=2..8, incl. X = A374270(8)): identical duplicate lists.
  Next 2-way values: 950651050961951969004971 (< 1e24), then 75 in
  [1e24, 1e25), most of them one family near 9.7515941432e24 (a common large part plus a small-prime
  coincidence).
* **A374270(10) = 451610765357083322341278850** = 29^10+97^10+127^10+137^10+139^10+151^10+193^10+337^10+419^10+439^10
  = 59^10+83^10+131^10+167^10+211^10+241^10+257^10+379^10+397^10+443^10 (20 distinct primes; the other four
  2-way values below 1e27 also have two disjoint representations, `pp/runs/reps.txt`).
  Found by `~/pp/chain2.sh` on mathx, 2026-11-24 18:22 UTC:
  pp S=10 E=10 over [0, 1e26): 850,275,841,829 sets, all values distinct (844 s); over [1e26, 1e27):
  6,041,767,955,255 sets, 5 values with exactly 2 representations and none with 3 (8950 s, 48 threads):
  a(10), 659133705412792854434346298, 727280068257104000407831402, 803188882817005673162048698,
  945208561544880906327678898.  As predicted (1e27-1e28 expected, so a little early).  Confirmation
  (`~/pp/check/check_a10.sh`, mathx): **ppcheck128 S=10 E=10 X=a(10)** (65,536 slices, 60 threads,
  2026-11-24 21:09 to 2026-11-25 03:29 UTC, 22,812 s, 249 GB): 3,276,083,550,696 sets with sum <= a(10),
  the only repeated value is a(10), with exactly 2 representations (m=1: 3,276,083,550,694 values, the
  smallest 470444892889497 = 2^10+3^10+...+29^10).  pp over [0, a(10)+1) (03:29-04:30 UTC, 3,667 s, 60
  threads): the same 3,276,083,550,696 sets and an identical histogram.  **Confirmed**; PP_UNCONFIRMED in
  make_submission.py emptied and submission.md regenerated 2026-11-25 04:35 UTC.  Representations:
  `pp/reps.py` (one meet-in-the-middle pass for all five values) on mathx, cached in `pp/runs/reps.txt`
  (make_submission.py reads the cache and re-verifies each entry instead of recomputing on the laptop).
* Bounds (exhaustive from 0, `pp/runs/*.sum`, 2026-11-24): A374271(7) > 1e22 (c2 = 97,075 below 1e22,
  c3 = 0); A374272(5), A349764(5) > 1e19 (c2 = 4,572,029, c3 = 44, c4 = 0 below 1e19); A374229(4) > 1e18
  (c2 = 23,504, c3 = 0).
* Heuristic (Poisson with a residue-concentration factor C fitted to the 2-way counts, C ~ 20-100): the
  3-way counts per decade (S=5: 7, 15, 12 for 1e16..1e19) do not grow, and 4-way values for S=5 or 3-way
  values for S=7 are expected only ~1e-4 per decade at the current ranges, so A374272(5), A349764(5) and
  A374271(7) are out of reach of exhaustive search (unless an algebraic family exists).  A374270(10)
  (2 ways) is expected around 1e27-1e28 (~5e12-3e13 sets, hours to ~a day at 6.5e8 sets/s on mathx).
* Outlook (rough): sums of three 4th powers number ~N^(3/4), so 4-way coincidences do not become more
  frequent with N: A374229(4) needs algebraic structure.  The others have linear density; A374270(9),
  A374271(7) and A374272(5) look reachable with minutes to hours of CPU (my a priori estimates were too
  pessimistic: A374271(6) came at 5.6e16, not the ~1e20 predicted).
* **A374270(11)** (S = E = 11; user asked to run it on mathx, 2026-11-25).  Old pp is unusable there: its
  windows are capped at 2^62 (u64 offsets), the totals near 1e30 have density ~1e-16, so a window holds a
  few hundred totals against millions of active B-sets.  `pp/pp2.c` = pp with windows of any width
  (offsets mod 2^64 as sort keys; every repeated key is recounted exactly by re-emitting the window from a
  copy of its active list; `-k` fewer key bits forces false repeats for testing), u64 A-list cursors, an
  MSD-pass + in-cache-LSD sort for big windows (`-m`), finer progress.  Validated on mathx: identical to pp
  (S=11 at 1e29; S=9 over [0, a(9)]; S=10 over [0, 1e26), where 3 repeated 64-bit keys were 6 different
  totals) and to ppcheck128 (S=11 over [0, 1e26]: 23,759,068,148 sets, identical histogram); `-k 40` on
  S=9 (3.6M false repeats recounted) identical.  Runs: `~/pp/chain3.sh` (pieces 0..3e31, stops at the
  first 2-way value).
* Concentration factor C (`analysis/ppconc.py`: sample sets uniformly in [X/2, X), collision probability
  of the sums mod products of small prime powers): S=9 36-39 (matches: 2 two-way values below 1e24 vs ~2
  expected), S=10 ~700 (data: ~250-320, so C may be overestimated up to ~2-3x), S=7 3.0, S=5 8.6, and
  **S=11 6.2-6.6** (only mod 23 matters: p^11 = +-1).  With N(X) ~ 2050 X/(ln X - 11)^11 sets (fits the
  pp2 density at 1e29), P(a(11) < X) for C = 3 / 6.4 / 13: 4 / 9 / 17% at 1e31 (5.3e14 sets, ~7 days at
  9e8 sets/s), 9 / 17 / 32% at 3e31 (1.3e15, ~17 days), 18 / 34 / 57% at 1e32 (~45 days); median a(11)
  ~ 2e32 (C=6.4), i.e. months of mathx CPU.  My earlier "near 1e31, ~2 weeks" assumed an even-E-like C.
  Above ~3e31 the 6-prime A list (~4e9 sets, ~200 GB at setup) needs a restructured pp2.
* A374270(11) piece [0, 1e29) done 2026-11-25 20:20 UTC: 11,412,648,262,411 sets, no 2-way value (9,578 s,
  1.19e9 sets/s).  **pp3.c** (2026-11-25) = pp2 + (a) a B-set's scan of the A list stops at its largest valid A
  sum Bmv (pp2 scans on to H - sb: wasted for every B-set whose run ends inside a wide window), (b) A-sets
  that cannot reach a total below Nhi even with the smallest B-completion (the NB primes after max A) are not
  listed (27% of the S=11 A list survives), (c) no wrap of H - sb after a wide-window redo (in pp2 a redo
  could leave a B-set with sb >= H; harmless so far: every S=11 run had 0 redos, and it could only hang, not
  miscount).  Identical .sum and .list to pp2 on 10 cases (laptop and mathx; S=5..11, incl. -k 30/36/40 forced
  false repeats).  Speed: 1.3-1.9x on small ranges, but at 1e27 only 1.19x overall (setup 5.4 -> 1.8 s, work
  phase 6% faster); the main gain is memory (A list 3.7x smaller) for pieces above 1e31.  chain3.sh's loop was
  stopped during piece [1e29, 3e29) (its pp2 keeps running); `~/pp/chain4.sh` (same pieces, pp3) waits for
  that pp2 and continues.  Stop: `pkill -f chain4.sh; pkill -f "pp[23] 11 11"`.
* **pp/ppcu.cu** (CUDA port of pp2, 2026-11-25; header has the design).  One sweep over the range, each window
  processed by the whole GPU: k_emit (thread per active B-set, <= 64 steps) + k_long_prep/k_emit_seg (long
  runs cut into segments of 2048 A-sets, warp per segment; CUB scan) scatter hashed 64-bit keys (offset mod 2^64
  times an odd constant) into 2^18 buckets; k_dedup (shared-memory hash table per bucket) counts keys seen once
  and reports repeated ones; repeated keys are recounted exactly by re-emitting the window (k_recount), as pp2.
  Pruned A list and scan stop at Bmv (as pp3).  Only the A list and the active B-sets (cursor, sum, min index)
  live on the GPU; the sorted B list stays in host memory and is uploaded as the sweep reaches it (host filter:
  skip B-sets whose run ends below L).  Checkpoints every 15 min (prefix.ckpt; same arguments resume).
  Development fixes: (1) a window redo could leave B-sets with sb >= H (H - sb wrapped: illegal address) --
  the same latent bug as pp2; (2) keys bucketed by top bits overflowed buckets at half load (totals cluster:
  one B-set + many tiny A sums) -> hash the key first; (3) the scan past Bmv cost 25 A-entries per total;
  (4) at S = 11 only ~3,500 B-sets are active at a time (each with runs of ~1e5-2e6 A-sets per window) ->
  one thread per B-set was latency-bound; segments fixed it.
  Validation (atom1 GB10): 10 reference cases identical to pp/pp2 (.sum exact; lists consistent): S=5 [0,1e16),
  [1e16,1e17); S=3 E=4 [0,1e18); S=6 [0,1e18); S=7 [0,1e19), [1e19,1e20); S=8 [0,1e21); S=9 [0,1e23),
  [1e23,1e24) (incl. 2 false repeats); S=10 [0,1e26) (8.5e11 sets, 16 false totals); S=11 [0,1e26) identical
  to pp3 (23,759,068,148 sets) with NA = 5 and 6, on the GB10 and on an A5500; -k 36 (8M forced false repeats)
  identical to pp3; kill + resume from checkpoint identical; S=11 [1e29, 1.01e29) identical on GB10 (NA 5, 6)
  and A5500.  Speed, S=11 [1e29, 1.01e29) (1.29e11 sets): GB10 alone 2.52 G sets/s (NA=6; block 3 paused for
  the test); sharing the GPU with block 3: GB10 1.03 (NA=6) / 1.17 (NA=5), A5500 1.59 (NA=5, -w 26) G sets/s;
  pp2 on the whole mathx CPU ~1.2-1.6.  Memory, NA=5: A list 0.2 GB at 1e29, ~1.4 GB at 3e31 (GPU); B list
  18 B/entry on the host (2.3e8 at 1e29, ~3.9e9 at 3e31: 70 GB, sort peak ~125 GB).  NA=6: A list on the GPU
  (1.3e8 at 1e29, ~1.8e9 = 32 GB at 3e31), B list small; used on the atoms (121 GB unified, host = GPU memory).
* A374270(11) production queue (2026-11-25 ~23:00 UTC): `pp/s11work.sh` workers claim pieces of
  `pp/s11_pieces.txt` (0 .. 5e31: 1e30 steps to 1e31, then 2e30) by `mkdir ~/pp/claims/<piece>` on mathx
  and write results to mathx `~/pp/runs/`; a 2-way value goes to `~/pp/runs/s11_FOUND` and no worker starts a
  piece above it.  The atoms cannot ssh to mathx (no keys/host keys; not set up), so they run with
  S11_LOCAL=1 on fixed lists in [3e31, 5e31) (atom1: 3e31, 3.4e31, 3.8e31, 4.2e31, 4.6e31; atom2 the others;
  pre-claimed on mathx) with results in their own `~/pp/runs` (make_submission.py --fetch pulls them).  Waiting
  workers: mathxcpu (pp3 -t 60, nice 5; starts after chain3's pp2 piece [1e29, 3e29)), mathxgpu0/1 (ppcu
  -a 5 -d 0/1; start when block-3 c9/c10 end), atom1/atom2 (ppcu -a 6; start when c11/c12 end).  Logs:
  `work_<tag>.log` in ~/pp (cpu) or ~/ppcu (gpu); stop after the current piece: `touch STOP` there.
* make_submission.py drafts the DATA/EXAMPLE/EXTENSIONS lines and the bound comments (section "Sums of n
  distinct n-th powers of primes") from pp/runs/*.sum.

## CUDA engine and option 2: exhaustive search above 1.8e19 (2026-11-24)

Machines (all idle, offered by the user): mathx `jbs@10.1.30.41` (2x RTX A5500 24 GB, 2x Xeon Gold 6226R,
750 GB), atom1 `jbs@10.1.30.36` / atom2 `jbs@10.1.30.37` (DGX Spark GB10, 121 GB unified).  CUDA 13 at
/usr/local/cuda/bin (not on PATH).  mathx coreutils are the Rust ones: use `tail -n 3`, not `tail -3`.
* Validation of p3cu: identical to the laptop CPU run `runs/main` on its first 40 windows (2^38, incl. 101
  r >= 4 records); identical to the studio Metal production `g5` on 200 windows at 1e19 (A5500 and GB10);
  above 2^64, `wincheck` MATCH on 5 windows at 2e19 (incl. clipped edges) and on c1 production windows.
* Speed (G triples/s): A5500 3.9 at 1e19, 3.1-3.2 at 1.8e19-2e19; GB10 2.76 at 1e19.  Unit 2048 not faster.
  State 10-12 GB at 2-3e19 (A5500 limit ~8e19 at 24 GB; state scales ~N^(2/3)).
* Option 2, block 1 [1.8e19, 3e19) (~5.5e14 triples, started 2026-11-24 ~06:30 UTC), split by speed:
  c1 mathx GPU0 [1.8e19, 21515151173344034816), c2 mathx GPU1 [.., 25030298643436929024),
  c3 atom1 [.., 27515146543699066880), c4 atom2 [.., 3e19).  Restart: `~/p3s/restart_cN.sh` (launch with
  `setsid -f`; `nohup ... &` inside ssh can hang the session).  Fetched by make_submission.py --fetch.
* pp chain on the mathx CPU (`~/pp/chain1.sh`, 48 threads, finished 2026-11-24 10:07 UTC): S=5 to 1e19,
  S=7 to 1e22, S=9 to 1e25 (A374270(9) found, see above).  `~/pp/chain2.sh`: A374270(10), S=10 ranges
  [0,1e26), [1e26,1e27), [1e27,3e27), [3e27,1e28), [1e28,3e28); stops after the first range with a 2-way
  value (it stopped after [1e26, 1e27), 18:22 UTC: A374270(10), see above).  `~/pp/check/`: confirmation
  runs (not fetched).  pp on x86: 11-bit radix digits + huge pages (THP is
  madvise-only there) made it 1.6x faster; 48 Xeon threads ~ 12 M4 P-cores for this code.
* p3gw validation (laptop GPU): identical to `runs/main` (40 windows, 2^38), to the studio's p3gt g5
  (200 windows at 1e19) and to p3cu above 2^64 (all 101 windows at 2e19).  c2-c4 production windows above
  2^64: 12/12 wincheck MATCH.  Block-1 rates: c1 3.19, c2 3.04, c3 2.05, c4 1.98 G triples/s (10.3 total).
* Block 2 [3e19, 5e19) (~8.9e14 triples), queued as chain scripts that start when the machine's current job
  ends (`~/p3s/chain_<run>.sh`; they wait on `pgrep -f '^/bin/zsh ./restart_g5.sh'` etc.):
  w1 studio p3gw [3e19, 33831110769551343616), w2 M5 p3gw [.., 36183080490573496320),
  c5 mathx GPU0 [.., 40370456175749103616), c6 mathx GPU1 [.., 44456738363820474368),
  c7 atom1 [.., 47236519263117246464), c8 atom2 [.., 5e19).  Planned finish ~2026-11-25 16:40 UTC.
* Status 2026-11-24 15:15 UTC: g5 83%, g6 87% (option 1 ETA: g6 ~17:30, g5 ~18:15 UTC); c1 63%, c2 60%, c3 59%,
  c4 57% (block 1 ETA ~20:20-21:45 UTC).  5-way values so far: g5 26, g6 12, c1 8, c2 12, c3 2, c4 4; no 6-way.
* Consistency check across engines and machines: per-window means of c2, c3, c4 in 2.5e17 bins are smooth
  over the whole range 1e19-2.9e19, with no step at 1.8e19 (Metal p3gt -> CUDA p3cu) or between the A5500
  and GB10 runs: c2 92,966 -> 85,467 (bin 1.75e19, g6) -> 84,865 (1.8e19, c1) -> 79,704 (2.75e19);
  c4 0.0299 -> 0.0241 -> 0.0243 -> 0.0200 per window.  So the low 5-way count of c3/c4 (6 vs ~10
  expected) is a fluctuation, not missed values.  `WSPOT_RECMIN=5 wspot.py 2 8` on every run (all windows
  holding a 5-way value): outputs in `~/p3s/runs/wspot_*_1124.txt`.
* Status 2026-11-24 21:05 UTC: option 1 DONE (g6 ~17:26 UTC, 125,368,045,666,970 triples, 60,036 s;
  g5 ~18:23 UTC, 236,997,929,590,850 triples, 63,465 s).  Block 1: c1 done 20:26 UTC (155,356,175,630,878
  triples), c2 done 21:00 UTC (153,629,316,984,730), c3 done 21:22 UTC (107,538,418,621,839), c4 done
  21:54 UTC (106,782,596,734,466): **exhaustive search complete below 3e19**.  The chains started block 2
  on their own: w1 (studio, p3gw, 2.01 G triples/s) 18:24, w2 (M5, 1.23) 17:27, c5 (2.45) 20:26, c6 (2.38)
  21:00, c7 21:22, c8 21:54 UTC.  Block-2 ETA Nov 25 ~16:00-17:00 UTC (atom1/atom2 ~13:40/14:20).
  5-way values (exhaustive, above 1e19): g5 28, g6 14, c1 17, c2 16, c3 7, c4 5 = 87 below 3e19 (+2 in w1
  so far); no 6-way.  All 11 cluster-search values in [1e19, 3e19) are among the 87, with the same r.
  Below 3e19: 1,388,190,172,791,039 triples; exactly 2/3/4/5/6 reps: 633,489,583,587 / 342,711,233 /
  214,601 / 246 / 2; A401035 has 248 terms (submission.md regenerated 21:58 UTC, a(7) > 3e19).
  Spot checks: 138 windows MATCH, 0 mismatches (all done by 22:05 UTC).  `wsfinal.sh` (all machines) checked
  the hot windows added since the first pass, the last window of each finished run and the first windows of
  the block-2 runs (outputs `~/p3s/runs/wspot_<host>_{final,next}_1124.txt`; `WSPOT_SKIP` skips windows
  already checked).
* Status 2026-11-25 03:35 UTC (block 2): w1 40%, w2 44%, c5 35%, c6 32%, c7 32%, c8 29%.  Rates (G triples/s):
  w1 2.00, w2 1.22 (Metal, unchanged), c5 2.42, c6 2.36, c7 1.67, c8 1.63 (CUDA: 20-25% below block 1 on
  every GPU, mathx and atoms alike, so the cost per window grows with n; the atoms are otherwise idle).
  ETA Nov 25: w2 ~16:10, c7 ~16:30, c5 ~16:45, w1/c6 ~17:10, c8 ~17:30 UTC.  5-way values so far: w1 6,
  w2 2, c5 3, c6 4, c7 4, c8 1 = 20; no 6-way.  Block-2 spot checks queued on every machine (`wsb2.sh`, a copy
  is in this directory): when a run's chain script ends, wspot recounts its last window, 3 random windows and
  every window with a 5-way value not checked before; output `~/p3s/runs/wspot_<run>_final_1125.txt`.
* Status 2026-11-25 17:50 UTC: **block 2 DONE, exhaustive search complete below 5e19.**  Triples: w1
  163,734,533,504,792, w2 99,930,966,148,920, c5 176,600,720,233,776, c6 170,823,095,906,511, c7
  115,448,988,755,812, c8 114,498,134,757,077 (block 2: 841,036,439,306,888).  Below 5e19:
  2,229,226,612,097,927 triples; exactly 2/3/4/5/6 reps: 978,494,791,024 / 506,984,920 / 298,829 / 303 / 2;
  A401035 has 305 terms; a(7) > 5e19.  5-way values in block 2: w1 10, w2 6, c5 12, c6 12, c7 12, c8 5 = 57;
  no 6-way.  Spot checks (`wsb2.sh`): 78 windows MATCH (216 in all, 0 mismatches).  All 7 cluster-search
  values in [3e19, 5e19) are among the 57 with r = 5 (so all 18 in [1e19, 5e19) are).  submission.md
  regenerated with `--fetch`.  All GPUs idle now.
* Block 3 [5e19, 1e20) (~2.03e15 triples, 2.4x block 2), started 2026-11-25 ~20:50 UTC on all six GPUs (the
  user asked for it).  The A5500's 24 GB holds the state only to ~7e19 (probe: [6e19, 7e19) needs 19.77 GB state
  + 2 x 1.36 GB bdata), so mathx takes [5e19, 7e19) and the other four split [7e19, 1e20) by speed (rate model
  r ~ N^-0.4 from the block-1/2 rates; it predicted every start rate within 3%):
  c9 mathx GPU0 [5e19, 6e19) 2.15, c10 mathx GPU1 [6e19, 7e19) 2.01, w3 studio p3gw [7e19, 78757336200385658880)
  1.36, w4 M5 p3gw [.., 84171538163740704768) 0.84, c11 atom1 [.., 92200097302970368000) 1.30, c12 atom2
  [.., 1e20) 1.25 G triples/s.  ETA: mathx ~55-58 h (Nov 28 ~04:00-07:00 UTC), the rest ~70 h (Nov 28 ~19:00
  UTC).  Scripts `~/p3s/restart_<run>.sh` (resumable; launch with `setsid -f` on Linux, `(nohup ... &)` on the
  Macs); spot checks queued: `~/p3s/wsb3.sh` (copy in this directory) waits for the restart script, then wspot
  (first/last window, 3 random, every window with a 5-way value) -> `~/p3s/runs/wspot_<run>_b3.txt`.
  make_submission.py lists the six runs.
* submission.md layout (make_submission.py `box()`): every OEIS field to enter is its own code box -- the
  new sequences field by field in the web-form order (NAME .. AUTHOR), and the pp terms as DATA / EXAMPLE /
  EXTENSIONS / COMMENTS boxes instead of one internal-format (%S/%e/%E) block.
* make_submission.py above 1e19: the round bound is the largest window edge with 3 significant digits
  (no partial window: p3s3 stops at 6e18), so 3e19 until block 2 is done; representations of the
  values above 1e19 come from `clus/rcount` (verify.c is u64-only and takes ~20-40 s per value).
