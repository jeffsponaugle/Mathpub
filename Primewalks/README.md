# Prime walk: points passed many times

## The walk ("rule d")

Start at the origin heading up. For n = 1, 2, 3, …: if n is prime, first turn
90° clockwise; then move n units forward. (This is the walk whose straight-run
lengths are OEIS A371201.) The path is a chain of straight runs, one per prime:
run k covers steps p_k … p_(k+1) − 1 in direction k mod 4 (up, right, down,
left); run 0 is the single step n = 1.

Step n passes over the lattice points from its start (excluded) to its end
(included). The starting point of the walk is not counted.

## The sequence

a(k) = the first step n that passes over a point the path has already passed
over k times.

| k | a(k) | point | steps passing it |
|---|---|---|---|
| 1 | 34 | (14, −7) | 15, 34 |
| 2 | 46 | (14, −7) | 15, 34, 46 |
| 3 | 895,944 | (2445644477, −312954769) | 895577, 895804, 895897, 895944 |
| 4 | 198,037,530,658 | (251433657127349842, −158723435588800697) | 198037530346, …406, …466, …526, …658 |
| 5 | 8,421,142,785,431,009 | (683954959091066492849314, −477216171175396543861688) | 8421142785430804, …816, …840, …880, …936, …1009 |
| 6, 7 | > 10,000,006,715,015,167 (fast mode) | | |

**a(4).** Within about 330 consecutive steps the walk runs along one line three
times and along a perpendicular line twice (H = 3, V = 2 in the window's own
frame), and the lines meet inside all five runs. Confirmed independently by
`verify_local.py`, which simulates only the window 198037530000…198037531000
from an arbitrary start, with Miller–Rabin primality and brute-force pairwise
run intersection: it finds exactly one point passed 5 times there, with the
same five steps. Up to 10^12 there are 8 points passed 5 times
(`points5_1e12.txt`); in two of them some passes come from runs ~10^10 steps
later, so far-apart crossings genuinely matter.

**a(5).** Within 205 consecutive steps the walk runs along one vertical line
three times (steps 8421142785430804, …840, …936) and along one horizontal line
three times (…816, …880, …1009), and the two lines meet inside all six runs: a
meeting of two perpendicular c = 3 pieces. Found by the fast-mode join at
9·10^15 (2026-11-17); it is the only point passed 6 times up to
N = 8,999,983,709,683,711, and there is none passed 7 or 8 times. Independent
checks (code in `verify/`, none of it shared with `passwalk`):

* `verify_a5_local.py` recomputes steps 8421142785430804…8421142785431009 from
  an arbitrary start (Miller–Rabin primality, exact integers): exactly the six
  listed steps cover one point there, and step 8421142785431009 is its 6th pass.
* The search's heading at the end of every 10^15 stage
  (N = 999,988,645,593,087 … 8,999,983,709,683,711) equals π(N) mod 4, with
  π(N) from `primecount`, which also gives the same 17 turns between the a(5)
  steps.
* `verify_pos.c` computes positions with its own code (primesieve iterator,
  per-piece sums composed in order; matches `brute_pos.py` exactly).
  `check_points.py` uses it to confirm the claimed absolute coordinates of the
  4 earliest listed 5-pass points (steps ≈ 4.7·10^12, recomputed from the
  origin), and for the 15 five-pass points on the line
  y = 605738568042377503960914 (steps 6.271…6.289·10^15, about 1,050 chunks) both
  the meetings and all claimed coordinate differences.

Minimality rests on the fast mode's window: same-line overlaps more than 8,192
runs apart are not seen. The exact 10^14 run found 1,869 such pairs (up to
1,342,446 runs apart), none in any point with ≥ 5 passes; scaled by the number
of overlap pairs, there are roughly 10^5 of them up to 9·10^15. A full
independent recomputation of absolute positions to 9·10^15 with `verify_pos`
would take about 3 days on math1 (~3.4·10^10 steps/s).

## Method (`passwalk.c`)

A point's pass count is H + V: horizontal runs through it plus vertical runs
through it. Two runs of the same orientation share a line only when a
coordinate returns exactly, so H ≥ 2 or V ≥ 2 happens only on *same-line
overlaps*. A point with ≥ 5 passes therefore has H ≥ 3 or V ≥ 3.

* **Pass A** streams the walk (primes from a multithreaded segmented sieve,
  exact 128-bit coordinates). A hash table over the last W runs, keyed by the
  run's line, finds every run that overlaps an earlier run on the same line.
  Overlaps are merged per line and cut into *pieces* with a constant set of
  covering runs (c = number of collinear runs).
* **Pass B** streams the walk again and tests every run against all pieces with
  c ≥ CMIN of the other orientation, recording each crossing point and the
  exact step that crosses it, however far apart in time.
* **Evaluation:** at every crossing point, and at the first point each covering
  run reaches on a piece, the full pass list (collinear passes + crossings) is
  sorted, giving the step of each pass.

With CMIN = 2 this yields a(k) for every k ≥ 2; CMIN = 3 is enough for k ≥ 4
(5 passes) and much faster.

**Only assumption:** two overlapping runs on the same line are fewer than W runs
apart. Measured maximum distances: 1,238 runs up to 10^9, 6,886 up to 10^10,
64,184 up to 10^11. The defaults (W = 2^18; 2^20–2^21 for larger runs) keep a
wide margin, and the program prints the distance histogram every run so the
margin can be checked.

## Parallel version (`passwalk_par.c`)

The walk itself is sequential, but same-line detection only depends on
positions *relative* to nearby runs. So `passwalk_par` splits n into chunks of
2^30 and gives each to a thread:

* **Pass A:** each chunk is walked in its own local frame, starting LB numbers
  early. Every run's start state and a 64-bit record (34-bit line fingerprint |
  30-bit run index) are written to arrays in order; repeated lines are then
  found with a two-pass 256-way radix partition on the fingerprint's top 16 bits
  plus a small cache-resident hash table per group. This finds every same-line
  pair inside chunk + lookback at any distance (each candidate is checked
  against the exact line), so the lookback must hold ≥ W runs. A pair is
  reported by the chunk in which its later run ends. Each thread also records
  its frame state at three checkpoints. (The earlier hash-window version did
  random lookups into a W-run table per thread; it was fine on the Mac but
  memory-bound on the Xeon box, and its tables must grow with W.)
* **Join:** chaining the checkpoint states (position plus heading, composed
  with 90° rotations) gives every chunk's absolute starting frame; reported
  runs are mapped to absolute coordinates.
* **Pass B (pruned):** pass A also records, for every block of 2^22 steps, the
  bounding box of the path and its start state. Only blocks whose box touches
  a candidate piece are walked again (about 10% at 10^12) and their runs tested
  against the candidate pieces.

Primes come from libprimesieve's iterator (about 11× faster than the built-in
sieve, which remains as a fallback). With CMIN = 3 a run is kept only if it
overlaps ≥ 2 earlier runs on its line: the latest of any three runs through a
point overlaps the other two, so no c ≥ 3 piece is lost, and memory no longer
grows with the number of overlaps.

## Distributed / resumable mode (current `passwalk_par.c`)

Pass A depends on nothing outside its chunk, so it can run anywhere, in any
order, and be saved:

* `passwalk_par -A DIR [-f FROM] [-T TO] N CMIN log2W threads log2chunk log2lookback log2block`
  computes pass A for chunks FROM ≤ c < TO and writes `DIR/chunk_<c>.pwc`
  (frames T1/T3, kept runs, overlap statistics, block boxes and start states;
  written to a temporary name and renamed, so an interrupted run loses at most
  the chunks in progress). Existing files are skipped, so runs resume, and
  different machines can take different ranges. Chunk files are byte-identical
  between the Mac and the Linux box.
* `passwalk_par -J DIR N CMIN ...` reads the files for all complete chunks up
  to N, chains the frames (A_c(T1_c) = S_c, S_{c+1} = A_c(T3_c)), builds the
  pieces, and runs pass B and the evaluation as before.
* `-d window|sort` selects same-line detection: `window` (hash table over the
  last W runs; with W = 2^13 it stays in cache and is about 4× faster on the
  Xeon) or `sort` (every pair inside chunk + lookback, at any distance).
* `-K K` (target pass count; CMIN ≤ 3): pass B only for pieces with
  c ≥ max(CMIN, K−2). A point with ≥ K passes and H, V ≤ K−3 has H ≥ 3 and
  V ≥ 3, i.e. lies where a horizontal and a vertical piece with c ≥ 3 meet, and
  every run through it is on one of the two lines, so its passes are read off
  the two pieces directly. Exhaustive for points with ≥ K passes (a(k),
  k ≥ K−1). For a(5) (`-K 6`) pass B touches only the rare c ≥ 4 pieces.
  Validated with CMIN = 2, K = 5 at 10^10: the set of all points with ≥ 4
  passes (515 points, every pass step) is identical to a full CMIN = 2 run.
* `PW_CPU_OFFSET=k` (Linux) shifts thread pinning, e.g. onto the hyperthread
  siblings of another job.
* The search is exhaustive for a(k) with k ≥ 2·CMIN − 2 (a point with
  2·CMIN − 1 passes has H ≥ CMIN or V ≥ CMIN): CMIN = 3 for a(4), a(5);
  CMIN = 4 for a(6), a(7). Files written with CMIN = 3 also serve CMIN = 4.

Checks of the new version: monolithic output identical to both previous
versions (sort and window) at 10^8 (small chunks) and 10^10, CMIN 2 and 3;
files + join identical to a monolithic run over the same complete chunks
(both methods, CMIN 2 and 3); pass A split over two processes, and over Mac +
math1, gives byte-identical chunk files and identical joins.

**Fast mode (window 2^13) vs exact:** joining the fast-mode chunk files up to
N = 9,998,683,865,087 reproduces all 34 five-pass points of the exact 10^13 run
with identical pass steps (and a(4)); the exact run had 287 same-line pairs more
than 8,192 runs apart up to 10^13, none involved in any ≥ 5-pass point.

## Verification

* The end position at 10^9 matches the Python walk exactly
  (58542233142427, 45048088593733).
* Matches the Python implementation (`../A051759/prime_walk/passes.py`) at 10^9:
  35,255 same-line overlap pieces, a(2) = 46, a(3) = 895,944.
* The current `passwalk_par` (primesieve, pass-B pruning, CMIN=3 filtering)
  matches the previous parallel version exactly at 10^8 (small chunks and
  blocks, CMIN 2 and 3, identical c ≥ 3 piece lists), at 10^10, and at 10^12
  (identical piece list, all 10,478 four-pass and 8 five-pass points).
* `passwalk_par` matches `passwalk` exactly (end point, overlap-distance
  histogram, pieces, crossings, pass-count histogram, a(2), a(3)) at 10^8 with
  24 small chunks (to exercise chunk boundaries) and at 10^10 with the default
  chunks.
* At 10^4 and 1.4·10^4: 13 and 15 pieces and 27 points with 3 passes,
  identical to a brute-force enumeration of every lattice point
  (`passes_brute.py`, about 98 million points).

## Results so far

| N | runs | same-line pieces (c=2 / c=3) | points with 4 passes | max overlap distance | 5 passes? | time |
|---|---|---|---|---|---|---|
| 10^9 | 50.8 M | 35,236 / 19 | 171 | 1,238 | no | 6 s (CMIN 2), 2 s (CMIN 3) |
| 10^10 | 455 M | 233,753 / 79 | 746 | 6,886 | no | 56 s (CMIN 2), 17 s (CMIN 3) |
| 10^11 | 4.12 G | 1,621,697 / 476 | ≥ 1,851* | 64,184 | no | 5.6 min (CMIN 3, before batching) |
| 10^12 | 37.6 G | 11,639,266 / 2,619 | ≥ 10,478* | 356,260 | **yes: 8 points, first a(4) = 198,037,530,658** | 125 s (Mac, 14 threads, window); 135 s (math1, 44 threads, radix); was 15 min before primesieve + pruning, 37 min sequential |
| 10^13 | 346 G | — / 15,817 (and 1 piece with c=4) | ≥ 63,356* | 1,342,446 | 34 points, none with 6 passes: a(5) > 10^13 | 22 min (Mac, window 2^22) |
| 10^14 | 3.20 T | — / 96,744 (and 6 with c=4) | — | 1,342,446 | exact (W = 2^23, lookback 2^29): 149 points, none with 6 passes: a(5) > 10^14 | 5.6 h (math1, 44 threads) |
| 10^15 | 29.8 T | — / 613,793 (and 59 with c=4) | — | ≤ 8,190 (window) | fast mode: none up to 999,988,645,593,087 | pass A overnight on Mac + math1, join 24 s |
| 2–8·10^15 | | | | ≤ 8,190 (window) | fast mode, one 10^15 stage at a time: none with 6 passes up to 7,999,995,064,090,623 | pass A ~15–16 h per stage (math1), join ~4 min |
| 9·10^15 | 252 T | — / 3,711,204 (and 336 with c=4) | — | ≤ 8,190 (window) | **6 passes: 1 point, first a(5) = 8,421,142,785,431,009**; none with 7 or 8 | pass A 15.6 h, joins ~4 min each |
| 10^16 | | | | ≤ 8,190 (window) | fast mode: still only that one point with 6 passes, none with 7 or 8 up to 10,000,006,715,015,167 | pass A 16.8 h, joins ~4 min each |

\* With CMIN = 3, only points on pieces with c ≥ 3 are evaluated.

Output files: `pieces_c3_<N>.txt` (every piece covered by ≥ 3 collinear runs)
and `points4_<N>_cmin<C>.txt` (every evaluated point with ≥ 4 passes and the
steps of its passes).

## Build and run

```
clang -O3 -mcpu=native -pthread passwalk.c -o passwalk
./passwalk 1e9            # CMIN=2: a(2), a(3), all statistics
./passwalk 1e12 3 21      # CMIN=3, W=2^21: search for a(4)
clang -O3 -mcpu=native -pthread -DUSE_PRIMESIEVE -I/opt/homebrew/include \
    passwalk_par.c -L/opt/homebrew/lib -lprimesieve -o passwalk_par
./passwalk_par 1e12 3 21          # parallel; same output, ~2 min
./passwalk_par 1e13 3 23 0 30 28  # bigger window needs lookback >= W runs
```

Arguments: `passwalk N [CMIN=2] [log2 W=18] [sieve threads]`;
`passwalk_par N [CMIN=2] [log2 W=20] [threads (0 = all)] [log2 chunk=30] [log2 lookback=27] [log2 block=22]`.
The lookback (in numbers) must cover at least W runs, i.e. 2^lookback ≥ W · ln N
(the program refuses otherwise). Pass A needs ~76 bytes per run of chunk +
lookback per thread: on the Mac use smaller chunks (e.g. `... 28 26`); on math1
(751 GB) `./passwalk_par 1e14 3 23 44 31 29` uses ~320 GB. On math1 use 44
threads: pass A is memory-bound and hyperthreads add nothing.

Linux build: `gcc -O3 -march=native -pthread -DUSE_PRIMESIEVE passwalk_par.c -lprimesieve -lm -o passwalk_par`
(threads are pinned to CPUs and allocate their own arrays, for NUMA locality).
`bench_par.c` / `bench_ps.c` time one chunk (built-in sieve, pass A, pass B;
primesieve iterator).
