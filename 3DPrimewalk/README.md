# 3D prime walk

## The walk (cycle R, D)

Start at the origin heading +y, with up = +z. For n = 1, 2, 3, …: if n is prime, first
turn (right at the 1st, 3rd, 5th, … prime; pitch down at the 2nd, 4th, … prime), then
move n units forward. In world axes: step n moves n units in direction
D[π(n) mod 6], with D = (+y, +x, −z, −y, −x, +z).

The path is a chain of straight runs, one per prime: run k covers steps p_k … p_(k+1) − 1
(run 0 is step 1). The heading cycle is the 3D counterpart of rule d's up, right, down,
left. Step n covers the lattice points from its start (excluded) to its end (included);
the origin is not counted (same convention as `../Primewalks`).

## Sequence: steps that cross the earlier path

a(k) = the k-th step n that passes over a lattice point some earlier step already passed over.

3842, 9698, 30475, 49224, 54591, 154283, 190396, 249548, 296777, 312255, 450856, 583281,
610936, 678914, 700377, 704204, 730924, 765315, 888445, 898899, 934963, 1000293, 1080335,
1162957, 1202829, 1235513, 1274146, 1426163, 1487967, 1551979, …

| n ≤ | terms | new in decade | runs (primes) in decade per new term |
|---|---|---|---|
| 10^4 | 2 | 2 | |
| 10^5 | 5 | 3 | |
| 10^6 | 21 | 16 | 4,300 |
| 10^7 | 170 | 149 | 3,900 |
| 10^8 | 934 | 764 | 6,700 |
| 10^9 | 6,094 | 5,160 | 8,700 |
| 10^10 | 39,457 | 33,363 | 12,100 |

All terms up to 10^10 are in `b_crossings_RD_1e10.txt` (b-file format). The step each one
crosses, the point and the two runs are in `crossings_RD_1e10.txt`; `summary_RD_1e10.txt`
is the program's report, including every retrace. (`b_crossings_RD_1e8.txt` and
`crossings_RD_1e8.txt` are the Python results used to validate the C program.)

Up to 10^10:
* 38,829 crossing points; no point is passed three times.
* The two runs at a crossing are close in time: 8 to 665 runs apart, median 10, and 85%
  are within 12. Two runs can only meet if they lie in one plane, which means a signed sum
  of run lengths must vanish exactly. With run length g(2p + g − 1)/2, the size of the
  primes cancels out of that condition only when the gaps balance. So whether a crossing
  happens depends on a short pattern of consecutive prime gaps, which is why crossings are
  local and keep recurring. Their rate per prime slowly falls (last column of the table).
* 65 times the walk retraces part of an earlier run: it comes back along exactly the same
  line in the opposite direction, usually 9 runs later (60 of 65; also 12, 15, 21). Every
  step of a retraced stretch counts, so these give blocks of consecutive terms: 662 steps
  in all, the longest 7469627918–7469627952 (35 steps). The first two are
  82015952–82015960 and 83851442–83851456.
* 34 steps take part in more than one event (two crossings, or a crossing inside a
  retrace), so there are 39,457 terms rather than 38,829 + 662.

Example: a(1) = 3842. Step 3746 (run 522, heading +y) passes over (153729, 51786, −131254),
and step 3842 (run 532, heading −x) passes over the same point.

## Repeated endpoints

Is P(n) = P(m) for some n < m (P(0) = origin included)? `endpoints.c` checks every
endpoint exactly (64-bit fingerprints, then exact coordinates for repeated fingerprints).
None for n ≤ 10^9. Three for n ≤ 10^10 (run took 444 s):

| n | m | point |
|---|---|---|
| 1,771,137,372 | 1,771,137,516 | (63326559897774, 56462375261810, 44938579645900) |
| 3,955,731,192 | 3,955,731,336 | (53080366805037, 109022374376028, −23836224436843) |
| 7,520,103,102 | 7,520,103,246 | (633063207324487, 966106585204989, 17666398435953) |

All three have m − n = 144, and the 8 primes between n and m have gaps
6, 12, 30, 12, 30, 12, 6. So repeated endpoints come from one symmetric prime
constellation. `verify_endpoints.py` re-checks each one independently (Miller–Rabin, π(n)
from the primesieve CLI): the displacement from n to m is (0, 0, 0).

For comparison, rule d in 2D has 10,822 repeated endpoints for n ≤ 10^9, the first being
P(13) = P(45) = (14, 15).

## Files

* `crossings3d.c`: the sequence in C, for any heading cycle whose axes each recur with at
  most two runs in between (all 6-run cycles like R,D qualify). 10^10 takes 19 s and 4.9 GB.
  Build and run:

  ```
  clang -O3 -mcpu=native -I/opt/homebrew/include crossings3d.c -L/opt/homebrew/lib -lprimesieve -o crossings3d
  ./crossings3d 1e10 +y+x-z-y-x+z 0 RD
  ```

  Method, exact with no window: a "c-layer" is the block of runs between two consecutive
  runs along axis c, and all its runs share one value of c. Two runs that meet must lie in
  different c-layers with equal c (two runs of one layer only touch at their shared
  corner). Pass 1 collects every layer value per axis and finds repeats with a radix sort.
  Pass 2 keeps only the runs of repeated layers and tests every pair exactly. The third
  argument splits pass 1 into 2^k parts by a hash of the value, to bound memory for larger N.
* `crossings.py N [CYCLE]`: the same sequence in Python, exact (bucketing plus a sweep).
  It works for any turn cycle, including planar ones. 10^8 takes about 30 s. `R` gives the
  2D rule-d walk, whose first term is 34 (matching a(1) in `../Primewalks`).
* `verify_allpairs.py N [CYCLE]`: tests every pair of runs directly.
* `verify_crossings.py FILE [K]`: re-checks the last 5 events, K random events and the last 3
  retraces of a details file without the walk, from π(m) (primesieve CLI) and Miller–Rabin
  primes between the two steps.
* `endpoints.c`: repeated endpoints for any heading cycle, e.g.
  `./endpoints 1e10 +y+x-z-y-x+z 4`. Build with the same flags as `crossings3d.c`.
* `verify_endpoints.py`: independent check of the three repeated endpoints.
* `index.html`: the interactive viewer. Its **Find crossings** button computes a(k) for
  whatever rule is selected, up to n = 10^7.

## Checks

* `crossings.py` vs `verify_allpairs.py`: identical for R,D up to 6·10^4 and for rule d up
  to 2000.
* `crossings3d.c` vs `crossings.py`: byte-identical b-files for R,D at 10^8 (934 terms,
  both retraces) and for the 12-run cycle R,U,R,D (`+y+x+z-y+x-z-y-x-z+y-x+z`) at 10^7.
  Splitting pass 1 in two gives the same file.
* The 10^10 list starts with exactly the 10^9 list, which starts with the 10^8 Python list.
* `verify_crossings.py crossings_RD_1e10.txt 20`: 28 of 28 events confirmed, including
  crossings near 10^10 and a retrace at 9.1·10^9.
* Viewer vs `crossings.py`: hash-identical list for R,D up to 10^7; for rule d at n ≤ 1995
  the same counts (271 terms, 294 crossing points, 5 retraces).
* `endpoints.c` vs a Python set-based check at 10^6: identical for R,D, rule d and a 1D walk.
