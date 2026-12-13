# gapgap — verifying the Proth–Gilbreath conjecture at sieve speed

Write the primes in a row, then repeatedly replace the row by the absolute differences of
neighbouring entries. The conjecture (Proth 1878, Gilbreath 1958) says every row after the first
starts with 1. With `d_0(n) = p_n` and `d_{k+1}(n) = |d_k(n) − d_k(n+1)|`: `d_k(1) = 1` for all
`k ≥ 1`.

`gilbreath` checks this for all primes below a bound `X` using Odlyzko's 1993 method, and is
built to be run for days, interrupted, resumed, split across machines and audited afterwards.

## Where the record stands

| who | bound | when | G |
|---|---|---|---|
| Killgrove & Ralston | 792,731 | 1959 | |
| Odlyzko | 10^13 | 1993 | 635 |
| Colonna; Plouffe (independently) | 10^14 | Oct 2025 | 693 |
| Colonna | 1.5×10^15 | Mar 2026 | 811 |
| "lilian-miakito" (GitHub, self-published) | 10^16 | 2026 | 969 |
| this code (four DGX Sparks, one Xeon with two GPUs, one MacBook; 9 hours) | 10^16 | 5 Dec 2026 | 969 |
| this code (the same, a Mac Studio and a second MacBook; 44 hours from 0) | 10^17 | 7 Dec 2026 | 1199 |
| this code (the same machines, still running; 103 hours from 0) | 2.4×10^17 | 9 Dec 2026 | 1199 |

The last row is the present bound, raised at every multiple of 10^16; the run goes on toward
10^18 (the target was 10^17 until 6 Dec 2026). `G` is the first row
that consists of a 1 followed only by 0s and 2s. Sources:
[Odlyzko 1993](https://www.ams.org/journals/mcom/1993-61-203/S0025-5718-1993-1182247-7),
[Plouffe, arXiv:2510.06688](https://arxiv.org/abs/2510.06688),
[Colonna's page](https://www.lactamme.polytechnique.fr/descripteurs/GilbreathConjecture.01.Ang.html),
[gilbreath-cpu](https://github.com/lilian-miakito/gilbreath-cpu).

## Method

For `k ≥ 1`, `n ≥ 2` all entries are even; call an entry *bad* if it exceeds 2.

1. `|a − b| ≤ max(a, b)`, so a bad entry always has a bad parent directly above or above-right.
   Bad entries can only drift left, one column per row, and a stretch of a row without bad
   entries stays without them in all later rows.
2. If row `K` starts with 1 and has no bad entry in columns `2..N`, then `d_k(1) = 1` for all
   `k ≤ K + N − 1` (Odlyzko). So it is enough to show that one row is clean up to column `π(X)`.

The number line is cut into *units* (10^11 integers by default). A unit owns the columns of its
primes and proves that they are clean in every row from `G_unit` up to a fixed `KMAX = 2112`,
using `KMAX` primes of lookahead and nothing from other units, so units can run in any order on
any machine. Inside a unit:

- **primes**: [primesieve](https://github.com/kimwalisch/primesieve) (about 83% of the run time);
- **dense phase**: rows 2..128 for every column, 8-bit SIMD, in L1-sized tiles (13%);
- **sparse phase**: only ~1.5% of row 128 is still bad. Each surviving cluster is re-simulated
  exactly in 16 bits on the small window that can influence its descendants, level by level
  (rows 192, 320, 576, 1088, 2112), until the window is clean (4%).

Gaps ≥ 512 (they do not fit a byte after halving) go through an exact 16-bit side path.

## What cannot be skipped, and what can be predicted

No stretch of primes can be left out. The claim for `k ≤ π(X)` rests on one row that is clean in
every column, and whether a column is clean depends on the gaps to its right, all of them up to
the lookahead. Small gaps certify nothing either: half-gaps 1, 1, 4 repeated for ever give the
rows 0 3 3 0 3 3 …, then 3 0 3 3 0 3 …, and stay on the values 0 and 3. These are exactly the
obstructions that theory has isolated. Chase, Hunter and Tao
([arXiv:2607.08712](https://arxiv.org/abs/2607.08712), July 2026) prove the analogue of the
conjecture for the Cramér random model (independent geometric gaps of logarithmic size; an
earlier model with slower growth is in Chase, [arXiv:2005.00530](https://arxiv.org/abs/2005.00530))
and a deterministic criterion: with gaps of Cramér size, the only ways to fail are a long block
of zeros or a very long, shallow block with values in {0, d} for some d ≥ 2. Their hypotheses
speak about the whole array and are, as they say, out of reach for the primes, so the theorem
explains why the computation succeeds but does not shorten it. Nor would a shortcut for the
triangle help much: four fifths of the time is spent finding the primes.

What can be predicted is the depth, within limits. After some thirty rows the array looks like
random bits except near large gaps; near 5×10^16 the fraction of entries above 2 is 23% in row
32, 9.7% in row 64, 2.0% in row 128, 0.41% in row 192 and 0.07% in row 256 (`rowstat`). The
entries that survive deep come from the largest gaps: over all the 2,000,000 units below
2×10^17, the depth `G` of a unit was 0.86 times its largest gap in the median (0.73 to 0.98
for 98% of the units) and never more than 99 above it: 833 in a unit whose largest gap is 734,
and that 833 comes from a still smaller gap, 724 after 122055945250616119 (the next largest
excess is 90: 1008 at a gap of 918 after 97275473426841503). A record of `G` therefore needs
one of the largest gaps of its range, but not the largest: of the nine records between 10^15
and 2×10^17 only the 969 and the 1199 fell at maximal gaps, the others at gaps of 794 to
1120, and in 131 of 200 stretches of 10^15 the deepest unit was not the one with the largest
gap. So the place of the
next record cannot be named in advance. What the maximal gaps do give is a floor: they are
known up to 2^64, and `probe` computes the depth at each of them in a fraction of a second:

| maximal gap | after the prime | local G |
|---|---|---|
| 1132 | 1693182318746371 | 969 |
| 1184 | 43841547845541059 | 1199 |
| 1198 | 55350776431903243 | 439 (a gap of 230 next to it erodes it quickly) |
| 1220 | 80873624627234849 | 1073 |
| 1224 | 203986478517455989 | 969 |
| 1248 | 218034721194214273 | 907 |
| 1272 | 305405826521087869 | 1059 |
| 1328 | 352521223451364323 | 1245 |
| 1356 | 401429925999153707 | 1057 |
| 1370 | 418032645936712127 | 1113 |
| 1442 | 804212830686677669 | 1083 |

This table was written while the fleet was below 3×10^16, where `G` for the whole run was 1103
(at a gap of 1100 after 21475286713974413), with the forecast that it would rise to at least
1199 at 4.38×10^16. It did, to exactly 1199, when a Spark's GPU logged that unit on 6 Dec at
09:24. The maximal gap of 1198 came by the same afternoon, in a unit that is only 662 deep,
and the gap of 1220 on 7 Dec, in a unit exactly as deep as `probe` had said, 1073. Nor did a
gap that is not maximal beat 1199, as the gaps of 1028, 1120 and 1100 had beaten the 969 of the
maximal gap of 1132 (the closest was 1122, at the gap of 1174 after 67777708053772723), so the
depth for the primes below 10^17 is 1199.

On 6 Dec 2026 the target of the run was raised from 10^17 to 10^18, and the rows from 1224 on
were added to the table. The forecast for that stretch: `G` rises to at least 1245 at
3.53×10^17, under the gap of 1328 (`check_depth.py` gives the same 1245, in the column of the
prime 352521223451358109); the other six maximal gaps stay below the present 1199. With no gap
above 1442 below 10^18 and no unit deeper than its largest gap plus 99, a depth beyond about
1540 would be without precedent here, and `KMAX = 2112` still leaves ample room. The first
two of those six gaps were logged on 9 Dec, each in a unit exactly as deep as `probe` had
said: 969 at the gap of 1224 and 907 at the gap of 1248.

## Build and test

```bash
brew install primesieve primecount     # Linux: apt install libprimesieve-dev primecount
make test
```

`make test` checks the SIMD kernels against scalar code and 300 randomly shaped units (random
block sizes, depths, exception thresholds, magnitudes up to 1.7×10^19) against a brute-force
reference. Kernels exist for NEON and AVX2, with a plain C++ fallback.

## Run

```bash
caffeinate -i ./gilbreath run --to 2e15      # all cores; appends to gilbreath.log
./gilbreath report --pi-every 1e13           # what has been proved so far
```

- Ctrl-C stops within a second. Rerunning the same command skips the units already in the log.
- On a laptop the run pauses while on battery and resumes on AC power (an all-core run empties
  a MacBook battery in under an hour); `--allow-battery` overrides.
- Several machines: give each its own range (`--from A --to B`, multiples of the unit) and its
  own `--log`, then concatenate the logs. `report` requires contiguous coverage from 0, flags a
  unit that was computed twice with different results, and prints the final statement only if
  everything checks out. `./status.sh` shows the progress of the remote runs and `./collect.sh`
  fetches their logs, merges them into `logs/all.log` and runs the report.
- While blocks are still open, `./audit_counts.py logs/all.log --step 1e13` checks the prime
  counts of every finished stretch against primecount, also those that do not yet connect to
  0 (`report --pi-every` only follows the prefix from 0).
- For an open-ended extension, `--stride N --offset K` (K = 0..N-1, one per machine) makes N
  machines take every N-th unit of the same range, so the verified prefix advances with the
  frontier instead of in N separate blocks. A faster machine can take several shares:
  `--stride 10 --offset 0,5`.
- Many machines for days: each worker runs `runq.sh NAME`, which works through `queue.NAME`, one
  block (`FROM TO [options]`) per line, with the machine's own options in `opts.NAME`.
  `./plan_queues.py --deploy` on the coordinating machine measures every worker's speed and
  writes the queues: slices of 5×10^15, each cut into one block per worker in proportion to its
  expected speed at that height, so that the blocks of a slice finish together and the bound
  that is verified without a gap moves at the speed of the whole fleet. Planning again later
  keeps what has been started. The coordinating MacBook is a laptop and not one of these
  workers: until 9 Dec 2026 it took whole slices of its own (`queues/queue.mac`, run by
  `./mac_queue.sh` in a terminal), which the planner picked so that it was done with each an
  hour before the others got there, and which the others' queues left out. Then it left the
  run (`MAC_IN_RUN` in the planner), and the others took over its last slice from
  2.691234×10^17, where it had stopped. The queues hold every slice up to the
  target of 10^18, so no worker runs dry if nobody plans for a while; the script's header lists what has to be
  settled before the workers get far above 10^17 (the bucket kernel needs `--gpu-kb 8192` for
  blocks that end above about 4.8×10^17). `./watch_frontier.py 3e16 "2026-12-06 08:00"` waits until a
  bound is reached, a worker needs attention (an error, a rejected GPU unit, a silent log) or
  its hottest sensor reads 100 °C. `./milestone.sh 4e16` then fetches the logs, freezes the
  unit lines below the bound in `logs/verified-4e16.log`, writes the report on exactly that
  file, audits all prime counts against primecount and builds the web pages in `site/` again
  (see "Web pages"). Such bounds are the multiples of 10^16. A full frozen file holds all the
  lines below its bound (3 GB at 10^18), so above 10^17 only the multiples of 5×10^16 get one; at
  the others `milestone.sh` keeps just the lines since the last full file, in
  `logs/step-BOUND.log`, and the report reads the two files one after the other. Checks and web
  pages are the same for both. primecount takes longer the larger the numbers, so above 10^17 the
  audit uses pieces of 10^14 (`--coarse 1e17:1e14`) and the report checks π(x) at every multiple
  of 10^15. (`chain.sh` was the first, fixed
  version of the planning; it took the workers from their blocks below 10^16 to the shared
  range.)
- `--threads N` to leave cores free. `--sieve-kb N` overrides the sieve size (on Apple Silicon
  it is chosen from the performance cores' L2 cache, which primesieve does not see).

Other commands: `unit LO HI [--naive]` (one range with timing, optionally against the
reference), `probe P` (local G around a prime, e.g. at a record gap), `table --to 1e9`
(brute-force G(π(10^j))), `selftest`.

## What is checked on every run

- every entry of row 128 against `H_128[i] ≡ H_1[i] + … + H_1[i+127] (mod 2)`, an identity of
  the iteration that the SIMD code does not know about;
- 16-bit and 8-bit results wherever both exist; every cluster must reappear when re-simulated
  at the next level;
- `report` compares the prime count at unit boundaries with the known π(10^k) and, on request,
  with `primecount`; it also recomputes `d_k(1)` for `k ≤ KMAX+1` directly.

Each log line carries fingerprints of its unit (prime count, sum of primes, sum and bad-count
of row 128). They add up over any partition into units, so two runs with different unit sizes,
machines or implementations can be compared exactly.

## Validation so far

- Odlyzko's Table 2 reproduced in full: G(π(10^k)) = 5, 15, 35, 65, 95, 135, 175, 248, 329, 417,
  481, 635 for k = 2..13 (k ≤ 9 also by brute force), including his two deepest cases (635 at
  the gap of 674 after 7177162611713, 589 at the gap of 652 after 2614941710599).
- All 15 local values on Colonna's page for maximal gaps below 2^64 reproduced by `probe`
  (e.g. 969 at the gap of 1132 after 1693182318746371, 1347 at the gap of 1488).
- All later records on Colonna's page reproduced on the intervals he lists: 701, 744, 773, 788,
  800, 809, 811 (and 806 at the gap of 860 after 1002155489830637).
- [0, 10^12) split into 10 and into 100 units gives identical fingerprints; the same unit
  computed on an M4 Max (clang, primesieve 12.16) and on a DGX Spark (gcc, primesieve 13.0)
  gives identical fingerprints.
- Full run of [0, 10^14): 1000 units, all certified, G = 693, π(10^14) = 3204941750802,
  π(x) equal to primecount at every multiple of 10^13.
- Full run of [0, 10^16) on 5 Dec 2026 (9 hours; four DGX Sparks, a dual Xeon with two RTX
  A5500 and a MacBook Pro for the first 10^14; six GPUs in all): 100,000 units, all certified
  up to row 2112, G = 969. The last row with a term above 2 is row 968, near 1693182318736717,
  at the maximal gap of 1132 after 1693182318746371. The run counted 279238341033925 primes,
  which is π(10^16), and its counts agree with primecount on every piece of 10^13
  (`./audit_counts.py`). 50,250 units came through the GPU path; 116 of them (a random 110
  spread over the five GPU machines, and the six with the largest G), recomputed on an M4 Max
  by the CPU path, are identical in every recorded value
  (`logs/gpu-validation/sample-below-1e16/`). Beyond Colonna's table the running maximum of G
  takes two more values, 818 (near 1620225349901927, at the gap of 794 after 1620225349929287)
  and 969; `probe` gives the same at both places. The 100,000 log lines are frozen in
  `logs/verified-1e16.log`, with the report (`.report.txt`) and the count audit (`.audit.txt`)
  beside it.
- Continued to 1.5×10^16 the same evening (done 21:16): 150,000 units, G still 969,
  414164194620571 primes, which is π(1.5×10^16), counts equal to primecount on every piece of
  10^13, 61,336 units through the GPU path. 1,027 consecutive units from 1.089×10^16 were
  computed twice, by the Sparks and the Xeon (586 of them on a GPU) and by an M4 Max on its
  CPU, with identical results. Frozen in `logs/verified-1.5e16.log`. The deepest place above
  10^16 so far is G = 949 near 11678629605906101.
- Continued to 3×10^16 (done 6 Dec, 05:02; 18 hours from the start at 0): 300,000 units, all
  certified up to row 2112, G = 1103. The run counted 812760276789503 primes, which is
  π(3×10^16), and its counts equal primecount's on every piece of 10^13. The running maximum
  of G takes three more values: 973 (near 16608210365160179, at the gap of 1028 after
  16608210365179331), 1073 (near 19182559946208577, at the gap of 1120 after
  19182559946240569) and 1103 (near 21475286713955989, at the gap of 1100 after
  21475286713974413); none of the three gaps is a maximal gap, and `probe` gives the same
  depth at each. 149,028 of the 300,000 recorded units came through a GPU path. The count
  audit of that morning also covers the blocks then running above 3×10^16: 317,102 units in
  all, among them 37,305 from the bucket kernel of the NVIDIA GPUs and more than 23,000 from
  the split sieve of the Apple GPUs. The second pass of an M4 Max over [1.089×10^16,
  1.15×10^16) ended after 6,100 units, 3,618 of which a GPU had computed the first time, all
  identical. Frozen in `logs/verified-3e16.log`, with report and audit beside it;
  `./audit_counts.py --cache logs/pi_cache.txt` keeps primecount's values, so that the next
  audit computes only the new ones.
- Continued to 4×10^16 (6 Dec, 08:40): 400,000 units, G still 1103, 1075292778753150 primes,
  which is π(4×10^16), counts equal to primecount's on every piece of 10^13 (413,552 units
  audited in all, 240,347 of them from a GPU path). The deepest place between 3×10^16 and
  4×10^16 is G = 1037 near 31068473876462437, at the gap of 1122 after 31068473876462989.
  Frozen in `logs/verified-4e16.log`.
- Continued to 5×10^16 (6 Dec, 12:43; 26 hours from the start at 0): 500,000 units, all
  certified up to row 2112, G = 1199. The run counted 1336094767763971 primes, which is
  π(5×10^16), and its counts equal primecount's on every piece of 10^13 (519,305 units audited
  in all, 321,166 of them from a GPU path). The record rose once, at 09:24, in the unit with
  the maximal gap of 1184 after 43841547845541059: the last row with a term above 2 is row
  1198, near 43841547845502503, which is the depth `probe` had given for that gap in advance
  (see "What cannot be skipped"). The third deepest place of the run is new as well: G = 1102
  near 42491913045453983, at the gap of 1058 after 42491913045456131, not a maximal gap. Both
  units came from a Spark's GPU with the bucket kernel; recomputed by the CPU path of an M4
  Max they are identical in every recorded value
  (`logs/gpu-validation/buckets/records-5e16.*`). Frozen in `logs/verified-5e16.log`.
- Continued to 6×10^16 (6 Dec, 16:48; 30 hours from the start at 0): 600,000 units, G still
  1199, 1595534099589274 primes, which is π(6×10^16), counts equal to primecount's on every
  piece of 10^13 (627,310 units audited in all, 403,783 of them from a GPU path). The maximal
  gap of 1198 after 55350776431903243 lies in this stretch; its unit is 662 deep, and that at
  another place (`probe` had given 439 at the gap itself). The deepest place between 5×10^16
  and 6×10^16 is G = 1073 near 58904398834817531, at the gap of 1160 after 58904398834827743,
  not a maximal gap. Its unit came from a Spark's GPU; recomputed by the CPU path, with the
  program built from the published source archive, it is identical in every recorded value
  (`logs/gpu-validation/buckets/records-6e16.*`). Frozen in `logs/verified-6e16.log`.
- Continued to 7×10^16 (6 Dec, 20:57; 34 hours from the start at 0): 700,000 units, G still
  1199, 1853851099626620 primes, which is π(7×10^16), counts equal to primecount's on every
  piece of 10^13 (734,111 units audited in all, 485,591 of them from a GPU path). The second
  deepest place of the run is new: G = 1122 near 67777708053743147, at the gap of 1174 after
  67777708053772723, not a maximal gap. Its unit came from a Spark's GPU; recomputed by the
  CPU path it is identical in every recorded value
  (`logs/gpu-validation/buckets/records-7e16.*`). Frozen in `logs/verified-7e16.log`.
- Continued to 8×10^16 (7 Dec, 01:02; 38 hours from the start at 0): 800,000 units, G still
  1199, 2111215026220444 primes, which is π(8×10^16), counts equal to primecount's on every
  piece of 10^13 (840,271 units audited in all, 566,846 of them from a GPU path). The deepest
  place between 7×10^16 and 8×10^16 is G = 1077 near 74224828152965683, at the gap of 1158
  after 74224828152967109, not a maximal gap; its unit came from a Spark's GPU and is
  identical when recomputed by the CPU path (`logs/gpu-validation/buckets/records-8e16.*`).
  Frozen in `logs/verified-8e16.log`.
- Continued to 9×10^16 (7 Dec, 05:13; 42 hours from the start at 0): 900,000 units, G still
  1199, 2367751438410550 primes, which is π(9×10^16), counts equal to primecount's on every
  piece of 10^13 (947,978 units audited in all, 649,485 of them from a GPU path). The maximal
  gap of 1220 after 80873624627234849 lies in this stretch, and its unit is the deepest between
  8×10^16 and 9×10^16: G = 1073 near 80873624627234359, the depth `probe` had given in advance.
  That unit came from one of the Xeon's RTX A5500 cards and is identical when recomputed by the
  CPU path (`logs/gpu-validation/buckets/records-9e16.*`). Frozen in `logs/verified-9e16.log`.
- Reached 10^17, the first target of the run (7 Dec, 07:19; 44 hours from the start at 0):
  1,000,000 units, all certified up to row 2112, G = 1199. The run counted 2623557157654233
  primes, which is π(10^17), and its counts equal primecount's on every piece of 10^13
  (1,001,162 units audited in all, 690,235 of them from a GPU path). The deepest place between
  9×10^16 and 10^17 is G = 1055 near 98478363965745493, at the gap of 1110 after
  98478363965750941, not a maximal gap; its unit came from the MacBook's own GPU (the Metal split
  sieve, in the MacBook's block [9.5×10^16, 10^17)) and is identical when recomputed by the CPU
  path (`logs/gpu-validation/buckets/records-1e17.*`). Frozen in `logs/verified-1e17.log`. The
  run goes on to 10^18.
- Continued to 1.5×10^17 (8 Dec, 04:36; 65 hours from the start at 0): 1,500,000 units, all
  certified up to row 2112, G still 1199. The run counted 3893882469583623 primes, which is
  π(1.5×10^17), and its counts equal primecount's on every piece of 10^13 below 10^17 and of
  10^14 above (1,534,145 units audited in all, 1,098,287 of them from a GPU path). The steps at
  1.1, 1.2, 1.3 and 1.4×10^17 were checked in the same way, with nothing wrong, and are kept in
  `logs/step-*.log`. The deepest unit of each stretch of 10^16 above 10^17 was recomputed by the
  CPU path, each identical (`logs/gpu-validation/buckets/records-1.1e17.*` to
  `records-1.5e17.*`). The deepest of them is G = 1077 near 100933315572669883, at the gap of
  1062 after 100933315572686567; between 1.4×10^17 and 1.5×10^17 the deepest is G = 1025 near
  149604423673264717, at the gap of 1020 after 149604423673302473, from one of the Xeon's A5500
  cards. Frozen in `logs/verified-1.5e17.log`.
- Continued to 2×10^17 (9 Dec, 00:13; 85 hours from the start at 0): 2,000,000 units, all
  certified up to row 2112, G still 1199. The run counted 5153329362645908 primes, which is
  π(2×10^17), and its counts equal primecount's on every piece of 10^13 below 10^17 and of
  10^14 above (2,015,077 units audited in all, 1,465,839 of them from a GPU path). The steps at
  1.6, 1.7, 1.8 and 1.9×10^17 were checked in the same way, with nothing wrong, and are kept in
  `logs/step-*.log`. In each stretch of 10^16 above 1.5×10^17 the deepest GPU unit was
  recomputed by the CPU path, and so was the deepest unit where it came from a CPU thread (in
  three of the five), each identical (`logs/gpu-validation/buckets/records-1.6e17.*` to
  `records-2e17.*`, `deepest-*.*`). The deepest place between 1.5×10^17 and 2×10^17 is
  G = 1121, at the gap of 1104 after 192108685942802347, not a maximal gap, from a CPU thread
  of one of the Sparks: the deepest above 10^17 and the third deepest of the run, after 1199
  and 1122. Frozen in `logs/verified-2e17.log`.

## Web pages

`./make_site.py` builds a small static site in `site/` from the latest frozen record
(`logs/verified-BOUND.log`, or above 10^17 also the last such file followed by
`logs/step-BOUND.log`, with its report and audit): the conjecture and what is known about
it with the present bound of the search, how the search works and what was optimized, a
verification page with the data, and the related OEIS entries with their state. The folder
needs nothing from other hosts and can be copied to a web server as it is:

```bash
./make_site.py                                    # also run by milestone.sh after every audit
rsync -av --delete site/ HOST:/var/www/gilbreath/
```

- The text of the pages is in `site_src/*.html`, the numbers are filled in from the logs. The
  page about OEIS is written by hand: when the entries change, bring `site_src/oeis.html` and
  `OEIS_READ` in `make_site.py` up to date.
- Published data (`site/data/`, with `SHA256SUMS`): the unit lines in files of 10^16 numbers
  (7 MB each, gzip), π(x) at every multiple of 10^13, the places where the depth grows, a
  summary per 10^15, the report and the audit.
- `site/files/check_depth.py` recomputes the depth near a prime from the primes alone (Python,
  no packages, a second per place) and `check_log.py` checks the unit lines for completeness
  and against the table of π(x). The build runs both on what it publishes and stops if a depth
  record is not reproduced by `check_depth.py` and by `probe`, or a prime count differs from
  primecount's. Both are under the MIT licence, with the notice in the file.
- The program's source is published with it, as `site/files/gapgap-source.tar.gz` (`SOURCE_FILES`
  in the script; `--no-source` leaves it out): see "Published source and licence" below. The
  build unpacks that archive in an empty folder, compiles it, runs the kernel test, recomputes
  the unit with the deepest place on one core and stops unless every result equals the
  published line (a minute, and only when the source or that unit has changed).
- `AUTHOR` at the top of the script is the name in the footer.
- Preview: `python3 -m http.server 8765 --directory site`.

## Speed

| machine | at 10^15 | note |
|---|---|---|
| Apple M4 Max, 14 threads | 3.8×10^10 integers/s | 8.7 ns per prime on one performance core; primes below 10^13 take 3.4 minutes |
| NVIDIA DGX Spark, 20 ARM cores | 4.5×10^10 integers/s | primesieve's default sieve size is best there; four of them together run at about 1.9×10^11 integers/s |
| NVIDIA DGX Spark, 20 ARM cores and its GB10 GPU | 1.2×10^11 integers/s | CPU path and GPU path side by side, see "GPU path" below; 0.9×10^11 at 10^16, 0.72×10^11 at 2.4×10^16 |
| The same with the bucket kernel (6 Dec 2026) | 1.03×10^11 integers/s at 2.4×10^16 | with `--gpu-async` 0.75 units of 10^11 per second from the GPU (1.33 s each), 0.28 from the 20 CPU threads |
| Dual Xeon Gold 6226R (64 threads), x86-64 | 4.7×10^10 integers/s at 2×10^16 | first x86 machine; AVX2 kernels; primesieve built by hand (no cmake) |
| The same with 2× RTX A5500 | 9×10^10 integers/s at 2×10^16, about 1.0×10^11 with `--gpu-async` | one process per card (`CUDA_VISIBLE_DEVICES`); an A5500 needs 3.3 s per unit with page-locked host arrays (4.5 s without), a GB10 2.1 s |
| The same with the bucket kernel (6 Dec 2026) | 1.66×10^11 integers/s at 2.6×10^16 | an A5500 needs 1.6 s per unit: 8192 instead of 65536 primes for CUDASieve's block sieve, buckets for the large ones, and the copy to the host overlapping the next sieve |

## Split sieve on Apple Silicon (Metal)

Near 10^17 about four fifths of the time of both paths is plain prime sieving, and within the
sieve the cost is lopsided. On one CPU core a unit of 10^11 at 5×10^16 takes 36 s to sieve, but
sieving it with the primes below 3×10^5 alone takes 6 to 9 s: the large sieving primes, each of
which hits a cache-sized segment rarely, cost a CPU the rest. A GPU is the opposite. An Apple GPU
runs CUDASieve's block sieve for small primes five to eight times slower than a Spark's GB10,
but its kernel for the large primes as fast (0.6 to 1.0 ms per pass of 2^26 numbers).

`gilbreath-metal` (`make -C gpu/metal`, [gpu/metal/gilbreath_metal.mm](gpu/metal/gilbreath_metal.mm))
therefore splits the sieve by prime size, on machines where CPU and GPU share their memory:

- CPU threads sieve the unit with the primes below 39,023 in cache-sized segments (wheel 30,
  one byte per 30 numbers);
- the GPU crosses off the multiples of all larger primes (CUDASieve's large-prime kernel,
  re-written in Metal) into a second byte array, at the same time;
- the two arrays are merged and counted (NEON), turned into the row of half-gaps (a
  branch-light bit scan) and into row 128 (the kernels of the CPU path) by CPU threads, and
  `Worker::run_arrays` checks and finishes the unit exactly as for the CUDA path.

It implements the same interface as the CUDA backend, so `run --gpu`, `unit --gpu` and
`gpu/pipe_test` work unchanged. `--gpu-async` keeps two sets of buffers and makes the rows of
one unit while the next is sieved (35 GB; worth it where the GPU is the limit, as on a Mac
Studio). `GILBREATH_METAL_THREADS` sets the helper threads (default: all cores but four).

| machine | CPU only | split sieve | |
|---|---|---|---|
| MacBook Pro M4 Max (10+4 cores, 36 GB), at 9.6×10^16 | 3.0×10^10 integers/s | 4.3×10^10 | 2.2 s per unit in the pipeline; the CPU is the limit |
| Mac Studio M2 Ultra (16+8 cores, 64 GB), at 2.6×10^16 | 4.7×10^10 | 7.1×10^10 | `--gpu-async`, 1.5 s per unit in the pipeline; the GPU is the limit, ten CPU workers use the rest |
| MacBook Pro M5 Pro (18 cores, 64 GB), at 2.5×10^16 | 4.0×10^10 | 5.7×10^10 | `--gpu-async`, 1.6 s per unit in the pipeline |

Per unit the CPU side costs about 17 core-seconds (small-prime sieve 7, gaps 3, row 128 4,
the host's checks and sparse phase 2) instead of 36 for the CPU path, and the GPU 0.9 s at
2×10^16 and 1.4 s at 10^17 on an M4 Max.

Validated: `pipe_test random` (every byte of both rows, counts, sums and exceptions against
primesieve and the CPU kernels) on more than 700 random units on the three machines, in both
modes; six full-size units byte for byte; then trials on each machine with their own logs, 984
units in all (861 through the pipeline): every one passed the host's checks, the prime counts
of 493 of them are primecount's, and 24 were recomputed by the CPU path with identical results
(`logs/gpu-validation/metal/`).
[gpu/metal/msieve.mm](gpu/metal/msieve.mm) and [hsieve.mm](gpu/metal/hsieve.mm) are the two
prototypes behind it (the whole sieve on the GPU, and the split), each checked bit for bit
against primesieve.

The split does not suit a Spark. Its CPU half alone ([gpu/split/cpu_bench.cpp](gpu/split/cpu_bench.cpp),
the same code without a GPU: small-prime sieve, merge, gaps and row 128 on a real unit, the
GPU's part replaced by primesieve's primes) costs 38 CPU seconds per unit there at 3×10^16 and
40 at 9×10^16, against 18 on an M4 Max: more than half of the 67 that a whole CPU unit costs a
Spark, to save the GB10 about a quarter of its work. What helps the NVIDIA machines instead is
below ("Buckets for the large primes").

## GPU notes (measured on the Spark's GB10, CUDA 13)

[CUDASieve](https://github.com/curtisseizert/CUDASieve) (GPL-3) builds for `sm_121` after
replacing one x86 `lzcnt` instruction, and its counts agree with primesieve. Counting primes in
[10^15, 10^15 + 10^11] takes 1.64 s of kernel time (6.1×10^10 integers/s). Its
`getDevicePrimes` API is only 2.5–3×10^10 integers/s ([gpu/gpu_probe.cu](gpu/gpu_probe.cu)),
slower than the same box's CPUs, so a GPU pipeline has to take the raw sieve bitmap and do the
gap extraction and the 127 dense rows on the device, leaving only the sparse phase to the host.

Where the time goes near 5×10^16 (measured 5 Dec 2026 with production paused): on one CPU
core 82% of a unit is primesieve (as much as primesieve needs just to count the primes), 9% the
127 dense rows and 4% the sparse phase; on the GB10 the sieve is 1.9 of 2.3 s per unit. On a
Spark the two sieves share the memory bus and are bound by it. Next to the GPU pipeline alone
a CPU thread needs 45 to 60% more CPU time for the same work, all of it in the sieve; next to
19 other CPU threads alone only 7% more. Tried without gain: huge pages for malloc, primesieve
sieve sizes from 64 KiB to 2 MiB, CUDASieve's big sieve at 8192 kb in production (2% slower
at 1.75×10^16, although faster on an idle machine), and a variant of its large-prime kernel
that does not rewrite the countdown of primes that do not hit (bit-identical, same speed).
The large-prime kernel alone needs 0.82 ms per pass of 2^26 numbers on the GB10 at 2×10^16
and 1.32 ms at 10^17; an M4 Max, with more memory bandwidth, 0.58 and 0.95 ms.

### Buckets for the large primes (6 Dec 2026)

CUDASieve's kernel for the large primes (`bigSieveLg`) starts one thread per sieving prime in
every iteration of 2^26 numbers; near 10^17 that is 17 million threads, of which 4 million find
a multiple to cross off. Timed alone on a GB10 at 10^17 ([gpu/lg_bench.cu](gpu/lg_bench.cu)):
1.21 ms per iteration; the bare look at every prime's countdown is 0.16 to 0.29 ms of that, the
rest is the work of the primes that hit, bound by the memory traffic of three state arrays
that are touched all over. Making each thread look at 4 to 64 primes is slower (1.4 to 5.8
ms): what a GPU thread does one after the other it does not do in parallel.

The classical remedy from CPU sieves works: buckets ordered by time. The primes with 6p >
one iteration (at most a few multiples per iteration, usually none) are kept as 64-bit entries
(prime, offset and wheel index) in one bucket per future iteration; an iteration reads its own
bucket front to back, crosses off and appends each prime to the bucket of the iteration of
its next multiple. Threads and memory traffic are then proportional to the multiples. On a GPU
the appending is the difficulty: one `atomicAdd` per entry on the 32 bucket counters is slower
than CUDASieve's kernel (1.8 ms), because they all want the same few words. Counting a block's
entries per target bucket in shared memory first, and reserving the slots with one `atomicAdd`
per block and bucket, gives 0.37 ms per iteration instead of 1.21 at 10^17 and 0.33 instead of
0.79 at 3×10^16, for the same bits.

With the large primes cheap, CUDASieve's block sieve for the small ones (`bigSieveSm`) shows:
it pays a 64-bit modulo per prime and 32 kb block, and with its 65536 primes it takes an RTX
A5500 1.9 s per unit (a GB10 0.46 s). Given 8192 primes it takes 0.74 s (0.22 s), and the
primes between, which have a multiple in every iteration, cost 0.31 s (0.38 s) with one thread
each. Both changes are in [gpu/cudasieve-bitmap.patch](gpu/cudasieve-bitmap.patch)
(`bitmapSetBuckets`, `bitmapSetSmallPrimes`) and are the default of `--gpu`:

| whole bitmap sieve of 10^11 numbers, 4096 kb | CUDASieve's kernels | buckets, 8192 small primes |
|---|---|---|
| GB10 at 3×10^16 | 1.64 s | 0.91 s |
| GB10 at 10^17 | 2.31 s | 0.96 s |
| RTX A5500 at 3×10^16 | 2.48 s | 1.30 s |
| RTX A5500 at 10^17 | 2.71 s | 1.36 s |

The kernel's order of work is not deterministic (which thread gets which slot), its result is:
a bucket is a set. Validated:

- `bitmap_test buckets` compares the bitmap bit for bit with the one of CUDASieve's own kernels
  and its prime count with primesieve's on random ranges in eleven configurations (heights
  2×10^13 to 2^62, big sieves of 1024 to 16384 kb, 1024 to 65536 small primes, 4 to 64 buckets,
  ranges of 1 to 700 iterations): 1,110 ranges and 7×10^12 numbers on the four GB10s, 282 ranges
  on an A5500, all equal;
- `pipe_test random`, the whole pipeline against CPU code byte for byte: 960 units on the five
  machines, 140 of them with the overlapped copy; three full units at 3×10^16, 6×10^16 and
  10^17 on a GB10 and four of 4×10^10 numbers with the overlapped copy on an A5500;
- in production, each of the six GPUs first ran with `--gpu-verify`, where every unit is sieved
  a second time by CUDASieve's own kernels with a big sieve twice as large and compared: 1,565
  units, no difference;
- 44 units of the new build recomputed by the CPU path with identical results: 16 from a Spark,
  16 from the A5500 and 12 from a Spark with the overlapped copy
  (`logs/gpu-validation/buckets/`);
- the prime counts of its first 37,305 production units (six GPUs, 02:05 to 05:06 on 6 Dec,
  between 2.27×10^16 and 3.45×10^16) lie in pieces of 10^13 that primecount confirms
  (`logs/verified-3e16.audit.txt`).

On Apple GPUs the same kernel (ported to Metal, thread groups in place of blocks) is 13 to 20%
slower than the one-thread-per-prime kernel on an M2 Ultra, so the Metal backend keeps the latter.

## GPU path (NVIDIA, CUDA 13)

`gilbreath-gpu` is the same program with a second way to compute a unit. On the device,
CUDASieve's big-sieve kernels, and a bucket kernel for the largest primes, cross off the
composites of the whole unit in a bitmap, through an entry point added by
[gpu/cudasieve-bitmap.patch](gpu/cudasieve-bitmap.patch). Three kernels in
[gpu/gilbreath_gpu.cu](gpu/gilbreath_gpu.cu) then count the primes, write the row of half-gaps
(one byte per prime) and compute row 128 from it. Both rows are copied to the host, where a
thread runs the unchanged parity check, exception patch and sparse phase on them
(`Worker::run_arrays`). The log line of such a unit has the usual fields and ends in `via=gpu`.

Build on the machine with the GPU (paths as on the Sparks; the variables are in `gpu/Makefile`):

```bash
git clone https://github.com/curtisseizert/CUDASieve ~/gapgap/deps/CUDASieve
git -C ~/gapgap/deps/CUDASieve apply $PWD/gpu/cudasieve-bitmap.patch
make -C gpu cudasieve     # the patched library
make -C gpu               # ./gilbreath-gpu, gpu/bitmap_test, gpu/pipe_test
make -C gpu check         # bitmap, gaps and row 128 against primesieve and CPU code
```

Use:

```bash
./gilbreath-gpu run --gpu --from 2.75e15 --to 5.3e15 --log gpu.log
./gilbreath-gpu unit 2.75e15 2.7501e15 --gpu
```

- `--gpu` adds one thread that feeds the GPU and `--gpu-host N` threads (default 2) for the host
  part of its units, next to the `--threads` CPU workers. All take units from the same queue,
  so a log can be continued with or without `--gpu`. The GPU takes only units that start at
  2^40 or above. Units of 10^11 at 10^15 need 11.5 GiB of device memory and 17 GiB of host memory.
- `--gpu-async`, for a GPU with memory of its own: the host arrays are page-locked and each
  unit's copy to the host is started without waiting for it. On an RTX A5500 the copy of the
  two rows (5 GiB) through ordinary memory took 4 s per unit in a test, more than the sieve;
  page-locked it takes 0.6 s. Since 6 Dec 2026 the copy really overlaps the next sieve (the
  bitmap path waits for its own two streams, no longer for the whole device). On a Spark the
  copy is only 0.1 s, but with the sieve down to 0.9 s the option pays there too: the GPU's
  share rose from 0.70 to 0.75 units per second in production. Validated on the A5500: `pipe_test random 80 --async`
  and three full units byte for byte against CPU code, then 167 production units, of which
  the 87 GPU units have primecount's prime counts and eight were recomputed by the CPU path
  on an M4 Max with identical results (`logs/gpu-validation/a5500-async/`).
- `--gpu-kb N` sets CUDASieve's big sieve (default 4096). Alone on a GB10, 8192 is 2% faster at
  2×10^16 and 10% at 10^17; in production at 1.75×10^16, next to 20 busy CPU threads, it was
  2% slower than 4096. On an A5500 4096 is best at every height tried. Above 4.8×10^17 the
  larger sieve is needed for another reason: the bucket kernel keeps 64 buckets at most, which
  is enough only while the largest sieving prime is below 62/6 iterations of the big sieve.
  With 4096 kb that holds for runs that end below 4.8088×10^17; above, the scan kernel takes
  over by itself (same bitmap, a unit every 3 to 5 s on a GB10 at 10^18 instead of 1 to 2 s).
  With `--gpu-kb 8192` the buckets work up to 1.9×10^18. Three units just below 10^18 gave
  identical lines with the scan kernel at 4096 kb, with the buckets at 8192 kb, and with the
  overlapping copy on top, and the last of them equals the CPU path's line
  (`logs/gpu-validation/above-1e17/`). `plan_queues.py` puts the option on the queue lines of
  the NVIDIA workers for blocks that end above 4.8×10^17.
- `--gpu-scan` sieves the large primes with CUDASieve's own kernel instead of the buckets, and
  `--gpu-small N` gives CUDASieve's block sieve the first N sieving primes (default 8192; from
  8192 to 32768 it makes no difference on a GB10, on an A5500 4096 and 8192 are best).
- `--gpu-verify` sieves every GPU unit a second time with a big sieve twice as large and with
  CUDASieve's own kernels (other segment boundaries, no buckets) and accepts it only if both
  sieves give the same number of primes in every block of 16384 numbers and the same sum of
  primes. It costs more than half of the GPU's speed.
- Checked on the host for every GPU unit: the device's prime count, sum of primes and last
  prime of the stream (all three taken from the bitmap) against the same numbers rebuilt from
  the row of gaps; a checksum of row 128; row 128 itself by the parity identity and by
  recomputing 1.6% of it; and at start-up CUDASieve's list of sieving primes against primesieve.
  A unit that fails any check is dropped, a `# gpu` comment goes to the log, and a CPU thread
  computes it. Three device failures in a row switch the GPU path off.
- `selftest` covers the host part on any machine, without a GPU, including damaged input.
  Setting `GILBREATH_GPU_TEST_FAULT=n` damages the n-th GPU unit of a run on purpose, to see it
  rejected and recomputed. `gpu/compare_logs.py A.log B.log` compares the units two logs have
  in common, and `gpu/confirm_counts.py LOG --only-gpu` confirms the prime count of every GPU
  unit with primecount.
- `gilbreath-gpu` links CUDASieve and can therefore only be passed on under the GPL-3.0. The
  CPU build does not use it.

Validated on a DGX Spark: 252 units between 10^15 and 10^16 (80 each from 2.75×10^15, 5.3×10^15
and 7.7×10^15, and 6 each at 10^15 and just below 10^16 with `--gpu-verify`) and 10 at 10^14
came out of the GPU path with every result equal to the CPU path's (`primes`, `first`, `last`,
`maxgap`, `maxgap_p`, `lastbad`, `ok`, `psum`, `sumD`, `badD`, `exc1`, `excD`), and primecount
confirms each of the 262 prime counts. `lastbad_p` differs by design: the GPU path reports the
prime of the column itself, the CPU path a prime shortly before it (here up to 37,000 smaller).

Speed on a DGX Spark (GB10, units of 10^11). The device needs 1.25 s per unit at 10^15, 1.6 s
at 5×10^15, 1.8 s at 10^16 and 3.0 s at 10^17 (at 10^15: sieve 0.88 s, count 0.04 s, gaps 0.05 s,
row 128 with its checksum 0.18 s, copy to the host 0.10 s), and the host part of a unit takes
about 1.6 thread-seconds; the CPU path takes about 40. Measured on one Spark whose 20 CPU
threads stayed busy with a CPU-only run near 5×10^14 while the GPU path ran next to them as a
second process (integers per second):

| GPU path working at | GPU path | the 20 CPU threads meanwhile | together | |
|---|---|---|---|---|
| (off) | | 5.3×10^10 | 5.3×10^10 | |
| 10^15, 3 host threads | 7.9×10^10 | 4.2×10^10 | 1.21×10^11 | 2.3× |
| 5×10^15 | 6.2×10^10 | 3.9×10^10 | 1.02×10^11 | 1.9× |
| 9.9×10^15 | 5.4×10^10 | 3.7×10^10 | 9.1×10^10 | 1.7× |
| 5×10^15 with `--gpu-verify` | 3.2×10^10 | 4.1×10^10 | 7.3×10^10 | 1.4× |

The CPU threads lose 20 to 30% while the GPU works. They lose 20% even when the GPU pipeline
runs without any host thread, with every core still at its maximum frequency, so the likely
cause is the memory traffic of the device (the bitmap, the two rows and their copies are tens
of GB per unit, in the memory the CPUs use too). A single `run --gpu --threads 20` and other
thread counts have not been timed yet. Kernels that write to pinned host memory instead of
device memory ("zero copy") were 7 times slower.

## Published source and licence

The archive on the web pages (`gapgap-source.tar.gz`) holds the program, its tests and the two
GPU paths. The scripts named under "Run" that drive several machines (`runq.sh`,
`plan_queues.py`, `status.sh`, `collect.sh`, `watch_frontier.py`, `milestone.sh`), the builder of
the web pages and the `logs/` folder belong to the working copy and are not in it. To check a
published line, compute its unit and compare:

```bash
make test
./gilbreath run --from 43841500000000000 --to 43841600000000000 --log one.log
gzip -dc units-04e16.log.gz > published.log
python3 gpu/compare_logs.py one.log published.log
```

`make_site.py` does exactly this with every new version of the archive, in an empty folder, before
it publishes it. On 6 Dec 2026 the archive was also built from a clean copy on a DGX Spark (Linux
aarch64, g++ 13, NEON kernels) and on the dual Xeon (x86-64, g++ 15, AVX2 kernels): the same
results for this unit on all three (`logs/source-check/`).

The archive against what runs, compared on every machine the same day: the four Sparks and the
Xeon run builds of exactly these files (made on 6 Dec between 02:08 and 02:19), with CUDASieve at
upstream commit 53433f4 plus `gpu/cudasieve-bitmap.patch`. The three Macs run the Metal build of
00:40, whose `gilbreath.cpp` and `gpu/gilbreath_gpu.h` do not have the options `--gpu-scan` and
`--gpu-small` of the NVIDIA path yet (17 and 11 lines, nothing the Metal path uses); with those
two files put back, the archive compiles to the MacBook's running program byte for byte. Units
logged before these builds came from earlier versions (CPU only at first, then the GPU path
with CUDASieve's own kernels); the count audit, the units computed twice and the samples under
"Validation so far" tie them to the present one.

Licence (the author's choice of 6 Dec 2026): everything outside `gpu/` is under the MIT licence
(`LICENSE`). The folder `gpu/` is under the GNU General Public License, version 3
(`gpu/COPYING`), because it is tied to [CUDASieve](https://github.com/curtisseizert/CUDASieve),
which is under that licence: `gpu/cudasieve-bitmap.patch` changes it, the Metal sources
(`gpu/metal/*.mm`) and `gpu/lg_bench.cu` contain kernels re-written from it, and the CUDA
sources call it. The programs built with that folder (`gilbreath-gpu`, `gilbreath-metal`) can
therefore only be passed on under the GPL. The CPU build (`make`) uses nothing from `gpu/`; it
needs only primesieve (BSD 2-clause).
