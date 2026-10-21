# A348791 extension notes

A348791: a(n) = smallest prime that is the sum of a prime number of consecutive
primes in exactly n ways.

## New term

a(8) = 305110973551 (= 101703657821 + ... , exhaustive search of all values < 10^12)

The 8 representations (k = number of consecutive primes, first .. last prime):

| k     | first prime  | last prime   |
|-------|--------------|--------------|
| 3     | 101703657821 | 101703657871 |
| 13    | 23470074739  | 23470075043  |
| 239   | 1276612607   | 1276617457   |
| 439   | 695008969    | 695017963    |
| 607   | 502648019    | 502659853    |
| 1093  | 279139447    | 279160517    |
| 10301 | 29530799     | 29707747     |
| 11287 | 26935687     | 27128323     |

Found by `a348791.c` (all values < 10^12), re-found by `a348791b.c`, and
confirmed by `verify.c`, which shares no code with the search (primes straight
from primesieve, every window straddling v/k checked for every prime k).

No prime < 10^12 has 9 or more representations.

## a(9) = 181441006950523

Found by the GPU program (atom1, segment 9480 of [10^14, 10^15) in steps of 2^33),
confirmed prime (sympy) with exactly 9 representations by `verify2.c`:

| k      | first prime    | last prime     |
|--------|----------------|----------------|
| 3      | 60480335650153 | 60480335650187 |
| 7      | 25920143849993 | 25920143850179 |
| 59     | 3075271303483  | 3075271305013  |
| 439    | 413305249237   | 413305260763   |
| 449    | 404100232267   | 404100244039   |
| 1459   | 124359822247   | 124359858773   |
| 3631   | 49969939307    | 49970026607    |
| 3701   | 49024814261    | 49024905929    |
| 163621 | 1107209689     | 1110613697     |

Minimality: every value below it is covered by the runs listed under "Search for
a(9)" (CPU below 10^14, GPU even/odd segments from 10^14), none of which found a
count >= 9 below it.

## Probable error in a(0)

The entry lists a(0) = 1, but 1 is not prime. The smallest prime with no
representation is 2 (the smallest such sum is 2+3 = 5), so a(0) should be 2.
The 1 looks carried over from A348790 (smallest *number*), where a(0) = 1 is
correct.

## Method

Every odd sum comes from an odd number k of odd primes, apart from 5 = 2+3
(k = 2). For each odd prime k, a sliding window over consecutive odd primes
counts hits per odd value in segments of 2^22. Only values with count >= T are
tested for primality (deterministic Miller-Rabin).

- `a348791.c`: stores gaps of all primes up to N/3 (~13 GB at N = 10^12).
- `a348791b.c`: k < 1000 stream primes from primesieve iterators; k >= 1000 use
  a stored table of primes up to N/1000 (~5 GB at N = 10^14). Gives the same
  per-count totals with K1 = 3, 100 and 10^6 on [0, 3*10^9), and reproduces
  a(1)..a(7).

Per-count totals of primes < 3*10^9: c1 29084727, c2 3615507, c3 286942,
c4 16498, c5 706, c6 19, c7 1.

## Search for a(9)

CPU program (`a348791b`, T = 9), nothing with count >= 9 so far:

- [10^12, 23867605454848): this Mac (14 threads), ranges 0-461 of 990,
  `run_mac_1e12_5e13.log`. The process (pid 69138) is paused with SIGSTOP at the
  user's request; the rest of its range was moved to atom2, so it is redundant.
- [23867605454848, 5*10^13): atom2 (jbs@10.1.30.37, Grace CPU, 20 threads),
  `~/A348791/run_atom2_2.387e13_5e13.log` (done, t = 3676 s, no count >= 9)
- [5*10^13, 10^14): studio (M2 Ultra, 24 threads), `~/A348791/run_studio_5e13_1e14.log`
  (done, t = 4552 s, no count >= 9)

GPU program (`a348791_gpu`, T = 7), [10^14, 10^15) split by segment parity:
atom1 (jbs@10.1.30.36) even segments, `~/A348791/run_gpu_1e14_1e15_p0.log`;
atom2 odd segments, `~/A348791/run_gpu_1e14_1e15_p1.log`. Segments 0..9480 (both
parities) cover [10^14, 181441169866752) with no count >= 9 except the one in
segment 9480. The runs continue to 10^15 as a first look for a(10).

Tally of primes in [10^14, ~1.81*10^14) by count: 7: 2589, 8: 51, 9: 1.

[10^14, 10^15) finished (t = 10611 s on each Spark). Primes by count: 7: 23852,
8: 494, 9: 8 (smallest 181441006950523, then 327883590172043 in the odd segments),
10 or more: none. So a(10) > 10^15.

## Draft OEIS update (for the user to submit)

    %S A348791 1,5,83,863,311,1837067,254298349,2372135461,305110973551,
    %T A348791 181441006950523
    %e A348791 a(9) = 181441006950523 is the sum of 3, 7, 59, 439, 449, 1459, 3631,
    %e A348791   3701 and 163621 consecutive primes.
    %E A348791 a(8)-a(9) from _<name>_, Oct 11 2026

plus a note to the editors that a(0) = 1 is not prime and should probably be 2.

## GPU program (a348791_gpu.cu)

Built for the GB10 (DGX Spark): `nvcc -O3 -std=c++17 -arch=sm_121 -o a348791_gpu
a348791_gpu.cu -lprimesieve`. Usage: `a348791_gpu N0 N [T] [logS] [K1] [logW] [part]
[nparts]`.

- Segments of S = 2^33 values, bands of W = 2^23 values; one byte counter per odd
  value, two band buffers (4 MB each) that stay in L2.
- k < K1 = 10^4: per segment the GPU sieves an x-interval around [L/k, (L+S)/k]
  (presieve patterns for 3..47, shared-memory sieve below 2^18 with a mod-30 wheel,
  global-memory atomics above), writes prefix sums of its primes mod 2^32, and finds
  each (k, band) tail range by binary search (exact sums rebuilt from k times the
  mean of the end primes).
- k >= K1: static table of the odd primes up to (N+S)/K1, built once with
  primesieve: one byte per prime (half the gap to the next; gaps above 510 go to an
  exception list) plus a checkpoint (prime, prefix sum) every 64 primes, about
  1.25 bytes per prime (47 GB for N = 10^16). Segments run in blocks of 64; at a
  block start each large k gets a cursor (first window >= L, by binary search over
  checkpoints); per segment its windows are split into 512-window chunks, one
  thread each, counted, then written as keys and radix-sorted by band.
  (The first GPU version used an 8-byte prefix-sum table instead, 33 GB already
  at N = 10^15; it ran the [10^14, 10^15) search.)
- Counters >= T go through a GPU Miller-Rabin test; primes are reported per segment.
- Checks: margins of each small-k interval and the static table are verified at run
  time (error flags), and every window sum must land in its band.

Validated against the CPU program: identical per-count totals and smallest primes on
[0, 3*10^9) (T = 3, with K1 = 100, 10^4, 10^5), [10^13, 10^13 + 2^36) (T = 5) and
[10^14, 10^14 + 2^35) (T = 5). The gap-table version was checked again on all of
those (plus K1 = 100 with 1-segment blocks split over 2 parts, which re-places the
cursors every segment) and on [5*10^15, 5*10^15 + 2^34) (T = 5: 507 primes with
count 5, 8 with count 6, same smallest values as the CPU program; its table has 3
gaps above 510). verify2 finds exactly 6 representations of 5000001454187483,
k = 3, 31, 71, 281, 3613, 98011.

`verify2 v [K0]` (CPU, independent of both search programs): windows with k < K0 from
primesieve around v/k, k >= K0 by binary search on a prefix-sum table up to v/K0.

Speed: 0.18-0.19 s per 2^33 segment near 10^14 (about 4.6e10 values/s per Spark),
0.225 s near 5*10^15 (3.8e10 values/s); the 14-core Mac runs the CPU program at
about 1.2e10 values/s.

## Search for a(10)

Queued on both Sparks by `~/A348791/chain_1e15_1e16.sh` (starts when the
[10^14, 10^15) run exits): `a348791_gpu2 10^15 10^16 7 33 10000 23 part 2 64`, logs
`~/A348791/run_gpu_1e15_1e16_p{0,1}.log`. Expected about 33 hours. To stop:
`pkill -f chain_1e15; pkill -f a348791_gpu2` on each Spark.

Finished overnight Oct 12/13 (t = 123724 s and 121689 s). Primes by count in
[10^15, 10^16): 7: 169527, 8: 3432, 9: 68 (smallest 1074680612945633), 10 or more:
none. So a(10) > 10^16.

Queued behind it on 2026-10-12 by `~/A348791/chain_1e16_1.5e16.sh`:
`a348791_gpu2 10^16 1.5*10^16 7 33 10000 23 part 2 64`, logs
`~/A348791/run_gpu_1e16_1.5e16_p{0,1}.log`. The table needs about 70 GB; 1.5e16 is
about the largest N that fits with K1 = 10^4 (2e16 would need about 92 GB plus
buffers). Expected about 20 hours, with roughly a 45% chance of a(10). To stop:
`pkill -f chain_1e16; pkill -f a348791_gpu2` on each Spark.

Finished Oct 13, 20:21 (t = 73649 s and 74724 s; 291069 + 291008 = 582077
segments, all of them). Primes by count in [10^16, 1.5*10^16): 7: 81708, 8: 1612,
9: 27 (smallest 10240306799650469), 10 or more: none. So a(10) > 1.5*10^16.
The Sparks are idle.

Grace CPU primesieve speed (20 threads): ~5e10 numbers/s counting near 1e14,
~1.4e9 primes/s when writing gaps out through iterators.

## A348790 (sister sequence: smallest *number*, prime or not)

For n >= 3 only odd numbers matter (an even number has at most one 2-term
representation and at most one representation 2 + 3 + ... with an odd prime number of
terms). `ALLODD=1 a348791b ...` keeps composite values; on the studio:

- [0, 10^8), T = 2: reproduces a(2)..a(7) = 83, 371, 311, 455713, 2196879, 77494559.
- [10^8, 10^12), T = 8 (50 s): a(8) = 28938628433 = 11*13*19*31*343579, 22 odd numbers
  with count 8, none with count >= 9.
- [10^12, 10^13), T = 9 (540 s, `~/A348791/run_a348790_1e12_1e13.log`):
  a(9) = 1037067675909 = 3*345689225303 (ranges 0-2 clean, first count 9 in range 3);
  4 odd numbers with count 9 in the interval, none with count >= 10, so a(10) > 10^13.
- [10^13, 10^14), T = 9 (6978 s, `~/A348791/run_a348790_1e13_1e14.log`): 19 odd
  numbers with count 9, smallest 10053118817135, none with count >= 10, so
  a(10) > 10^14.

verify2: exactly 8 representations of 28938628433 (k = 3, 5, 47, 59, 139, 337, 487,
41851) and 9 of 1037067675909 (k = 3, 5, 23, 163, 181, 313, 863, 1997, 255467).

See submissions.md for the proposed OEIS edits.
