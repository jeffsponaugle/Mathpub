# A003192 — longest uncrossed knight's path on an n × n board

OEIS [A003192](https://oeis.org/A003192): *a(n) = number of moves in the longest
path a chess knight can make on an n × n board without ever crossing its own
track* (the straight segments joining the centres of consecutive squares may not
intersect).  The entry stopped at a(9) = 47, proved by Knuth in 2010 with ZDDs.

This directory contains a program that determines the value exactly, the new
terms it gives, and the evidence that it is right.

## Results

**Five new terms: a(10) = 61, a(11) = 76, a(12) = 94, a(13) = 113, a(14) = 135.**

```
A003192:  0, 0, 2, 5, 10, 17, 24, 35, 47, 61, 76, 94, 113, 135
```

| n | a(n) | squares visited | previously |
| --- | --- | --- | --- |
| 10 | 61 | 62 of 100 | a 61-move path was known (R. Merson, 1990; B. Lemaire, 1976, in Chernov's database); not known to be optimal |
| 11 | 76 | 77 of 121 | a 76-move path was known (R. Merson, 1990; B. Lemaire, 1976, in Chernov's database); not known to be optimal |
| 12 | 94 | 95 of 144 | a 94-move path was known (R. Merson, 1990; B. Lemaire, 1978, in Chernov's database); not known to be optimal |
| 13 | 113 | 114 of 169 | a 113-move path was known (R. Merson, 1990; B. Lemaire, 1978, in Chernov's database); not known to be optimal |
| 14 | 135 | 136 of 196 | a 135-move path was known (A. Fischer, 2006; B. Lemaire, 1980, in Chernov's database); not known to be optimal |

So no surprises: the old hand-found paths are optimal, which is what is now proved.
Optimal paths: `results/a003192_paths.txt`; pictures `results/path_*x*_open_*.svg`.

The same runs fill in the table for rectangular boards (rows m = 3..14, columns
n = 3..14).  The fifteen entries with m >= 10 are new.  The entries with m <= 9
are reproduced: they are in Knuth's and Kisman's published lists, except for
eight long thin boards which those lists do not reach (3 x 12 to 3 x 14,
4 x 11 to 4 x 14, and 7 x 14).  The brute-force program settles the 3- and
4-row ones in a second, and the exhaustive DP gives 7 x 14 = 59 as well.

```
......2...4...5...6...8...9..10..11..12..13..14..15
..........5...7...9..11..13..15..17..19..21..23..25
.............10..14..16..19..22..25..28..31..34..37
.................17..21..25..29..32..35..39..43..47
.....................24..30..35..39..44..49..54..59
.........................35..42..47..53..59..63..69
.............................47..55..61..67..74..81
.................................61..69..76..83..92
.....................................76..87..94.101
.........................................94.103.113
............................................113.125
................................................135
```

**Closed tours (A157416), as a by-product: a(11) = 70, a(12) = 86, a(13) = 106
and a(14) = 126** (the entry stops at a(10) = 54), again equal to the best
lengths on record (70 and 86 by R. Merson, 1991; 106 by A. Chernov, 2011; 126
by D. Kisman, 2018).  In the table the ten entries with m >= 11 are new; the rest
is in the published lists, except 4 x 11 to 4 x 14, which the brute-force
program confirms.

```
A157416:  0, 0, 0, 4, 8, 12, 24, 32, 42, 54, 70, 86, 106, 126

......0...0...4...6...6...6...6..10..10..10..10..14
..........4...6...8..10..12..14..16..18..20..22..24
..............8..12..14..18..20..22..24..28..30..34
.................12..18..22..24..28..32..36..38..42
.....................24..26..32..36..42..44..48..54
.........................32..36..42..46..52..58..64
.............................42..50..56..60..68..74
.................................54..64..70..78..84
.....................................70..80..86..94
.........................................86..96.106
............................................106.116
................................................126
```

`OEIS_DRAFT.md` has the corresponding edits written out in OEIS style.

### What was run for each new term

| board | result | how |
| --- | --- | --- |
| 10 x 10 | no path with >= 62 moves; 61 attained | pruned search, 7 s (relaxed bound 62).  Same answer from the plain bound computation, and with mirror symmetry switched off. |
| 10 x 10 | maximum 61 | **exhaustive DP with no pruning at all**: 649,232,601 states in the widest row, 24 min, about 15 GB (`logs/10x10_full.log`) |
| 11 x 11 | no path with >= 77 moves; 76 attained | pruned search, 3 min (relaxed bound 80; targets 80, 79, 78, 77 fail, 76 succeeds; 104,804,147 patterns in the largest layer).  Repeated with mirror symmetry switched off (209,582,630 patterns): same answer. |
| 11 x 11 | maximum 76 | **exhaustive DP with no pruning at all**: 7,699,637,248 states in the widest row, 3 hours on a 64-thread machine, at most 178 GiB (`logs/math2/run_full_open.log`, `logs/math2/11x11_open_full.log`, `run_full_m23.sh`) |
| 12 x 12 | no path with >= 95 moves; 94 attained | pruned search, 39 min, about 17 GB (relaxed bound 96; targets 96, 95 fail, 94 succeeds; 681,449,051 patterns in the largest layer) |
| 10 x 11, 10 x 12, 11 x 12 | 69, 76, 87 | each computed twice, once with either side as the DP width; the two runs agree |
| 13 x 13 | no path with >= 114 moves; 113 attained | on the 88-thread machine, with the split row step: relaxed bound 116; targets 116, 115, 114 fail, 113 succeeds; 4,614,199,581 patterns in the largest layer.  All heights 3..13 of width 13 together: 1.6 hours (`logs/w13_open.log`) |
| 13 x 13 | no path with >= 114 moves (again) | all six 13-wide layers computed a second time, from nothing, with the older row step (`-nosplit`; the last three took 5 hours on the 88-thread machine): every layer is identical to the split step's, count and checksum (`logs/math1/cmpcache_w13_open.log`), and the search for 114 moves on these layers again finds nothing, with the same peak of 80 states (`logs/13x13_open_T114_plainstep.log`) |
| 12 x 12, 13 x 13 | no path with >= 95, 114 moves (again) | computed once more with mirror symmetry switched off (`-nosym`), on a 64-thread machine, everything in memory: 10 minutes and 2.1 hours, at most 288 GiB.  Neither search finds anything.  The layer sizes, the bound tables and the largest number of states in the search are each twice those of the runs with symmetry, less the patterns that are their own mirror image (largest 13-wide layer: 9,228,229,118 = 2 × 4,614,199,581 − 170,044; at most 160 = 2 × 80 states) (`logs/math2/run_nosym_open.log`, `run_nosym_m23.sh`) |
| 13 x 10, 13 x 11, 13 x 12 | 83, 94, 103 | each computed twice: at width 13 (88-thread machine, split row step) and at width 10 / 11 / 12 (the laptop, older row step); the two agree |
| 14 x 14 | no path with >= 136 moves; 135 attained | 88-thread machine, 128-bit build `uk14`, split row step, layers kept on disk (`-lowmem`): relaxed bound 138; targets 138, 137, 136 fail, 135 succeeds; 30,142,643,299 patterns in the largest layer (241 GB).  All heights 3..14 of width 14 in five stages, each with `-low` set to the known or best-known value: 13.6 hours, at most 536 GiB of memory, 753 GB of layer files (`logs/w14_open.log`, `logs/math1/mem_w14_open.log`), including the four known values (14 x 5, 14 x 6, 14 x 8, 14 x 9) |
| 14 x 14 | no path with >= 136 moves | the same question asked on its own (`-T 136`, one hour from the saved layers, `logs/14x14_open_T136.log`): the bound tables built for the target 136 alone have the same number of patterns and the same largest bound on every row line as the ones the first run built in one pass for all targets from 135 up, and the exact search runs identically, row by row (at most 39 states alive, none left after row 11) |
| 14 x 10 to 14 x 13 | 92, 101, 113, 125 | each computed twice: at width 14 (128-bit build) and at width 10 / 11 / 12 / 13 (64-bit build); the two agree |
| 14 x 10 | no path with >= 93 moves (again) | part of the second computation of the 14-wide layers (see "Second computation at width 14" below): layers 1 to 4 (24,270,769,560 patterns in the fourth, 194 GB) computed again, from nothing, with the older row step (`-nosplit`) on a 32-thread machine, in 29 hours.  All four are identical to the split step's, count and checksum (`logs/mathi/layerhdr_w14_plain.txt`, `logs/math1/layerhdr_w14_split.txt`).  The question "93 moves or more?" on 14 x 10, which uses these four layers, is answered no by the relaxed bound alone, without an exact search, as in the first run (whose relaxed bound was 92; `logs/mathi/14x10_open_T93_plainstep.log`, `run_plain14.sh`) |
| 14 x 11 | no path with >= 102 moves (again) | part of the second computation of the 14-wide layers (see "Second computation at width 14" below): layer 5 (29,027,724,782 patterns, 232 GB) made again on the 88-thread machine with the older row step (`-nosplit`), from the split step's layer 4, in 20.6 hours.  It is identical to the split step's layer 5, count and checksum (`logs/math1/cmpcache_w14_plain5.log`).  The search for 102 moves on 14 x 11, which uses layers 1 to 5, finds nothing, with the same bound tables and the same search, row by row, as in the first run (peak 131 states; `logs/14x11_open_T102_plainstep.log`, `run_plain14_steps.sh`) |
| 14 x 14 | no path with >= 136 moves (again) | the last part of the second computation of the 14-wide layers (see "Second computation at width 14" below): layer 6 (30,142,643,299 patterns, 241 GB) made again on the 88-thread machine with the older row step (`-nosplit`), from the split step's layer 5, in 27.5 hours.  It is identical to the split step's layer 6, count and checksum (`logs/math1/cmpcache_w14_plain6.log`).  The search for 136 moves on these layers finds nothing, and its log matches the first run's line for line: the same candidates, the same bound tables and the same search, row by row, at most 39 states (`logs/14x14_open_T136_plainstep.log`, `run_plain14_steps.sh`) |
| 14 x 14 | no path with >= 136 moves (again) | computed once more with mirror symmetry switched off (`-nosym`: each pattern is stored as it is, not together with its mirror image), so that the code that merges mirror images plays no part; on a 32-thread machine, layers kept on disk (`-lowmem`): 41.8 hours, at most 1,059 GiB of memory, 1.5 TB of layer files.  The search finds nothing.  Each layer is twice as large as with symmetry, less the patterns that are their own mirror image (the largest: 60,285,140,039 = 2 × 30,142,643,299 − 146,559), and so is each bound table; the largest bound on every row line is the same as in the first run, and the exact search keeps exactly twice as many states after every row (at most 78 = 2 × 39, none left after row 11) (`logs/mathi/run_nosym14.log`, `logs/mathi/14x14_open_T136_nosym.log`, `logs/mathi/layerhdr_w14_nosym.txt`, `run_nosym14_mathi.sh`) |
| 11 x 11, 12 x 12 closed | 70, 86 | pruned search, 22 s and 6 min.  11 x 11 asked again with mirror symmetry switched off (`-nosym -T 71`, 7.5 s): no closed tour with >= 71 moves; 46,294,714 = 2 × 23,152,115 − 9,516 patterns in the largest layer, at most 535 = 2 × 268 − 1 states (`logs/11x11_closed_T71_nosym.log`, `results/11x11_closed_T71_nosym.txt`) |
| 11 x 11, 12 x 12; 11 x 11 to 13 x 13 closed | no path with >= 77, 95 moves; no closed tour with >= 71, 87, 107 moves (again) | each board computed twice more from nothing on a 64-thread machine, with the split row step and with the older one (`-nosplit`), keeping the layers: all 26 layers are identical, count and checksum (the largest: 104,804,147; 681,449,051; 23,152,115; 147,276,098; 1,013,677,659 patterns), and both searches find nothing, with the peaks of the first runs (80, 33, 268, 1,469 and 601 states); 45 minutes in all (`logs/math3/run_twostep_m3.log`, `logs/math3/cmpcache_*_twostep.log`, `logs/math3/layerhdr_*_twostep.txt`, `run_twostep_m3.sh`) |
| 11 x 11, 12 x 12 closed | maximum 70, 86 | **exhaustive DP with no pruning at all**: 268,341,469 and 2,719,455,032 states in the widest row, 2 and 32 minutes on a 64-thread machine, at most 63 GiB (`logs/math3/run_full_closed.log`, `logs/math3/11x11_closed_full.log`, `logs/math3/12x12_closed_full.log`, `run_full_m23.sh`) |
| 13 x 13 closed | maximum 106 | **exhaustive DP with no pruning at all**: 28,348,721,796 states in the widest row, 16.3 hours on a 32-thread machine, at most 642 GiB (`logs/mathi/run_full_closed13.log`, `logs/mathi/13x13_closed_full.log`, `run_full_mathi.sh`) |
| 13 x 13 closed | 106 | 88-thread machine, split row step: relaxed bound 112; all heights 3..14 of width 13 in 21 minutes, including the seven known values (13 x 3 and 13 x 5 to 13 x 10) |
| 14 x 14 closed | 126 | 88-thread machine, 128-bit build `uk14`, split row step: relaxed bound 132; targets 132 down to 127 fail, 126 succeeds; 6,499,919,840 patterns in the largest layer.  All heights 3..14 of width 14 together: 2.5 hours (`logs/w14_closed.log`), including the seven known values (14 x 3 and 14 x 5 to 14 x 10) |
| 14 x 14 closed | no closed tour with >= 127 moves (again) | computed twice more, on two 64-thread machines, keeping the layer files: with the split row step as in the first run (126 again, with the same tour; 1.5 hours, `logs/math2/14x14_closed_split_cached.log`), and from nothing with the older row step (`-nosplit`), where the search for 127 moves finds nothing (1.5 hours, `logs/math3/14x14_closed_T127_plainstep.log`).  All six layers of the two runs are identical, count and checksum, and have the first run's counts (`logs/math2/layerhdr_w14c_split.txt`, `logs/math3/layerhdr_w14c_plain.txt`) |
| 12 x 12 to 14 x 14 closed | no closed tour with >= 87, 107, 127 moves (again) | computed once more with mirror symmetry switched off (`-nosym`: each pattern is stored as it is, not together with its mirror image), so that the code that merges mirror images plays no part; on a 64-thread machine, everything in memory: 1 minute, 9 minutes and 1.2 hours, at most 363 GiB.  None of the three searches finds anything.  The layer sizes, the bound tables and the largest number of states in the search are each twice those of the runs with symmetry, less the patterns that are their own mirror image (largest 14-wide layer: 12,999,780,145 = 2 × 6,499,919,840 − 59,535; at most 7,214 = 2 × 3,607 states) (`logs/math3/run_nosym_closed.log`, `run_nosym_m23.sh`) |
| 14 x 10 to 14 x 13 closed | 84, 94, 106, 116 | each computed twice: at width 14 (128-bit build) and at width 10 / 11 / 12 / 13 (64-bit build); the two agree |
| widths 10, 11, 12 again | same values | recomputed on the 88-thread machine with the split row step, heights 5 to 14, paths and closed tours (`logs/math1/crosscheck_w10_12.log`): every value agrees with the laptop's runs with the older row step, including a(10), a(11), a(12) |

## How it works (`uk.cpp`)

(`uk.cpp` itself begins with a complete description, "Theory of operation",
and is commented throughout; what follows is the short version.)

**Row-by-row transfer DP.**  A knight move goes down one row (±2 columns) or two
rows (±1 column).  A two-row move is cut at its midpoint, which sits on the row
line in between, exactly halfway between two squares.  Then every piece of the
path between two consecutive row lines is a straight segment from a point of one
line to a point of the next, and a family of such segments is non-crossing
exactly when the left-to-right order of their upper ends agrees with that of
their lower ends.  (This way of slicing the problem is Derek Kisman's, from ICPC
World Finals 2018 problem J; he used it for boards up to 9 columns wide.)

The DP state on a row line records, for each square, whether no, one or two path
edges arrive from above, for each gap whether a two-row edge is passing through
(leaning left or right), and how the dangling strands are paired up above the
line.  Because the path is drawn without crossings in the half plane above, the
pairing is a balanced bracket sequence, plus at most two strands that lead to an
endpoint of the path.  The value of a state is the largest number of moves
placed so far.  Processing the rows top to bottom with a hash table per row gives
the exact maximum.  `uk COLS ROWS -full` does just this, with no pruning at all.

**Pruning.**  That exhaustive DP needs about 12 times more states for each extra
column (4.3 million for 8 × 8, 53 million for 9 × 9, 7.7 billion for 11 × 11),
so the larger boards use an admissible bound.  Forget the pairing: what is left
is a much smaller DP over
"patterns" which maximises the number of moves subject to the degree and
non-crossing rules only (every used square has degree 2 except two endpoints;
closed loops are allowed).  For a pattern `p` on row `r` this relaxed DP gives
`G(p)`, the most moves that can lie above, and `H(p)`, the most that can still be
added below.  A state of the real DP with `g` moves and pattern `p` can be
discarded when `g + H(p) < T`, where `T` is the target length.  The bound is
remarkably tight (the relaxed optimum of the 10 × 10 board is 62, the true
optimum 61), so only a few dozen real states per row survive.

**Meet in the middle.**  Turning the board upside down shows that
`H_r(p) = max { G_{N-1-r}(q) - (#edges in transit) }` over the patterns `q` that
fit together with `p` (same transit edges, in-degrees summing to at most 2 on
each square, two endpoints in total).  So the relaxed DP only has to be run,
unpruned, over the top half of the board; the lower rows are generated by branch
and bound against the top ones, and the `H` values come from joining mirror
depths.  This is what makes 11 × 11 (105 million patterns per row) take three
minutes and 12 × 12 (681 million) take about 40 minutes on a laptop.

The plain forward/backward version of the relaxed DP is still available
(`-slow`) and `-cmp` checks that both produce identical bound tables.

**Split row step.**  Expanding a pattern into all its successors by a
depth-first search over the whole row is very redundant: at width 13 a pattern
has about 900 successors, and every successor is reached from about 900
patterns.  So the row is cut in two.  The layer is kept sorted, which puts
patterns with the same right part next to each other; such a group is handled
together: the left parts are expanded first, the partial new rows this gives
are merged (keeping the best count for each), and only then is the common
right part expanded.  What the right part can do depends only on the partial
new row, on the number of endpoints used so far and on the right part itself,
so the merge loses nothing.  This does about a fifth of the work (190 instead
of 935 elementary steps per pattern at width 13).  The older step is still
there (`-nosplit`), and the two must produce the same layers; with `-cache`
the layers are written to disk with a checksum, and `cmpcache.py` compares two
such directories file by file.

**Big widths.**  The top-half layers do not depend on the number of rows, so
`-cache DIR` keeps them on disk: a long run can be resumed, and further
heights of the same width cost little.  `-lowmem` holds only the layers that
are in use in memory, and `-low L` builds the bound tables for all targets
>= L in a single pass over the layers (for a pattern that takes part in a
solution with >= L moves, H is simply the best compatible partner, whatever
the target).  `uk14` is the same program compiled with 128-bit state keys
(`-DWIDE`), which 14 columns need.  `-step m` does a single row step, from
layer m in DIR to layer m+1, and prints the count and checksum of the new
layer; with `-part i/n` it keeps only the patterns whose key hashes to part i
of n.  The parts are disjoint and together form the layer, so n runs on as
many machines make one layer between them, each with about 1/n of the memory
for the new table, and `addparts.py` adds up their counts and checksums for
comparison with a layer made in one piece (`test_step.sh` tests exactly this
on small boards).

## Why the numbers can be trusted

* **Explicit optimal paths.**  For every optimum the program prints a path
  (`WITNESS` lines, `results/*.txt`, pictures in `results/*.svg`).
  `verify_path.py` checks them independently with exact integer geometry:
  knight moves, no repeated square, no two segments meeting.  This settles the
  lower bounds beyond doubt.
* **Against the paths known before.**  Every value of both m × n tables (3 ≤ m
  ≤ n ≤ 14: 78 paths, 78 closed tours) equals the best length in Chernov's
  tables (archived copy of 16 April 2021, saved with the cell colours in
  `logs/chernov_tables_20210416.txt`).  So no path or tour known before is
  longer than a maximum computed here, and the new values prove the old
  records optimal rather than beat them.
* **The upper bounds** rest on the program, so it is checked against every
  independent source there is (`validate.py`: 2,721 checks at the standard
  level, for the normal build and for the 128-bit build `uk14`, and 3,271 at
  the `long` level, all passing):
  * `brute.cpp`, a plain depth-first search with a geometric intersection test,
    on all boards up to 6 × 6 (paths and closed tours);
  * the OEIS tables of Knuth's ZDD results (A003192, A157416): paths and
    closed tours on m × n boards for 3 ≤ m ≤ n ≤ 9, each in both orientations
    (the DP treats rows and columns completely differently);
  * Kisman's values for M × N boards, paths and closed tours, with M ≤ 9 and
    N up to 14;
  * the exhaustive DP (`-full`) against the pruned search on every board up to
    8 × 8, with and without mirror symmetry, and yes/no answers on both sides
    of the optimum;
  * the two bound computations against each other, table entry by table entry,
    on every board up to 8 × 8 (up to 9 × 9 at the `long` level);
  * the two row steps against each other (same results on every board up to
    8 × 8, and identical layer files on a dozen boards up to 10 × 10), the
    one-pass mode `-low` on both sides of the optimum, and `-lowmem`.
* **At the widths used for the new terms** (`crosscheck_wide.py`): with 10, 11
  and 12 as the DP width the program reproduces the known values for the
  10/11/12 × N boards (paths for N ≤ 9; closed tours for N ≤ 10, and N ≤ 14 at
  width 10), which Kisman obtained with the board the other way round, and
  Knuth's 10 × 10 closed-tour value.
  All of these agree: 15 known values at width 10, 11 at width 11, 11 at width
  12 (`logs/crosscheck_*.log`).
* **At width 13** the program reproduces the five known values for paths
  (13 × 5 to 13 × 9: 34, 43, 54, 63, 74, from Kisman's runs with the board the
  other way round) and the seven known values for closed tours, and its values
  for 13 × 10, 13 × 11 and 13 × 12 agree with what the older row step gives at
  widths 10, 11 and 12 on another machine.  All six 13-wide layers (4.6
  billion patterns in the largest) were computed with both row steps and are
  identical, count and checksum.  So are all layers of 11 × 11 and 12 × 12,
  paths and closed tours, and of the 13 × 13 closed tours (see the table
  above): every new term of both sequences has had its layers computed with
  both row steps.
* **At width 14** the 128-bit build reproduces the known values (paths: 14 × 5,
  14 × 6, 14 × 8 and 14 × 9; closed tours: 14 × 3 and 14 × 5 to 14 × 10; all
  from Kisman's runs with the board the other way round), and its values for
  14 × 10 to 14 × 13, paths and closed tours, are the ones the 64-bit build
  gives at widths 10 to 13.  With the long thin boards (below), 22 of the 24
  values computed at width 14 are confirmed in some other way.  The two
  14 × 14 values rest on a second computation of all six 14-wide layers with
  the older row step, which gives identical layers (next item), and on runs
  without mirror symmetry.
* **Second computation at width 14.**  As at width 13, all six 14-wide path
  layers were computed a second time with the older row step (`-nosplit`):
  layers 1 to 4 (24 billion patterns in the fourth) from nothing on another
  machine, and layers 5 and 6 (29 and 30 billion) each from the split step's
  layer below it.  Every one is identical to the split step's, count and
  checksum (`logs/math1/layerhdr_w14_split.txt`,
  `logs/mathi/layerhdr_w14_plain.txt`, `logs/math1/cmpcache_w14_plain5.log`,
  `logs/math1/cmpcache_w14_plain6.log`).  So each layer of the a(14) run is
  what the older step makes from the layer before it, and the older step run
  from nothing would give the same six layers.  On them the question "136
  moves or more?" is answered no again, with the same bound tables and the
  same search, row by row (see the table above; `run_plain14.sh`,
  `run_plain14_steps.sh`).  (A start on layer 6 in two halves on two other
  machines, `-step 5 -part 0/2` and `1/2`, was stopped at 2% because those
  machines had to be shut down; `run_f6_part.sh`.)  For the closed tours
  (126) all six layers were recomputed from nothing with the older row step,
  with identical results, and the search for 127 moves on them finds nothing
  (`run_closed14_m23.sh`); a run without mirror symmetry finds no 127-move
  closed tour either (`run_nosym_m23.sh`).
* **Without mirror symmetry.**  The main runs store each pattern together
  with its mirror image.  With that switched off (`-nosym`), the deciding
  question was asked again for every new term: for the paths on 10 × 10 to
  14 × 14 (62, 77, 95, 114 and 136 moves or more?) and for the closed tours on
  11 × 11 to 14 × 14 (71, 87, 107 and 127).  The answer is no every time.  In
  the runs from 12 × 12 up, every layer, bound table and search peak is twice
  as large as with symmetry, less the patterns that are their own mirror image
  (see the table above); in the smaller ones the largest layer and the search
  peak are.  For the 14 × 14 paths the search keeps exactly twice as many
  states after every row as the run with symmetry.
* **The long thin boards** that the published lists do not reach (paths:
  3 × 12 to 3 × 14 and 4 × 11 to 4 × 14; closed tours: 4 × 11 to 4 × 14) are
  confirmed by `brute` and by the exhaustive DP, and 7 × 14 (paths) by the
  exhaustive DP (`logs/thin_boards.log`).
* **Without any bound.**  The exhaustive DP, which uses no bound at all,
  returns a(10) = 61 and a(11) = 76 (7.7 billion states in the widest row at
  11 × 11), and for the closed tours 70 on 11 × 11, 86 on 12 × 12 and 106 on
  13 × 13 (A157416's a(11) to a(13); 28 billion states in the widest row at
  13 × 13).
* **Not done:** exhaustive unpruned runs for the paths from 13 x 13 up (about
  1 trillion states in the widest row, some 25 TB of memory) and for the
  closed tours from 14 x 14 up (about 300 billion states, some 7 TB); for
  those boards the upper bound rests on the pruned search and on the checks
  above.  The one for the 12 x 12 paths (about 90 billion states, 2 TiB of
  memory, some five days; `run_full12_mathi.sh`) was started on 25 Nov 2026
  but stopped after 10 hours, in row 5, when the machine lost power (rows 0-4
  matched the projection; `logs/mathi/*_interrupted.log`).  It keeps
  everything in memory, so it would have to start again from the beginning.
  The second computations with the older row step replace only the row step:
  the rest (the bound tables, the exact search, the mirror symmetry) is the
  same code in both, which rests on the validation above (the runs without
  mirror symmetry leave the symmetry code out).

## Reproducing

```
make                       # builds uk, uk14 and brute
make check                 # validation suite, about two minutes (python3 validate.py long: 6 minutes)
./uk 10 10 open -w         # a(10) with an optimal path        (seconds)
./uk 11 11 open -w         # a(11)                             (3 minutes, 3 GB)
./uk 12 12 open -w         # a(12)                             (40 minutes, 17 GB)
./uk 10 10 open -T 62      # just the question "is there a path with >= 62 moves?"
./uk 10 10 open -full      # exhaustive DP without pruning     (24 minutes, 15 GB)
./uk 12 9,10,11,12 open    # several heights of one width share the expensive part
./uk 10 10 closed -w       # closed tours (A157416)
./uk 13 13 open -w -cache DIR   # a(13): 1.5 hours on 88 threads, 130 GB of memory, 120 GB in DIR
./uk14 14 14 closed -w          # A157416 a(14) with an optimal tour: 1.5 hours on 64 threads (18 billion patterns, 143 GB of layers)
./uk14 14 14 closed -nosplit -T 127 -cache DIR   # "127 moves or more?" with the older row step, from nothing: also 1.5 hours
./uk14 14 14 open -w -cache DIR -lowmem -low 135   # a(14); -low 135: only look for paths with >= 135 moves
./uk14 14 14 open -T 136 -cache DIR -lowmem        # "136 moves or more?" on its own (one hour once the layers are in DIR)
python3 crosscheck_wide.py 13 open   # all heights of width 13 in stages, checked against the known values
UK_LOW=1 UK_OPTS="-lowmem -io 1" UK_CACHE=DIR python3 crosscheck_wide.py 14 open
                                # a(14) with all other heights of width 14, in five stages:
                                # 13.6 hours on 88 threads, 536 GiB of memory, 753 GB in DIR (-io 1: DIR is a hard disk)
python3 cmpcache.py DIR1 DIR2        # compare the layer files of two runs (e.g. with and without -nosplit)
python3 layerhdr.py DIR              # count and checksum of every layer file in DIR (to compare across machines)
./uk14 14 14 open -nosplit -step 5 -part 0/2 -cache DIR > part0.txt
                                     # half of layer 6 from layer 5 in DIR (385 GiB); the other half with -part 1/2
python3 addparts.py part0.txt part1.txt   # the halves added up, in the format of layerhdr.py
bash test_step.sh SCRATCHDIR         # tests of -step / -part against layers made in one piece (6 minutes)
python3 verify_path.py results/*.txt
python3 render.py results/12x12_open.txt
```

Times up to width 12 are for an Apple M4 Max (14 cores, 36 GB) with the older row
step (`-nosplit`); the split step is three to five times faster.  Widths 13 and
14 were run on a server with two Xeon E5-2699 v4 (88 threads) and 751 GiB.
`COLS` is the DP width; for a non-square board put the shorter side there.

## Files

| file | purpose |
| --- | --- |
| `uk.cpp` | the solver |
| `brute.cpp` | brute-force reference for small boards |
| `verify_path.py` | independent checker for printed paths, and for the listings `results/a003192_paths.txt` and `results/a157416_paths.txt` |
| `prog_a003192.py`, `prog_a157416.py`, `test_prog.py` | short Python searches for the OEIS PROG sections (paths and closed tours, small terms only), and their test: the same searches agree with Knuth's tables on every board up to 7 x 7 |
| `validate.py`, `crosscheck_wide.py` | validation against published values |
| `cmpcache.py` | compares the layer files (`-cache`) of two runs |
| `layerhdr.py`, `addparts.py` | count and checksum of layer files, and of layers made in parts (`-step`, `-part`) |
| `test_step.sh` | tests of `-step` / `-part` against layers made in one piece |
| `run_plain14.sh`, `run_plain14_steps.sh` | the second computation of the 14-wide layers with the older row step: layers 1 to 4 from nothing, and layers 5 and 6 each from the split step's layer below it, with the comparisons |
| `run_f6_part.sh` | the run of one half of the 14-wide layer 6 (started, then stopped) |
| `run_closed14_m23.sh` | the 14 x 14 closed tours once more with each row step, keeping the layer files |
| `run_twostep_m3.sh` | both row steps on 11 x 11 and 12 x 12 (paths and closed tours) and 13 x 13 (closed tours), with the layer comparisons |
| `run_full_m23.sh` | the runs without any pruning (`-full`) on 11 x 11 (paths and closed tours) and 12 x 12 (closed tours) |
| `run_full_mathi.sh` | the run without any pruning (`-full`) on 13 x 13 (closed tours) |
| `run_full12_mathi.sh` | the run without any pruning (`-full`) on 12 x 12 (paths) |
| `run_nosym_m23.sh` | the reruns without mirror symmetry (`-nosym`) on two 64-thread machines: 13 x 13 and 12 x 12 paths, 14 x 14 to 12 x 12 closed tours |
| `run_nosym14_mathi.sh` | the rerun without mirror symmetry (`-nosym`) of the 14 x 14 paths, with layer files, started after the 13 x 13 run without pruning |
| `render.py`, `make_afile.py`, `make_table.py` | pictures, the optimal-paths files and the m x n tables |
| `OEIS_DRAFT.md` | the proposed OEIS edits, with the list of files to upload |
| `results/computation_notes.txt` | how the new terms were computed and checked, in plain text for upload to the OEIS |
| `results/b003192.txt`, `results/b157416.txt` | the b-files, n = 1..14, for the OEIS |
| `results/` | optimal paths (text and SVG), tables, raw output of the wide runs |
| `logs/` | logs of the runs behind the numbers above (`logs/early/`: first runs, made with earlier builds using the plain bound computation) |

## Limits

`uk` handles at most 13 columns (its state keys have 64 bits) and boards of at
most 250 squares; `uk14`, the same source compiled with 128-bit keys, handles
14.  The relaxed DP has about 6.5 times more patterns for every extra column:
0.7 billion per layer at width 12, 4.6 billion at width 13 (37 GB per layer;
the whole run needs about 130 GB), 30.1 billion at width 14 (241 GB per layer,
hence `-lowmem`, which keeps the layers on disk and only the ones in use in
memory).  This program stops there: by the same factor a 15-wide layer would
have about 200 billion patterns (1.6 TB), and a pattern with its count would
no longer fit in the 64-bit word a layer entry consists of.

One bug of the kind that cannot produce a wrong value, but worth recording: with
88 threads a small hash table could fill up completely before the overflow check
saw it (each thread reports its inserts in batches), and the program then
searched for a free slot for ever.  The check now reserves room for all threads.

## References

* OEIS A003192, A157416.
* D. E. Knuth, comments in A003192 / A157416 (ZDD computations, 2010).
* D. Kisman, ICPC World Finals 2018 problem J "Uncrossed Knight's Tour";
  results reported in T. Khovanova's blog, 18 Dec 2022 and 18 Jul 2023.
* A. Chernov, *Uncrossed Knight's Tours* (tables of best known lengths for
  m × n up to 31 × 31, and a database of paths with their finders; the site is
  gone, archived copy: https://web.archive.org/web/20210416192956/http://ukt.alex-black.ru/).
* G. Jelliss, *Non-Intersecting Paths*, http://www.mayhematics.com/t/2n.htm:
  R. Merson's results, sent to Jelliss on 9 Nov 1990 (paths) and 23 Apr 1991
  (closed tours) and published in The Games and Puzzles Journal 17 (1999),
  with later improvements (A. Fischer 2006, A. Chernov 2011).
