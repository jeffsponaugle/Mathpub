# A401435: tilings of a square by rectangles, widths shrinking along rows and heights up columns

[A401435](https://oeis.org/A401435)(n) is the number of ways to tile an n X n square with rectangles of integer side lengths so that the widths weakly decrease from left to right along every row and the heights weakly decrease from bottom to top along every column. The entry (S. Manyama, Nov 2026) had 7 terms when this work was done on Dec 2 2026. On Dec 7 2026 a(8) and a(9) were added to OEIS by Mike German; they are the values found here, so a(10) to a(14) are the terms still to add. a(14) was computed on Dec 9 2026 on a machine with more memory than the laptop that did the others.

| n | a(n) | |
|---|---|---|
| 1..7 | 1, 8, 101, 4495, 301564, 60167097, 18762622110 | OEIS, reproduced |
| 8 | 14256856133161 | found here Dec 2; in OEIS since Dec 7 2026 (M. German), same value |
| 9 | 18622601145153885 | found here Dec 2; in OEIS since Dec 7 2026 (M. German), same value |
| 10 | **50757998060446538011** | new |
| 11 | **234290761453902144267966** | new |
| 12 | **2184419880707497739179895589** | new |
| 13 | **33150987365510857612264841069117** | new |
| 14 | **944268584093373443654401083211677823** | new (Dec 9 2026) |

`submission.md` has the proposed OEIS edit (a(10) to a(14)) and the full record of the runs. Nothing has been submitted. The work stopped at a(14) on Dec 9 2026; a(15) has not been started (it needs a machine with about 300 GB of memory, see "Cost" below).

## How the new terms were checked

The counting program is a transfer matrix that never places most of the rectangles one by one (see Method), so the checks below are methods that do not share that code, or identities that it does not know about.

* **Brute force.** Two enumerators written from the definition. One lists all tilings by rectangles and then looks at every row and column (n <= 5; it finds 322 tilings of the 3 X 3 square of which 101 qualify, as the OEIS example says). The other tests while it places and runs on all threads (`-b`): it gives a(1..7).
* **Plain transfer matrix** (`-P`). Every rectangle is explicit and gets its height when it starts; none of the shortcuts. It shares only the hash tables with the main engine. It gives a(1..8) (80 million states for a(8), where the main engine has 24 thousand) and agrees with the main engine on all boards up to 6 X 6.
* **Prescribed bottom rows.** With the bottom row fixed (`-B`), brute force can be compared with the transfer matrix at any size. All 4457 bottom rows for n <= 5 agree and add up to a(n), and so do 40 random bottom rows at n = 10 to 14, with up to 1.8 billion tilings each (`verify/bottom_rows.py`, `results/bottom_rows.log`, `results/bottom_rows_n14.log`).
* **Transposition, class by class** (`-S`). Reflecting a tiling in the main diagonal gives a tiling, so the number of tilings whose bottom-left rectangle is w x h must equal the number for h x w. The program sweeps row by row and treats the two directions completely differently, so nothing in it enforces this. For every n from 2 to 13 the n^2 counts form a symmetric matrix and add up to a(n) (n = 13: 169 classes, 10.5 minutes and 13 GB on the laptop, `results/n13_matrix.log`). For n = 14 the same holds modulo the prime 2^61 - 1: the 196 counts form a symmetric matrix and add up to the residue of a(14) (48 minutes on 96 threads and 75 GB on jeff-model1, `results/n14_matrix_mod_p61.log`). That run was made modulo a prime because the matrix needs every layer in memory, which fits the 94 GiB of that machine with 8-byte residues but not with 128-bit counts. `-S` also sums the transfer matrix a second way (backwards: the number of completions of every state) and checks that "ways to reach it" times "ways to complete it" adds up to the same total over every layer.
* **Transposition in one run** (`-T`). `-S` keeps every layer in memory: 12 GB of tables for n = 13, and 87 GB for n = 14 even with 8-byte residues in place of the counts. `-T` is an ordinary run in which only the bottom row is treated differently: a tiling is counted twice if its bottom-left rectangle is lower than wide, once if it is a square, and not at all if it is taller than wide. The result is a(n) again exactly if "lower than wide" and "taller than wide" are equally many. It is a(n) for every n from 1 to 14, and for n <= 7 the selftest confirms class by class that it counts what it should. For n = 13 the two runs go through different sets of states (272 million and 190 million) and print the same 32-digit number; for n = 14 they go through 2.49 and 1.49 billion states and print the same 36-digit number (`results/n14.log`, `results/n14_transpose.log`).
* **Rectangular boards.** T(n,m) = T(m,n) for all n, m <= 8, and T(11,12) = T(12,11) = 18936169606711212857591850. The two runs of a pair have nothing in common but the code.
* **Full-width classes.** If the bottom-left rectangle is n x h with h >= n/2, what is left above it is a free board of n columns and n - h rows, so that class must equal T(n, n-h). For n = 13 the six classes 13 x 7 to 13 x 12 from `-S` equal T(13,6) to T(13,1) from separate runs, in both orientations, and brute force gives the same numbers for 1, 2 and 3 rows (`results/n13_matrix_boards.log`). For n = 14 the seven classes 14 x 7 to 14 x 13 equal T(14,7) to T(14,1) in the same way, the first one modulo 2^61 - 1 (T(14,7) = 16012283812998639366; `results/n14_matrix_boards.log`).
* **OEIS.** a(8) and a(9) were added to the entry by Mike German on Dec 7 2026, five days after they were found here, and are the same numbers.
* **Prototypes.** `verify/proto_a.py` and `verify/proto_b.py` are Python versions written before the C program, with two different ways of keeping the books for the width-1 rectangles. Both give a(1..10).
* **The count repeated in other arithmetic.** a(14) was counted two more times with residues in place of 128-bit integers (see "Counts beyond 128 bits" below), modulo 2^61 - 1 and modulo 2^64, with 48 threads on one socket each instead of 96 on both. The two residues are those of the number above, and together they determine it. This is the same method again, so it guards against a miscount by the machine or a race between threads, not against an error of method.
* **Inside the program.** Slices (`-p`) add up to the whole. A build with `-DCHECK` tests, for every new state, that the generator's shortcut construction is the canonical form as defined in one place (`canon()`); the selftest passes in that build too.

| term | confirmed by |
|---|---|
| a(8) | plain transfer matrix, `-S`, `-T`, both prototypes; the OEIS value added Dec 7 2026 |
| a(9) | `-S`, `-T`, both prototypes; the OEIS value added Dec 7 2026 |
| a(10) | `-S`, `-T`, both prototypes, bottom rows |
| a(11), a(12), a(13) | `-S`, `-T`, bottom rows |
| a(14) | `-T`, bottom rows; `-S` modulo 2^61 - 1; counted again modulo 2^61 - 1 and modulo 2^64 |

The `-S` run for n = 13 and all runs for n = 14 were made on Dec 9 2026; the other runs on Dec 2.

## Method

Every row of a tiling, read from the left, is a partition of n into widths in decreasing order, and every column, read from the bottom, is a partition of n into heights. A left neighbour constrains only the width and a lower neighbour only the height. (In the sister sequence A402657 both neighbours constrain both, which makes it enough to look at two neighbours per rectangle. That is not so here, and the counts grow much faster.)

The count is a row-by-row transfer matrix over the wide rectangles only. Call a rectangle of width 1 a bar, one of width at least 2 wide, and one of height 1 flat. In every row the bars are at the right end.

1. **Bars are not tracked.** A bar constrains nothing outside its own column. If a column is covered by bars in L consecutive rows, between a wide rectangle of height hb below and one of height c above, the bars can be chosen in p(L; c..hb) ways, the number of partitions of L into parts between c and hb, whatever happens elsewhere. The state keeps only (L, hb) for groups of adjacent columns.
2. **Flat rectangles are not enumerated.** A run of flat wide rectangles between non-flat rectangles of widths wl and wr can be cut in p(length; wr..wl) ways, and whatever the cut, every column under it can only carry height 1 from then on.
3. **Heights are decided late.** A wide rectangle that crosses the cut carries "rows so far" and "at most this many more rows", not a height. A new rectangle of height 2 or more that lands on some columns gets a cap c with weight T(c) - T(c+1), where T(c) is the product over those columns of the number of ways to close off the bars below so that height c fits.

So the state below a cut is a short list of items: open wide rectangles (width, rows so far, rows still allowed) and runs of columns (how many, L, hb). States are kept in a canonical form: caps and counters that the remaining rows cannot tell apart are clamped, and equal neighbouring runs are merged. The last row is not enumerated either; the number of ways to finish above a state with one row left is a closed formula.

Unlike in A402657, the canonical form cannot collapse the top of the square, and most states sit in the last five layers:

| rows left | 9 | 8 | 7 | 6 | 5 | 4 | 3 | 2 | 1 |
|---|---|---|---|---|---|---|---|---|---|
| states, n = 13 | 122996 | 1026204 | 2737531 | 11905412 | 36668080 | 58616545 | 47905575 | 59994743 | 53080531 |
| states, n = 14 | 3612872 | 10575242 | 54299256 | 194652113 | 646213716 | 479108301 | 331523770 | 403276491 | 363007537 |

The program carries "number of ways to reach each state" forward one row at a time. A layer is a set of hash tables (shards); all threads expand the same layer, each collecting its new states in a small buffer per shard and inserting a buffer at a time. Two layers are in memory at once.

## Cost, and what limits it

Measured on an Apple M1 Pro (6 threads at reduced priority; the machine was in use) for n <= 13, and on jeff-model1 (cloud VM, 2 x 24 cores EPYC 7B13 = 96 threads, 94 GiB, Linux) for n = 14:

| n | states | rows placed on them | time | tables | whole process |
|---|---|---|---|---|---|
| 10 | 9.3e5 | 2.1e7 | 0.2 s | 0.01 GB | 0.03 GB |
| 11 | 5.7e6 | 1.6e8 | 1.5 s | 0.08 GB | 0.15 GB |
| 12 | 4.1e7 | 1.9e9 | 17 s | 0.51 GB | 0.83 GB |
| 13 | 2.7e8 | 1.6e10 | 3.5 min | 3.6 GB | 5.6 GB |
| 14 | 2.5e9 | 2.4e11 | 17 min on 96 threads | 40.5 GB | 32.4 GB |
| 14, `-T` | 1.5e9 | 1.3e11 | 9 min on 96 threads | 20.5 GB | 17.6 GB |

A term has 6 to 9 times the states of the one before and 7 to 15 times the rows placed, and the step from odd to even n is the larger one: 7.2 and 9.1 times the states and 12 and 15 times the rows for n = 12 and 14, against 6.1 and 6.6 times the states and 7.2 and 8.4 times the rows for n = 11 and 13. A thread of the M1 Pro places 13 to 18 million rows per second, the lower figure once the tables have outgrown the caches. On the VM a thread places 2.4 million with all 96 at work on n = 14: the run is bound by random access to tens of gigabytes, and the 96 threads together do the work of about 18 cores of the laptop (a(13) takes 57 s there).

* **a(14) needs a machine with 64 GB.** 2.49e9 states, 646 million of them in the largest layer, and 2.39e11 rows placed. On jeff-model1 that took 17 minutes (25 hours of thread time), tables of 40.5 GB by the program's own count and a process of 32.4 GB at its peak (`results/n14.log`; `results/n14_mem.log` has the size of the process every 10 seconds). The check `-T 14` took 9 minutes and 17.6 GB. a(14) is 9.4e35, and it is the last term that fits in 128 bits (2^128 is 3.4e38).
* **On Linux, set the allocator.** `-m` limits what the program has allocated for its tables; the process is larger by what the memory allocator loses while the tables grow by reallocation. On macOS it takes about 1.5 times the tables. With glibc's defaults it takes about twice the tables (8.5 GB for the 4.3 GB of n = 13), because every thread gets an arena of its own and freed tables stay in the arenas. With `MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000` in the environment every table is a mapping of its own and the process takes no more than the tables. It takes less, in fact, because the end of a table that is allocated but not yet written is not in memory: 32.4 GB for tables of 40.5 GB at n = 14. The price is time, 80 s instead of 57 s for a(13) on 96 threads (`results/model1_tune/`). The n = 14 runs were made with these settings, under `-m 84` and a watchdog on the free memory, because the machine has no swap. The process sizes from the VM are as the program prints them on Linux, where it divides the kernel's kilobytes by 10^6: a unit is 1.024e9 bytes, so 32.4 means 33.2e9 bytes.
* **a(15) needs about 300 GB of memory, and counts wider than 128 bits.** a(15) is about 4e40, more than 2^128, so the run has to be made in a ring, two or three times, and the residues put together (next section). Expect about 1.8e10 states, 4 to 6e9 of them in the largest layer, and 2.2e12 rows placed. Scaled from n = 14, that is a process of 210 to 280 GB with 16-byte counts (`-W 128`) or 165 to 225 GB with 8-byte counts (`-M`, `-W 64`), and about 2.5 hours per run at the speed of jeff-model1; a `-T` run needs about half of both. None of the machines used so far has that much memory, and slices do not get around it (see below). a(16) would need about ten times more again, some 3 TB and two days per run.
* **Slices help little here.** `-p i/k` runs slice i of k and the k results add up to a(n), but the slices overlap a lot, because most states with few rows left are reached from everywhere: 4 slices of n = 12 place 1.9 times as many rows in total as one run when cut at the default place, with the largest slice needing 90% of the memory, and 1.6 times when cut late (`-c 5000000`), with the largest slice needing two thirds. One machine with enough memory is the better plan.
* **`-S` keeps every state:** tables of 1.8 GB for n = 12 (51 s) and 11.8 GB for n = 13 (10.5 minutes on 6 threads; the process peaked at 13.1 GB). For n = 14 with 8-byte counts (`-M`) it is 87 GB of tables, a process of 75 GB and 48 minutes on 96 threads; with 128-bit counts it would be about 107 GB.
* **GPU:** not a good fit. There is no arithmetic to vectorise; the time goes into data-dependent branching and random access to tables of many gigabytes.

## Counts beyond 128 bits

Counts are 128-bit integers, and a count that does not fit stops the run rather than print a wrong number. a(14) is the last term that fits. But all the program does with counts is add and multiply them (apart from one subtraction of two weights, and tests for zero that only skip terms which contribute nothing), so the same run can be made in a ring:

* `-W 128`: the ordinary run carried on past the overflow. The result is a(n) modulo 2^128, and the program says whether any count wrapped around.
* `-M P`: modulo P, an odd number between 2^32 and 2^63, meant for primes such as 2^61 - 1 = 2305843009213693951, 2^62 - 57 = 4611686018427387847 and 2^63 - 25 = 9223372036854775783.
* `-W 64`: modulo 2^64.

The last two keep 8 bytes per count in the tables instead of 16, which saves about a fifth of the memory. `verify/crt.py` reads the logs of such runs and puts the residues together with the Chinese remainder theorem. Moduli beyond what the size of a(n) needs act as a check: a wrong residue would give a number about as large as the product of the moduli, not one far below it, and the script prints both sizes and the result with each modulus left out.

How this was tested: the selftest counts n = 1..10 in three rings (a(n) and `-T`, and `-S` for n <= 8). At full size, a(14) was counted again modulo 2^61 - 1 and modulo 2^64, side by side on the two sockets of jeff-model1 (23 and 24 minutes on 48 threads each, and 25 GB each where the 128-bit run took 32 GB). The results, 767833131167907584 and 2664164920268062847, are the residues of the a(14) above, and `verify/crt.py` gets all 36 digits of a(14) back from these two logs alone (`results/n14_mod_p61.log`, `results/n14_mod_2e64.log`). `-T -W 128 13` gives a(13) and reports that no count wrapped (`results/n13_transpose_w128.log`). No term beyond a(14) has been computed this way yet.

## Build and run

```
make && make test                    # selftest, about 16 seconds
./a401435 -v 12                      # a(12); -v shows the layers
./a401435 -t 6 -m 8 -v 13            # 6 threads, stop if the tables pass 8 GB
./a401435 -T -t 6 13                 # transpose check in one run: must print a(13) again
./a401435 -S -v 12                   # transpose check, all n^2 bottom-left rectangles (every layer in memory)
./a401435 -S -t 6 -m 16 -v 13        # the same for n = 13: 13 GB and 10 minutes
./a401435 -P 8                       # plain transfer matrix
./a401435 -b 6                       # brute force
./a401435 -B 6x10,6x9,1x11 13        # only tilings with this bottom row (w x h, left to right)
./a401435 -b -B 6x10,6x9,1x11 13     # the same by brute force
./a401435 11 12                      # a board of 11 columns and 12 rows
python3 verify/bottom_rows.py 13 8 6 # 8 random bottom rows at n = 13, brute force on 6 threads
./a401435 -M 2305843009213693951 12  # a(12) modulo the prime 2^61 - 1 (8 bytes per count in the tables)
./a401435 -W 64 12                   # modulo 2^64; -W 128: the 128-bit counts carried on past an overflow
python3 verify/crt.py LOG [LOG ...]  # the number that has the residues printed in these logs

# a(14) and its check on Linux, 96 threads: 17 and 9 minutes, 32 GB
MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000 ./a401435 -t 96 -m 84 -v 14
MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000 ./a401435 -t 96 -m 84 -v -T 14
```

## Files

* `a401435.c`: the program; the comment at the top describes the state and the checks.
* `verify/`: the bottom-row comparison script, `crt.py` (puts the residues of ring runs together) and the two Python prototypes.
* `results/`: logs of the runs. `n13.log` and `n13_transpose.log` were made with the build just before the table of known terms and some comments were added; the counting code is the same. `n13_matrix.log` and `n13_matrix_boards.log` are from Dec 9 2026. The logs for n = 14 and those with `model1` in their names are from jeff-model1, Dec 9 2026: `n14.log`, `n14_transpose.log`, `bottom_rows_n14.log`, `selftest_model1.log`, `n13_model1_t96.log` and `model1_tune/` were made with the program as it was on Dec 2, which had 128-bit counts only; the rings, `-k` and the progress lines were added after that, and `n14_matrix_boards.log` and the logs with `rings`, `mod` or `w128` in their names were made with them. `n14_mem.log` and `n14b_mem.log` have the size of the processes every 10 seconds. `model1_as_run/` is a record of what ran on the VM: the program as it was on Dec 2 (`a401435_dec02.c`, the version that made `n14.log` and `n14_transpose.log`) and the scripts that started the n = 14 jobs.
* `submission.md`: the proposed OEIS edit, the full record of the n = 14 runs (commands, times, program versions, what each check shows), and what a(15) needs.
